function out = summarize_same_roi_metric_order_matrix(metricOrderRFile, metricOrderNFile, outDir, metricLabels)

if nargin < 4 || isempty(metricLabels)
    metricLabels = {'R1','Ratio','ICVF'};
end

if nargin < 3 || isempty(outDir)
    outDir = fileparts(metricOrderRFile);
end

if ~isfile(metricOrderRFile)
    error('Metric-order correlation CSV not found: %s', metricOrderRFile);
end

if ~isempty(metricOrderNFile) && ~isfile(metricOrderNFile)
    error('Metric-order N CSV not found: %s', metricOrderNFile);
end

    mkdir(outDir);

Tr = readtable(metricOrderRFile);
labels = string(Tr.row_label);
R = table2array(Tr(:, 2:end));

if size(R,1) ~= size(R,2)
    error('Correlation matrix must be square. Got %dx%d.', size(R,1), size(R,2));
end

nMetrics = numel(metricLabels);
nTotal = size(R,1);
if mod(nTotal, nMetrics) ~= 0
    error('Matrix size %d is not divisible by number of metrics %d.', nTotal, nMetrics);
end

nROI = nTotal / nMetrics;

N = [];
if ~isempty(metricOrderNFile)
    Tn = readtable(metricOrderNFile);
    N = table2array(Tn(:, 2:end));
    if ~isequal(size(N), size(R))
        error('N matrix size does not match correlation matrix size.');
    end
end

roiLabels = labels(1:nROI);
for m = 1:nMetrics
    prefix = string(metricLabels{m}) + "_";
    roiLabels = erase(roiLabels, prefix);
end

pairCols = {
    [1 2], 'r_r1_ratio', 'n_r1_ratio';
    [1 3], 'r_r1_icvf', 'n_r1_icvf';
    [2 3], 'r_ratio_icvf', 'n_ratio_icvf'};

pairData = struct();
for p = 1:size(pairCols,1)
    a = pairCols{p,1}(1);
    b = pairCols{p,1}(2);
    idxA = (a-1)*nROI + (1:nROI);
    idxB = (b-1)*nROI + (1:nROI);

    rVals = nan(nROI,1);
    nVals = nan(nROI,1);
    for i = 1:nROI
        rVals(i) = R(idxA(i), idxB(i));
        if ~isempty(N)
            nVals(i) = N(idxA(i), idxB(i));
        end
    end

    pairData.(pairCols{p,2}) = rVals;
    pairData.(pairCols{p,3}) = nVals;
end

outTable = table(roiLabels, ...
    pairData.r_r1_ratio, pairData.n_r1_ratio, ...
    pairData.r_r1_icvf, pairData.n_r1_icvf, ...
    pairData.r_ratio_icvf, pairData.n_ratio_icvf, ...
    'VariableNames', {'roi','r_r1_ratio','n_r1_ratio','r_r1_icvf','n_r1_icvf','r_ratio_icvf','n_ratio_icvf'});

summaryTable = table( ...
    string({'R1-Ratio'; 'R1-ICVF'; 'Ratio-ICVF'}), ...
    [min(pairData.r_r1_ratio,[],'omitnan'); min(pairData.r_r1_icvf,[],'omitnan'); min(pairData.r_ratio_icvf,[],'omitnan')], ...
    [mean(pairData.r_r1_ratio,'omitnan'); mean(pairData.r_r1_icvf,'omitnan'); mean(pairData.r_ratio_icvf,'omitnan')], ...
    [max(pairData.r_r1_ratio,[],'omitnan'); max(pairData.r_r1_icvf,[],'omitnan'); max(pairData.r_ratio_icvf,[],'omitnan')], ...
    'VariableNames', {'pair','min_r','mean_r','max_r'});

detailFile = fullfile(outDir, 'same_roi_cross_metric_correlations.csv');
summaryFile = fullfile(outDir, 'same_roi_cross_metric_summary.csv');

writetable(outTable, detailFile);
writetable(summaryTable, summaryFile);

out = struct();
out.detailFile = detailFile;
out.summaryFile = summaryFile;
out.nROI = nROI;
out.metricLabels = metricLabels;
out.summaryTable = summaryTable;

fprintf('Saved same-ROI cross-metric table: %s\n', detailFile);
fprintf('Saved same-ROI summary table: %s\n', summaryFile);

end
