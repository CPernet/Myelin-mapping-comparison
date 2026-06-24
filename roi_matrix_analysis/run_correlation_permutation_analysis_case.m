function out = run_correlation_permutation_analysis_case(caseRoot, varargin)
%RUN_CORRELATION_PERMUTATION_ANALYSIS_CASE
% Permutation analysis of raw vs residual correlation structure.
%
% This function compares saved metric-order covariance matrices
% from the first-order ROI analysis using two complementary tests:
%   1) paired sign-flip permutation on residual - raw paired differences
%   2) pooled permutation test on the distribution shift between raw and
%      residual correlation values
%
% The analysis is performed block-wise for the metric-order matrix:
%   R1-R1, R1-Ratio, R1-ICVF, Ratio-Ratio, Ratio-ICVF, ICVF-ICVF

if nargin < 1 || isempty(caseRoot)
    error('caseRoot is required.');
end
end

p = inputParser;
p.addParameter('nPermutations', 5000, @(x) isscalar(x) && x > 0);
p.addParameter('rngSeed', 1, @(x) isempty(x) || (isscalar(x) && isnumeric(x)));
p.addParameter('metricLabels', {'R1','Ratio','ICVF'}, @(x) iscell(x) || isstring(x));
p.addParameter('outputSubdir', 'permutation_analysis', @(x) ischar(x) || isstring(x));
p.parse(varargin{:});

opt = p.Results;
metricLabels = cellstr(string(opt.metricLabels));

if ~isempty(opt.rngSeed)
    rng(opt.rngSeed);
end

outDir = fullfile(caseRoot, opt.outputSubdir);
    mkdir(outDir);

rawTablesDir = fullfile(caseRoot, 'covariance', 'raw', 'tables');
residualTablesDir = fullfile(caseRoot, 'covariance', 'residuals', 'tables');

[rawFile, residualFile, selectedMatrixTag] = select_shared_metric_order_files(rawTablesDir, residualTablesDir);

[rawMat, rawLabels] = read_labeled_matrix(rawFile);
[residualMat, residualLabels] = read_labeled_matrix(residualFile);

if ~isequal(size(rawMat), size(residualMat))
    error('Raw/residual matrix size mismatch in %s.', caseRoot);
end

if ~isequal(rawLabels, residualLabels)
    error('Raw/residual metric-order labels are not identical in %s.', caseRoot);
end

metricBlocks = identify_metric_blocks(rawLabels, metricLabels);
if numel(metricBlocks) ~= numel(metricLabels)
    error('Could not identify all metric blocks in the selected metric-order matrices (%s).', selectedMatrixTag);
end

% Keep a generic raw-vs-residual comparison heatmap for visual QC.
compareCfg = struct();
compareCfg.ordering = 'metric';
compareCfg.metricLabels = metricLabels;
compare_saved_matrix_csvs(rawFile, residualFile, outDir, 'raw_vs_residual_metricOrder', compareCfg);

rows = cell(0, 17);

for i = 1:numel(metricBlocks)
    for j = i:numel(metricBlocks)
        idxA = metricBlocks(i).indices;
        idxB = metricBlocks(j).indices;
        [rawVec, residualVec] = extract_block_vectors(rawMat, residualMat, idxA, idxB);

        if isempty(rawVec)
            continue;
        end

        d = residualVec - rawVec;
        nPairs = numel(d);

        pairedStats = paired_signflip_permutation(d, opt.nPermutations);
        pooledStats = pooled_permutation_test(rawVec, residualVec, opt.nPermutations);

        blockType = "cross";
        if i == j
            blockType = "within";
        end

        rows(end+1, :) = { ...
            string(caseRoot), ...
            string(blockType), ...
            string(metricBlocks(i).name), ...
            string(metricBlocks(j).name), ...
            nPairs, ...
            median(rawVec, 'omitnan'), ...
            median(residualVec, 'omitnan'), ...
            pairedStats.observedMedianDiff, ...
            pairedStats.observedMedianAbsDiff, ...
            pairedStats.pValueMedianDiff, ...
            pooledStats.observedMedianDiff, ...
            pooledStats.pValueMedianDiff, ...
            mean(abs(d), 'omitnan'), ...
            pairedStats.nullMedianDiffMean, ...
            pairedStats.nullMedianDiffStd, ...
            pooledStats.nullMedianDiffMean, ...
            pooledStats.nullMedianDiffStd}; %#ok<AGROW>
    end
end

summaryTable = cell2table(rows, 'VariableNames', { ...
    'case_root', ...
    'block_type', ...
    'metric_1', ...
    'metric_2', ...
    'n_pairs', ...
    'raw_median', ...
    'residual_median', ...
    'paired_observed_median_diff', ...
    'paired_observed_median_abs_diff', ...
    'paired_p_value_median_diff', ...
    'pooled_observed_median_diff', ...
    'pooled_p_value_median_diff', ...
    'mean_abs_diff', ...
    'paired_null_mean', ...
    'paired_null_std', ...
    'pooled_null_mean', ...
    'pooled_null_std'});

summaryFile = fullfile(outDir, 'permutation_block_summary.csv');
writetable(summaryTable, summaryFile);

plotFile = fullfile(outDir, 'permutation_block_summary.png');
plot_permutation_summary(summaryTable, plotFile, metricLabels);

out = struct();
out.caseRoot = caseRoot;
out.outDir = outDir;
out.rawFile = rawFile;
out.residualFile = residualFile;
out.matrixTag = selectedMatrixTag;
out.summaryFile = summaryFile;
out.plotFile = plotFile;
out.metricLabels = metricLabels;
out.nPermutations = opt.nPermutations;
out.residualWasReordered = false;
out.summary = summaryTable;

fprintf('Saved permutation analysis outputs to:\n%s\n', outDir);
fprintf('Used metric-order matrix: %s\n', selectedMatrixTag);

end

%% ========================================================================
function [rawFile, residualFile, matrixTag] = select_shared_metric_order_files(rawTablesDir, residualTablesDir)

if ~isfolder(rawTablesDir)
    error('Raw tables directory does not exist: %s', rawTablesDir);
end
if ~isfolder(residualTablesDir)
    error('Residual tables directory does not exist: %s', residualTablesDir);
end

rawCandidates = find_metric_order_candidates(rawTablesDir);
residualCandidates = find_metric_order_candidates(residualTablesDir);

if isempty(rawCandidates)
    error('No metric-order covariance files found under raw tables: %s', rawTablesDir);
end
if isempty(residualCandidates)
    error('No metric-order covariance files found under residual tables: %s', residualTablesDir);
end

rawTags = string({rawCandidates.tag});
resTags = string({residualCandidates.tag});
sharedTags = intersect(rawTags, resTags, 'stable');

if isempty(sharedTags)
    error('No shared metric-order matrix sizes found between raw and residual tables.');
end

sharedDims = zeros(numel(sharedTags), 1);
for i = 1:numel(sharedTags)
    sharedDims(i) = parse_square_dim(sharedTags(i));
end

[~, bestIdx] = max(sharedDims);
matrixTag = char(sharedTags(bestIdx));

rawFile = '';
for i = 1:numel(rawCandidates)
    if strcmp(rawCandidates(i).tag, matrixTag)
        rawFile = rawCandidates(i).file;
        break;
    end
end

residualFile = '';
for i = 1:numel(residualCandidates)
    if strcmp(residualCandidates(i).tag, matrixTag)
        residualFile = residualCandidates(i).file;
        break;
    end
end

if isempty(rawFile) || isempty(residualFile)
    error('Failed to resolve raw/residual files for matrix size %s.', matrixTag);
end

end

%% ========================================================================
function candidates = find_metric_order_candidates(rootDir)

listing = dir(fullfile(rootDir, '*x*', 'covariance_*_metricOrder_r.csv'));
candidates = struct('tag', {}, 'file', {});

for i = 1:numel(listing)
    if listing(i).isdir
        continue;
    end

    folderName = string(listing(i).folder);
    parts = split(folderName, filesep);
    tag = string(parts{end});

    if ~contains(tag, 'x')
        continue;
    end

    if parse_square_dim(tag) <= 0
        continue;
    end

    candidates(end+1).tag = char(tag); %#ok<AGROW>
    candidates(end).file = fullfile(listing(i).folder, listing(i).name);
end

end

%% ========================================================================
function d = parse_square_dim(tag)

tag = char(string(tag));
parts = regexp(tag, '^(\d+)x(\d+)$', 'tokens', 'once');
if isempty(parts)
    d = -1;
    return;
end

n1 = str2double(parts{1});
n2 = str2double(parts{2});
if ~isfinite(n1) || ~isfinite(n2) || n1 ~= n2
    d = -1;
else
    d = n1;
end

end

%% ========================================================================
function [M, rowLabels, colLabels] = read_labeled_matrix(filePath)

T = readtable(filePath, 'TextType', 'string');
if width(T) < 2
    error('Matrix file must contain a row label column and numeric matrix columns: %s', filePath);
end

rowLabels = cellstr(string(T{:,1}));
colLabels = cellstr(string(T.Properties.VariableNames(2:end)));
M = table2array(T(:,2:end));

end

%% ========================================================================
%% ========================================================================
function blocks = identify_metric_blocks(labels, metricLabels)

labels = cellstr(string(labels));
metricLabels = cellstr(string(metricLabels));

blocks = struct('name', {}, 'indices', {});
allIdx = [];

for m = 1:numel(metricLabels)
    prefix = metricLabels{m};
    mask = startsWith(string(labels), prefix + "_");
    idx = find(mask);
    if isempty(idx)
        error('Could not find block for metric label "%s" in the 93x93 matrix labels.', prefix);
    end
    if any(diff(idx) ~= 1)
        error('Metric block "%s" is not contiguous in the 93x93 matrix labels.', prefix);
    end

    blocks(m).name = prefix; %#ok<AGROW>
    blocks(m).indices = idx(:); %#ok<AGROW>
    allIdx = [allIdx; idx(:)]; %#ok<AGROW>
end

if numel(unique(allIdx)) ~= numel(labels)
    error('Metric block identification did not cover all matrix labels.');
end

end

%% ========================================================================
function [rawVec, residualVec] = extract_block_vectors(rawMat, residualMat, idxA, idxB)

rawBlock = rawMat(idxA, idxB);
residualBlock = residualMat(idxA, idxB);

if isequal(idxA(:), idxB(:))
    keepMask = triu(true(size(rawBlock)), 1);
else
    keepMask = true(size(rawBlock));
end

rawVec = rawBlock(keepMask);
residualVec = residualBlock(keepMask);

keep = isfinite(rawVec) & isfinite(residualVec);
rawVec = rawVec(keep);
residualVec = residualVec(keep);

end

%% ========================================================================
function stats = paired_signflip_permutation(d, nPermutations)

d = d(:);
d = d(isfinite(d));

if isempty(d)
    stats = empty_perm_stats();
    return;
end

obsMedian = median(d);
obsMedianAbs = median(abs(d));

permStats = nan(nPermutations, 1);
for p = 1:nPermutations
    signs = 2 * (rand(numel(d), 1) > 0.5) - 1;
    permStats(p) = median(signs .* d);
end

pValue = (sum(abs(permStats) >= abs(obsMedian)) + 1) / (nPermutations + 1);

stats = struct();
stats.observedMedianDiff = obsMedian;
stats.observedMedianAbsDiff = obsMedianAbs;
stats.pValueMedianDiff = pValue;
stats.nullMedianDiffMean = mean(permStats, 'omitnan');
stats.nullMedianDiffStd = std(permStats, 'omitnan');

end

%% ========================================================================
function stats = pooled_permutation_test(rawVec, residualVec, nPermutations)

rawVec = rawVec(:);
residualVec = residualVec(:);

rawVec = rawVec(isfinite(rawVec));
residualVec = residualVec(isfinite(residualVec));

if isempty(rawVec) || isempty(residualVec)
    stats = empty_perm_stats();
    return;
end

obsMedian = median(residualVec) - median(rawVec);
combined = [rawVec; residualVec];
nRaw = numel(rawVec);

permStats = nan(nPermutations, 1);
for p = 1:nPermutations
    permIdx = randperm(numel(combined));
    g1 = combined(permIdx(1:nRaw));
    g2 = combined(permIdx(nRaw+1:end));
    permStats(p) = median(g2) - median(g1);
end

pValue = (sum(abs(permStats) >= abs(obsMedian)) + 1) / (nPermutations + 1);

stats = struct();
stats.observedMedianDiff = obsMedian;
stats.pValueMedianDiff = pValue;
stats.nullMedianDiffMean = mean(permStats, 'omitnan');
stats.nullMedianDiffStd = std(permStats, 'omitnan');

end

%% ========================================================================
function stats = empty_perm_stats()

stats = struct();
stats.observedMedianDiff = NaN;
stats.observedMedianAbsDiff = NaN;
stats.pValueMedianDiff = NaN;
stats.nullMedianDiffMean = NaN;
stats.nullMedianDiffStd = NaN;

end

%% ========================================================================
function plot_permutation_summary(summaryTable, outFile, metricLabels)

if isempty(summaryTable)
    return;
end

blockNames = strcat(summaryTable.metric_1, "-", summaryTable.metric_2);
blockNames = cellstr(blockNames);

f = figure('Color', 'w', 'Position', [120 120 1500 900]);
tiledlayout(f, 2, 1, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile;
bar(summaryTable.paired_observed_median_diff, 'FaceColor', [0.25 0.45 0.75]);
hold on;
yline(0, 'k-');
set(gca, 'XTick', 1:numel(blockNames), 'XTickLabel', blockNames, 'XTickLabelRotation', 30, 'FontSize', 11);
ylabel('Paired median diff');
title(sprintf('Permutation analysis summary (%s)', strjoin(metricLabels, ', ')), 'Interpreter', 'none');
grid on;

nexttile;
bar(summaryTable.paired_observed_median_abs_diff, 'FaceColor', [0.75 0.45 0.25]);
set(gca, 'XTick', 1:numel(blockNames), 'XTickLabel', blockNames, 'XTickLabelRotation', 30, 'FontSize', 11);
ylabel('Median absolute diff');
grid on;

saveas(f, outFile);
close(f);

end