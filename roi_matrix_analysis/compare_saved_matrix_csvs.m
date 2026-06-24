function out = compare_saved_matrix_csvs(fileA, fileB, outDir, comparisonTag, cfg)
%COMPARE_SAVED_MATRIX_CSVS
% Compare two saved matrix CSVs produced by the covariance builders.
%
% Outputs a difference matrix, a summary table, and a heatmap of the
% difference (B - A).

if nargin < 4 || isempty(comparisonTag)
    comparisonTag = 'comparison';
end

if nargin < 5 || isempty(cfg)
    cfg = struct();
end

if ~isfield(cfg, 'ordering') || isempty(cfg.ordering)
    cfg.ordering = 'roi';
end

if ~isfield(cfg, 'metricLabels') || isempty(cfg.metricLabels)
    cfg.metricLabels = {'R1','Ratio','ICVF'};
end

cfg.ordering = lower(string(cfg.ordering));
cfg.metricLabels = cellstr(cfg.metricLabels);

if ~isfile(fileA)
    error('Matrix file A does not exist: %s', fileA);
end
if ~isfile(fileB)
    error('Matrix file B does not exist: %s', fileB);
end

    mkdir(outDir);

[A, rowLabelsA, ~] = read_labeled_matrix(fileA);
[B, rowLabelsB, ~] = read_labeled_matrix(fileB);

if ~isequal(size(A), size(B))
    error('Matrix size mismatch: %s is %s, %s is %s.', fileA, mat2str(size(A)), fileB, mat2str(size(B)));
end

[B, rowLabelsBAligned, wasReordered] = reorder_matrix_to_reference(B, rowLabelsA, rowLabelsB, fileA, fileB);
if ~isequal(rowLabelsA, rowLabelsBAligned)
    error('Failed to align matrix labels between %s and %s.', fileA, fileB);
end

diffMat = B - A;
absDiffMat = abs(diffMat);

upperMask = triu(true(size(A)), 1);
aVec = A(upperMask);
bVec = B(upperMask);
keep = isfinite(aVec) & isfinite(bVec);

if sum(keep) >= 2
    rUpper = corr(aVec(keep), bVec(keep), 'Type', 'Pearson');
else
    rUpper = NaN;
end

summary = table();
summary.comparison = string(comparisonTag);
summary.fileA = string(fileA);
summary.fileB = string(fileB);
summary.matrix_size = string(mat2str(size(A)));
summary.reordered_B_to_match_A = wasReordered;
summary.upper_triangle_pearson_r = rUpper;
summary.mean_abs_diff = mean(absDiffMat(isfinite(absDiffMat)), 'omitnan');
summary.median_abs_diff = median(absDiffMat(isfinite(absDiffMat)), 'omitnan');
summary.max_abs_diff = max(absDiffMat(:), [], 'omitnan');

summaryFile = fullfile(outDir, sprintf('%s_summary.csv', comparisonTag));
writetable(summary, summaryFile);

if isempty(rowLabelsA)
    rowLabelsA = arrayfun(@(k) sprintf('row%d', k), 1:size(A,1), 'UniformOutput', false)';
end

diffFile = fullfile(outDir, sprintf('%s_diff.csv', comparisonTag));
writetable_with_labels(diffMat, rowLabelsA, rowLabelsA, diffFile);

% Also save a version without labels for convenient plotting
diffFileNoLabels = fullfile(outDir, sprintf('%s_diff_nolabels.csv', comparisonTag));
writematrix(diffMat, diffFileNoLabels);

alignedBFile = fullfile(outDir, sprintf('%s_reordered_B.csv', comparisonTag));
writetable_with_labels(B, rowLabelsA, rowLabelsA, alignedBFile);

figureFile = fullfile(outDir, sprintf('%s_diff.png', comparisonTag));
figureFileNoLabels = fullfile(outDir, sprintf('%s_diff_nolabels.png', comparisonTag));

% Plot with labels
switch cfg.ordering
    case "metric"
        plot_metric_order_diff(diffMat, rowLabelsA, cfg.metricLabels, comparisonTag, figureFile);
    otherwise
        plot_roi_order_diff(diffMat, rowLabelsA, cfg.metricLabels, comparisonTag, figureFile);
end

% Plot without labels
emptyLabels = cell(size(rowLabelsA));
switch cfg.ordering
    case "metric"
        plot_metric_order_diff(diffMat, emptyLabels, cfg.metricLabels, [comparisonTag ' (no labels)'], figureFileNoLabels);
    otherwise
        plot_roi_order_diff(diffMat, emptyLabels, cfg.metricLabels, [comparisonTag ' (no labels)'], figureFileNoLabels);
end

%% ========================================================================
function [Mordered, rowLabelsOrdered, wasReordered] = reorder_matrix_to_reference(M, refLabels, labelsM, fileA, fileB)

refLabels = cellstr(string(refLabels));
labelsM = cellstr(string(labelsM));

if numel(unique(refLabels)) ~= numel(refLabels)
    error('Reference matrix has duplicate row labels: %s', fileA);
end
if numel(unique(labelsM)) ~= numel(labelsM)
    error('Matrix to reorder has duplicate row labels: %s', fileB);
end

[tf, loc] = ismember(refLabels, labelsM);
if ~all(tf)
    missing = strjoin(refLabels(~tf), ', ');
    error('Could not align labels from %s to %s. Missing labels: %s', fileB, fileA, missing);
end

Mordered = M(loc, loc);
rowLabelsOrdered = labelsM(loc);
wasReordered = ~isequal(loc(:), (1:numel(loc))');

end

out = struct();
out.summaryFile = summaryFile;
out.diffFile = diffFile;
out.diffFileNoLabels = diffFileNoLabels;
out.alignedBFile = alignedBFile;
out.figureFile = figureFile;
out.figureFileNoLabels = figureFileNoLabels;
out.summary = summary;
out.upperTrianglePearsonR = rUpper;

end

%% ========================================================================
function [M, rowLabels, colLabels] = read_labeled_matrix(filePath)

T = readtable(filePath, 'TextType', 'string');
if width(T) < 2
    error('Matrix file must contain a row label column and numeric matrix columns: %s', filePath);
end

rowLabels = cellstr(string(T{:,1}));
colLabels = string(T.Properties.VariableNames(2:end));
M = table2array(T(:,2:end));

end

%% ========================================================================
function writetable_with_labels(M, rowLabels, colLabels, outFile)

varNames = matlab.lang.makeValidName(cellstr(string(colLabels)));
varNames = matlab.lang.makeUniqueStrings(varNames, {}, namelengthmax);
T = array2table(M, 'VariableNames', varNames);
T = addvars(T, rowLabels(:), 'Before', 1, 'NewVariableNames', 'row_label');
writetable(T, outFile);

end

%% ========================================================================
function cmap = redblue_colormap(n)

if nargin < 1 || isempty(n)
    n = 256;
end

if mod(n, 2) ~= 0
    n = n + 1;
end

nHalf = n / 2;
blueToWhite = [linspace(0,1,nHalf)', linspace(0,1,nHalf)', ones(nHalf,1)];
whiteToRed = [ones(nHalf,1), linspace(1,0,nHalf)', linspace(1,0,nHalf)'];
cmap = [blueToWhite; whiteToRed];

end

%% ========================================================================
function plot_metric_order_diff(diffMat, labelsMetricOrder, metricLabels, comparisonTag, outFile)

nTot = size(diffMat, 1);
nMet = numel(metricLabels);
if mod(nTot, nMet) ~= 0
    error('Metric-order matrix size (%d) is not divisible by number of metrics (%d).', nTot, nMet);
end
nROI = nTot / nMet;

tickLabels = repmat({''}, nTot, 1);
% Only extract labels if they are provided (non-empty)
if ~isempty(labelsMetricOrder) && ~all(cellfun(@isempty, labelsMetricOrder))
    for m = 1:nMet
        blockStart = (m - 1) * nROI + 1;
        blockEnd = m * nROI;
        tickLabels(blockStart:blockEnd) = cellstr(extract_roi_suffix(labelsMetricOrder(blockStart:blockEnd)));
    end
end

f = figure('Color', 'w', 'Position', [100 100 1300 1050]);
ax = axes('Parent', f);
imagesc(ax, diffMat);
axis(ax, 'image');
colormap(ax, redblue_colormap(256));
set_color_limits_sym(ax, diffMat);
c = colorbar(ax);
set(c, 'Color', 'k', 'FontSize', 18);
set(ax, 'Position', [0.12 0.18 0.76 0.74]);

% Set ticks only if labels are provided
if ~isempty(labelsMetricOrder) && ~all(cellfun(@isempty, labelsMetricOrder))
    set(ax, ...
        'XTick', 1:nTot, ...
        'YTick', 1:nTot, ...
        'XTickLabel', tickLabels, ...
        'YTickLabel', tickLabels, ...
        'TickLabelInterpreter', 'none', ...
        'FontSize', 5, ...
        'XColor', 'k', ...
        'YColor', 'k');
else
    set(ax, ...
        'XTick', [], ...
        'YTick', [], ...
        'XColor', 'k', ...
        'YColor', 'k');
end
xtickangle(ax, 90);
title(ax, sprintf('%s: %dx%d correlation difference (B - A), ordered by metric', comparisonTag, nTot, nTot), 'Interpreter', 'none', 'Color', 'k', 'FontSize', 22);
hold(ax, 'on');

for k = nROI + 0.5 : nROI : (nTot - 0.5)
    xline(ax, k, 'k-', 'LineWidth', 1.5);
    yline(ax, k, 'k-', 'LineWidth', 1.5);
end

for m = 1:nMet
    blockStart = (m - 1) * nROI + 1;
    blockEnd = m * nROI;
    blockCenter = (blockStart + blockEnd) / 2;
    xNorm = 0.12 + ((blockCenter - 0.5) / nTot) * 0.76;
    annotation(f, 'textbox', [xNorm - 0.06, 0.06, 0.12, 0.03], ...
        'String', metricLabels{m}, ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', ...
        'FontWeight', 'bold', ...
        'FontSize', 14, ...
        'Color', 'k');
end

for m = 1:nMet
    blockStart = (m - 1) * nROI + 1;
    blockEnd = m * nROI;
    blockCenter = (blockStart + blockEnd) / 2;
    yNorm = 0.18 + (1 - ((blockCenter - 0.5) / nTot)) * 0.74;
    annotation(f, 'textbox', [0.02, yNorm - 0.015, 0.09, 0.03], ...
        'String', metricLabels{m}, ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'middle', ...
        'FontWeight', 'bold', ...
        'FontSize', 14, ...
        'Color', 'k');
end

annotation(f, 'textbox', [0.12, 0.03, 0.76, 0.03], ...
    'String', 'ROI repeated within each metric block', ...
    'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', ...
    'FontSize', 10, ...
    'Color', 'k');

save_figure_with_fig(f, outFile);
close(f);

end

%% ========================================================================
function plot_roi_order_diff(diffMat, labelsRoiOrder, metricLabels, comparisonTag, outFile)

nTot = size(diffMat, 1);
nMet = numel(metricLabels);
if mod(nTot, nMet) ~= 0
    error('ROI-order matrix size (%d) is not divisible by number of metrics (%d).', nTot, nMet);
end
nROI = nTot / nMet;

showTickLabels = ~isempty(labelsRoiOrder) && ~all(cellfun(@isempty, labelsRoiOrder));

metricTickLabels = repmat(metricLabels, 1, nROI);

f = figure('Color', 'w', 'Position', [100 100 1300 1050]);
ax = axes('Parent', f);
imagesc(ax, diffMat);
axis(ax, 'image');
colormap(ax, redblue_colormap(256));
set_color_limits_sym(ax, diffMat);
c = colorbar(ax);
set(c, 'Color', 'k', 'FontSize', 18);
set(ax, 'Position', [0.17 0.18 0.71 0.74]);

% Set ticks only if labels are provided
if showTickLabels
    set(ax, ...
        'XTick', 1:nTot, ...
        'YTick', 1:nTot, ...
        'XTickLabel', metricTickLabels, ...
        'YTickLabel', metricTickLabels, ...
        'TickLabelInterpreter', 'none', ...
        'FontSize', 6, ...
        'FontWeight', 'bold', ...
        'XColor', 'k', ...
        'YColor', 'k');
    xtickangle(ax, 90);
else
    set(ax, ...
        'XTick', [], ...
        'YTick', [], ...
        'XColor', 'k', ...
        'YColor', 'k');
end
title(ax, sprintf('%s: %dx%d correlation difference (B - A), ordered by ROI', comparisonTag, nTot, nTot), 'Interpreter', 'none', 'Color', 'k', 'FontSize', 22);
hold(ax, 'on');

for k = nMet + 0.5 : nMet : (nTot - 0.5)
    xline(ax, k, 'k-');
    yline(ax, k, 'k-');
end

roiNames = cell(nROI, 1);
% Only extract labels if they are provided (non-empty)
if showTickLabels
    for r = 1:nROI
        idx = (r - 1) * nMet + 1;
        thisLabel = labelsRoiOrder{idx};
        suffix = ['_' metricLabels{1}];
        if endsWith(thisLabel, suffix)
            roiNames{r} = extractBefore(thisLabel, strlength(thisLabel) - strlength(suffix) + 1);
        else
            splitParts = split(thisLabel, '_');
            roiNames{r} = strjoin(splitParts(1:max(1, numel(splitParts)-1)), '_');
        end
    end
end

if showTickLabels
    roiLabelFontSize = 9;
    xRoiLabelY = nTot + 4;
    yRoiLabelX = -3.5;

    for r = 1:nROI
        blockCenter = (r - 1) * nMet + (nMet + 1) / 2;
        text(ax, yRoiLabelX, blockCenter, roiNames{r}, ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'middle', ...
            'FontWeight', 'bold', ...
            'FontSize', roiLabelFontSize, ...
            'Color', 'k', ...
            'Clipping', 'off', ...
            'Interpreter', 'none');
    end

    for r = 1:nROI
        blockCenter = (r - 1) * nMet + (nMet + 1) / 2;
        text(ax, blockCenter, xRoiLabelY, roiNames{r}, ...
            'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'middle', ...
            'FontWeight', 'bold', ...
            'FontSize', roiLabelFontSize, ...
            'Color', 'k', ...
            'Rotation', 90, ...
            'Clipping', 'off', ...
            'Interpreter', 'none');
    end
end

save_figure_with_fig(f, outFile);
close(f);

end

%% ========================================================================
function set_color_limits_sym(ax, M)

vals = M(isfinite(M));
if isempty(vals)
    caxis(ax, [-1 1]);
    return;
end

lim = max(abs(vals));
if lim <= 0
    lim = 1e-6;
end
caxis(ax, [-lim lim]);

end

%% ========================================================================
function roiNames = extract_roi_suffix(labelsMetricOrder)

roiNames = strings(numel(labelsMetricOrder),1);
for i = 1:numel(labelsMetricOrder)
    s = string(labelsMetricOrder{i});
    splitParts = split(s, '_');
    if numel(splitParts) >= 2
        roiNames(i) = strjoin(splitParts(2:end), '_');
    else
        roiNames(i) = s;
    end
end
end
%% ========================================================================
function save_figure_with_fig(f, outFile)

saveas(f, outFile);
[outDir, outName, ~] = fileparts(outFile);
savefig(f, fullfile(outDir, [outName '.fig']));

end


