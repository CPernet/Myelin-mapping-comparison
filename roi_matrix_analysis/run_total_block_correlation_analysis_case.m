function out = run_total_block_correlation_analysis_case(caseRoot, outDir, metricLabels, covarianceRootName)
%RUN_TOTAL_BLOCK_CORRELATION_ANALYSIS_CASE
% Build one combined block-similarity matrix that includes the diagonal
% within-metric blocks and the upper-triangle cross-metric blocks.
% Each block is vectorized as its full square submatrix so all six block
% types share the same representation length and can be compared in one 6x6
% correlation matrix.

if nargin < 1 || isempty(caseRoot)
    error('caseRoot is required.');
end

if nargin < 2 || isempty(outDir)
    outDir = fullfile(caseRoot, 'covariance', 'total_block_similarity');
end

if nargin < 3 || isempty(metricLabels)
    metricLabels = {'R1','Ratio','ICVF'};
end

if nargin < 4 || isempty(covarianceRootName)
    covarianceRootName = 'covariance';
end

rawTablesDir = fullfile(caseRoot, covarianceRootName, 'raw', 'tables');
residualTablesDir = fullfile(caseRoot, covarianceRootName, 'residuals', 'tables');

    mkdir(outDir);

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

blockPairs = build_block_pairs(metricLabels);

rawSummary = compute_total_block_matrix(rawMat, metricBlocks, blockPairs, 'raw');
residualSummary = compute_total_block_matrix(residualMat, metricBlocks, blockPairs, 'residual');

rawCsv = fullfile(outDir, 'total_block_correlation_matrix_raw.csv');
residualCsv = fullfile(outDir, 'total_block_correlation_matrix_residual.csv');
writetable(rawSummary.matrixTable, rawCsv, 'WriteRowNames', true);
writetable(residualSummary.matrixTable, residualCsv, 'WriteRowNames', true);

rawPCsv = fullfile(outDir, 'total_block_p_values_raw.csv');
residualPCsv = fullfile(outDir, 'total_block_p_values_residual.csv');
writetable(rawSummary.pMatrixTable, rawPCsv, 'WriteRowNames', true);
writetable(residualSummary.pMatrixTable, residualPCsv, 'WriteRowNames', true);

rawQCsv = fullfile(outDir, 'total_block_p_fdr_raw.csv');
residualQCsv = fullfile(outDir, 'total_block_p_fdr_residual.csv');
writetable(rawSummary.qMatrixTable, rawQCsv, 'WriteRowNames', true);
writetable(residualSummary.qMatrixTable, residualQCsv, 'WriteRowNames', true);

rawSigCsv = fullfile(outDir, 'total_block_p_fdr_significant_raw.csv');
residualSigCsv = fullfile(outDir, 'total_block_p_fdr_significant_residual.csv');
writetable(rawSummary.significantTable, rawSigCsv, 'WriteRowNames', true);
writetable(residualSummary.significantTable, residualSigCsv, 'WriteRowNames', true);

rawPlot = fullfile(outDir, 'total_block_correlation_matrix_raw.png');
residualPlot = fullfile(outDir, 'total_block_correlation_matrix_residual.png');
plot_correlation_matrix(rawSummary.correlationMatrix, rawSummary.matrixLabels, rawPlot, 'Total block similarity (raw)');
plot_correlation_matrix(residualSummary.correlationMatrix, residualSummary.matrixLabels, residualPlot, 'Total block similarity (residual)');

out = struct();
out.caseRoot = caseRoot;
out.outDir = outDir;
out.rawFile = rawFile;
out.residualFile = residualFile;
out.matrixTag = selectedMatrixTag;
out.metricLabels = metricLabels;
out.rawCsv = rawCsv;
out.residualCsv = residualCsv;
out.rawPCsv = rawPCsv;
out.residualPCsv = residualPCsv;
out.rawQCsv = rawQCsv;
out.residualQCsv = residualQCsv;
out.rawSigCsv = rawSigCsv;
out.residualSigCsv = residualSigCsv;
out.rawPlot = rawPlot;
out.residualPlot = residualPlot;
out.rawSummary = rawSummary;
out.residualSummary = residualSummary;

fprintf('Saved total block similarity outputs to:\n%s\n', outDir);
fprintf('Used metric-order matrix: %s\n', selectedMatrixTag);

end

%% ========================================================================
function summary = compute_total_block_matrix(M, metricBlocks, blockPairs, conditionName)

nBlocks = size(blockPairs, 1);
blockVectors = cell(nBlocks, 1);
blockSizes = zeros(nBlocks, 1);

for b = 1:nBlocks
    rowIdx = metricBlocks(blockPairs{b,1}(1)).indices;
    colIdx = metricBlocks(blockPairs{b,1}(2)).indices;
    blockVectors{b} = extract_block_vector(M, rowIdx, colIdx);
    blockSizes(b) = numel(blockVectors{b});
end

if numel(unique(blockSizes)) ~= 1
    error('Block vectors do not all have the same length, so a total correlation matrix cannot be computed.');
end

matrixValues = nan(nBlocks, nBlocks);
matrixP = nan(nBlocks, nBlocks);
matrixN = zeros(nBlocks, nBlocks);

for i = 1:nBlocks
    for j = i:nBlocks
        vecA = blockVectors{i};
        vecB = blockVectors{j};

        keep = isfinite(vecA) & isfinite(vecB);
        matrixN(i, j) = sum(keep);
        matrixN(j, i) = matrixN(i, j);

        if sum(keep) < 3
            value = NaN;
            pValue = NaN;
        else
            [value, pValue] = corr(vecA(keep), vecB(keep), 'Type', 'Pearson', 'Rows', 'complete');
        end

        matrixValues(i, j) = value;
        matrixValues(j, i) = value;
        matrixP(i, j) = pValue;
        matrixP(j, i) = pValue;
    end
    matrixValues(i, i) = 1;
    matrixP(i, i) = NaN;
end

matrixLabels = blockPairs(:, 2);
matrixTable = array2table(matrixValues, 'VariableNames', matlab.lang.makeValidName(matrixLabels), 'RowNames', matlab.lang.makeValidName(matrixLabels));

qValues = fdr_bh_upper_triangle(matrixP);
qMatrixTable = array2table(qValues, 'VariableNames', matlab.lang.makeValidName(matrixLabels), 'RowNames', matlab.lang.makeValidName(matrixLabels));
pMatrixTable = array2table(matrixP, 'VariableNames', matlab.lang.makeValidName(matrixLabels), 'RowNames', matlab.lang.makeValidName(matrixLabels));
significantMask = qValues <= 0.05;
significantMask(1:nBlocks+1:end) = false;
significantTable = array2table(significantMask, 'VariableNames', matlab.lang.makeValidName(matrixLabels), 'RowNames', matlab.lang.makeValidName(matrixLabels));

summary = struct();
summary.condition = conditionName;
summary.matrixLabels = matrixLabels;
summary.correlationMatrix = matrixValues;
summary.pMatrix = matrixP;
summary.qMatrix = qValues;
summary.nPairsMatrix = matrixN;
summary.pMatrixTable = pMatrixTable;
summary.qMatrixTable = qMatrixTable;
summary.significantMask = significantMask;
summary.significantTable = significantTable;
summary.matrixTable = matrixTable;
summary.blockPairs = blockPairs;

end

%% ========================================================================
function blockPairs = build_block_pairs(metricLabels)

blockPairs = {
    [1 1], sprintf('%s-%s', metricLabels{1}, metricLabels{1});
    [2 2], sprintf('%s-%s', metricLabels{2}, metricLabels{2});
    [3 3], sprintf('%s-%s', metricLabels{3}, metricLabels{3});
    [1 2], sprintf('%s-%s', metricLabels{1}, metricLabels{2});
    [1 3], sprintf('%s-%s', metricLabels{1}, metricLabels{3});
    [2 3], sprintf('%s-%s', metricLabels{2}, metricLabels{3})};

end

%% ========================================================================
function qMatrix = fdr_bh_upper_triangle(pMatrix)

qMatrix = NaN(size(pMatrix));
upperMask = triu(true(size(pMatrix)), 1);
validMask = upperMask & isfinite(pMatrix);

if ~any(validMask)
    return;
end

qUpper = fdr_bh(pMatrix(validMask));
validIdx = find(validMask);
for k = 1:numel(validIdx)
    [rowIdx, colIdx] = ind2sub(size(pMatrix), validIdx(k));
    qMatrix(rowIdx, colIdx) = qUpper(k);
    qMatrix(colIdx, rowIdx) = qUpper(k);
end
qMatrix(1:size(qMatrix,1)+1:end) = NaN;

end

%% ========================================================================
function qValues = fdr_bh(pValues)

pValues = double(pValues(:));
qValues = NaN(size(pValues));

validMask = isfinite(pValues);
validP = pValues(validMask);
if isempty(validP)
    return;
end

[sortedP, sortIdx] = sort(validP, 'ascend');
n = numel(sortedP);
rankVals = (1:n)';
sortedQ = sortedP .* n ./ rankVals;
sortedQ = flipud(cummin(flipud(sortedQ)));
sortedQ(sortedQ > 1) = 1;

qValid = NaN(size(validP));
qValid(sortIdx) = sortedQ;
qValues(validMask) = qValid;

end

%% ========================================================================
function vec = extract_block_vector(M, rowIdx, colIdx)

subMat = M(rowIdx, colIdx);
vec = subMat(:);

end

%% ========================================================================
function plot_correlation_matrix(R, tickLabels, outFile, titleText)

f = figure('Color', 'w', 'Position', [120 120 900 800]);
ax = axes('Parent', f);
imagesc(ax, R, [-1 1]);
axis(ax, 'image');
colormap(ax, get_hot_cold_colormap());
c = colorbar(ax);
set(c, 'Color', 'k', 'FontSize', 14);
set(c, 'Ticks', [-1 0 1]);
set(ax, 'YDir', 'reverse');

n = numel(tickLabels);
set(ax, ...
    'XTick', 1:n, ...
    'YTick', 1:n, ...
    'XTickLabel', tickLabels, ...
    'YTickLabel', tickLabels, ...
    'TickLabelInterpreter', 'none', ...
    'TickLength', [0 0], ...
    'FontSize', 11, ...
    'XColor', 'k', ...
    'YColor', 'k');
xtickangle(ax, 45);

title(ax, titleText, 'Interpreter', 'none', 'Color', 'k', 'FontSize', 17);

hold(ax, 'on');
for row = 1:n
    for col = 1:n
        value = R(row, col);
        if ~isfinite(value)
            continue;
        end

        if abs(value) >= 0.55
            textColor = 'w';
        else
            textColor = 'k';
        end

        text(ax, col, row, sprintf('%.2f', value), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 11, ...
            'FontWeight', 'bold', ...
            'Color', textColor, ...
            'Interpreter', 'none');
    end
end

exportgraphics(f, outFile, 'Resolution', 220);
close(f);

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
function blocks = identify_metric_blocks(labels, metricLabels)

labels = cellstr(string(labels));
metricLabels = cellstr(string(metricLabels));

blocks = struct('name', {}, 'indices', {});

for m = 1:numel(metricLabels)
    prefix = metricLabels{m};
    mask = startsWith(string(labels), prefix + "_");
    idx = find(mask);
    if isempty(idx)
        error('Could not find any labels starting with prefix %s_', prefix);
    end
    blocks(end+1).name = prefix; %#ok<AGROW>
    blocks(end).indices = idx(:);
end

end

%% ========================================================================
function cmap = get_hot_cold_colormap()

if exist('redbluecmap', 'file') == 2
    cmap = redbluecmap(256);
    return;
end

if exist('customcolormap', 'file') == 2
    cmap = customcolormap([0 0.5 1], {'#FF0000', '#FFFFFF', '#0000FF'}, 256);
    return;
end

n = 256;
nHalf = n / 2;
blueToWhite = [linspace(0,1,nHalf)', linspace(0,1,nHalf)', ones(nHalf,1)];
whiteToRed = [ones(nHalf,1), linspace(1,0,nHalf)', linspace(1,0,nHalf)'];
cmap = [blueToWhite; whiteToRed];

end