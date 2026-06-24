function out = run_c1_bin_overlay_analysis_subject_linerized_cmap(projectFolder, bidsDerivFolder, path2R1mapdir, subjectId, outDir, varargin)
%RUN_C1_BIN_OVERLAY_ANALYSIS_SUBJECT
% Bin c1 GM probability map for one subject, create bin masks, overlay each
% bin on R1, and summarize R1/T1 statistics per bin.
%
% Inputs
%   projectFolder    : project root
%   bidsDerivFolder  : derivatives root (contains SPM12 pipeline)
%   path2R1mapdir    : root to R1 maps (pipeline-mp2rage_2_T1map)
%   subjectId        : e.g. 'sub-001'
%   outDir           : output root (optional)
%
% Name-Value options
%   'binEdges'       : default [0.001 0.1:0.1:0.9 1.0001]
%   'nSlices'        : number of axial slices per bin figure (default 3)
%   'saveGzMasks'    : additionally save .nii.gz masks (default false)
%
% Output
%   out struct with paths and summary table.
%
% Notes
%   - Bin membership is [low, high) except final bin [low, high].
%   - T1 is computed from R1 as T1 = 1./R1, reported as inversion of
%     mean/median R1 per bin.

if nargin < 5 || isempty(outDir)
    outDir = fullfile(projectFolder, 'Dissemination', 'overlay_analysis_linerized_cmap');
end

p = inputParser;
addParameter(p, 'binEdges', [0.00001 0.1:0.1:0.9 1.1], @(x) isnumeric(x) && isvector(x) && numel(x) >= 2);
addParameter(p, 'nSlices', 3, @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'saveGzMasks', false, @(x) islogical(x) && isscalar(x));
parse(p, varargin{:});

cfg = p.Results;
binEdges = cfg.binEdges(:)';

if any(diff(binEdges) <= 0)
    error('binEdges must be strictly increasing.');
end

spmC1Path = fullfile( ...
    bidsDerivFolder, ...
    'pipeline-bids_anat_process_onACPCt1w', ...
    'derivatives', ...
    'SPM12_pipeline', ...
    subjectId, ...
    'anat', ...
    sprintf('%s_space-ACPC_desc-preproc_label-GM_probseg.nii', subjectId));

r1Path = fullfile( ...
    path2R1mapdir, ...
    subjectId, ...
    'anat', ...
    sprintf('%s_space-ACPC_desc-B1corrected_R1map.nii', subjectId));

if ~isfile(spmC1Path)
    error('Missing c1 file: %s', spmC1Path);
end
if ~isfile(r1Path)
    error('Missing R1 file: %s', r1Path);
end

c1 = local_read_nifti(spmC1Path);
r1 = local_read_nifti(r1Path);

if ~isequal(size(c1), size(r1))
    error('c1 and R1 size mismatch for %s.', subjectId);
end

subjectOutDir = fullfile(outDir, subjectId);
maskOutDir = fullfile(subjectOutDir, 'masks');
figOutDir = fullfile(subjectOutDir, 'figures');
tableOutDir = fullfile(subjectOutDir, 'tables');
inputOutDir = fullfile(subjectOutDir, 'inputs');

for d = {subjectOutDir, maskOutDir, figOutDir, tableOutDir, inputOutDir}
    mkdir(d{1});
end

[~, c1Name, c1Ext] = fileparts(spmC1Path);
[~, r1Name, r1Ext] = fileparts(r1Path);
usedC1CopyPath = fullfile(inputOutDir, [c1Name c1Ext]);
usedR1CopyPath = fullfile(inputOutDir, [r1Name r1Ext]);
[~, r1Stem, r1StemExt] = fileparts(r1Path);
if strcmp(r1StemExt, '.gz')
    [r1Stem, ~] = fileparts(r1Stem);
end
usedT1CopyPath = fullfile(inputOutDir, strrep([r1Stem '.nii'], '_R1map', '_T1map'));

[okC1, msgC1] = copyfile(spmC1Path, usedC1CopyPath);
if ~okC1
    warning('Could not copy c1 map to output folder: %s', msgC1);
end
[okR1, msgR1] = copyfile(r1Path, usedR1CopyPath);
if ~okR1
    warning('Could not copy R1 map to output folder: %s', msgR1);
end

t1Map = zeros(size(r1), 'like', r1);
validT1 = isfinite(r1) & r1 > 0;
t1Map(validT1) = 1 ./ r1(validT1);
local_write_float_nifti(r1Path, usedT1CopyPath, t1Map, endsWith(r1Path, '.gz'));

nBins = numel(binEdges) - 1;
nVisBins = 5;
visBinEdges = [0.00001 0.2 0.4 0.6 0.8 1.1];
visCmap = local_linerized_cmap(nVisBins);

cmap = local_linerized_cmap(nBins);

% Initialize combined mask to accumulate all visualization bins with their bin indices
combinedMaskData = zeros(size(c1), 'uint8');
visCombinedMaskData = zeros(size(c1), 'uint8');

visRows = table();
visVarNames = {'subject','bin_index','c1_lower','c1_upper','n_voxels', ...
    'mean_r1','median_r1','mean_t1_from_mean_r1','median_t1_from_median_r1', ...
    'mask_file'};
visT1Distributions = cell(nVisBins, 1);

rows = table();
summaryVarNames = {'subject','bin_index','c1_lower','c1_upper','n_voxels', ...
    'mean_r1','median_r1','mean_t1_from_mean_r1','median_t1_from_median_r1', ...
    'mask_file'};

t1Distributions = cell(nBins, 1);

for b = 1:nBins
    low = binEdges(b);
    high = binEdges(b+1);

    if b < nBins
        mask = c1 >= low & c1 < high;
    else
        mask = c1 >= low & c1 <= high;
    end

    mask = mask & isfinite(c1) & isfinite(r1);

    binTag = sprintf('c1_%s_to_%s', safe_num(low), safe_num(high));
    maskFile = fullfile(maskOutDir, sprintf('%s_%s_mask.nii', subjectId, binTag));
    % Write per-bin mask with bin index as value (not binary 0/1)
    maskIndexed = zeros(size(mask), 'uint8');
    maskIndexed(mask) = uint8(b);
    local_write_mask_nifti(spmC1Path, maskFile, maskIndexed, cfg.saveGzMasks);
    % Accumulate into combined mask
    combinedMaskData(mask) = b;

    r1Vals = r1(mask);
    r1Vals = r1Vals(isfinite(r1Vals) & r1Vals > 0);
    t1Distributions{b} = 1 ./ r1Vals;

    if isempty(r1Vals)
        meanR1 = NaN;
        medianR1 = NaN;
        meanT1 = NaN;
        medianT1 = NaN;
        nVox = 0;
    else
        meanR1 = mean(r1Vals, 'omitnan');
        medianR1 = median(r1Vals, 'omitnan');
        meanT1 = 1 ./ meanR1;
        medianT1 = 1 ./ medianR1;
        nVox = numel(r1Vals);
    end

    rows = [rows; table(string(subjectId), b, low, high, nVox, meanR1, medianR1, meanT1, medianT1, string(maskFile), ...
        'VariableNames', summaryVarNames)]; %#ok<AGROW>

    fig = local_plot_overlay_bin(r1, mask, cmap(b,:), cfg.nSlices, subjectId, low, high, nVox);
    exportgraphics(fig, fullfile(figOutDir, sprintf('%s_%s_overlay.png', subjectId, binTag)), 'Resolution', 220);
    close(fig);
end

% Build the 5-bin visualization masks/overlays using the same statistics fields.
for b = 1:nVisBins
    low = visBinEdges(b);
    high = visBinEdges(b+1);

    if b < nVisBins
        mask = c1 >= low & c1 < high;
    else
        mask = c1 >= low & c1 <= high;
    end

    mask = mask & isfinite(c1) & isfinite(r1);

    binTag = sprintf('c1_%s_to_%s', safe_num(low), safe_num(high));
    maskFile = fullfile(maskOutDir, sprintf('%s_%s_mask.nii', subjectId, binTag));
    maskIndexed = zeros(size(mask), 'uint8');
    maskIndexed(mask) = uint8(b);
    local_write_mask_nifti(spmC1Path, maskFile, maskIndexed, cfg.saveGzMasks);
    visCombinedMaskData(mask) = b;

    r1Vals = r1(mask);
    r1Vals = r1Vals(isfinite(r1Vals) & r1Vals > 0);
    visT1Distributions{b} = 1 ./ r1Vals;

    if isempty(r1Vals)
        meanR1 = NaN;
        medianR1 = NaN;
        meanT1 = NaN;
        medianT1 = NaN;
        nVox = 0;
    else
        meanR1 = mean(r1Vals, 'omitnan');
        medianR1 = median(r1Vals, 'omitnan');
        meanT1 = 1 ./ meanR1;
        medianT1 = 1 ./ medianR1;
        nVox = numel(r1Vals);
    end

    visRows = [visRows; table(string(subjectId), b, low, high, nVox, meanR1, medianR1, meanT1, medianT1, string(maskFile), ...
        'VariableNames', visVarNames)]; %#ok<AGROW>

    fig = local_plot_overlay_bin(r1, mask, visCmap(b,:), cfg.nSlices, subjectId, low, high, nVox);
    exportgraphics(fig, fullfile(figOutDir, sprintf('%s_%s_overlay.png', subjectId, binTag)), 'Resolution', 220);
    close(fig);
end

summaryCsv = fullfile(tableOutDir, sprintf('%s_c1_bin_r1_t1_summary.csv', subjectId));
writetable(rows, summaryCsv);

visSummaryCsv = fullfile(tableOutDir, sprintf('%s_c1_5bin_r1_t1_summary.csv', subjectId));
writetable(visRows, visSummaryCsv);

% Write combined mask (all bins with their indices in one file)
combinedMaskTag = 'c1_bin_combined';
combinedMaskFile = fullfile(maskOutDir, sprintf('%s_%s_mask.nii', subjectId, combinedMaskTag));
local_write_mask_nifti(spmC1Path, combinedMaskFile, combinedMaskData, cfg.saveGzMasks);

visCombinedMaskTag = 'c1_5bin_combined';
visCombinedMaskFile = fullfile(maskOutDir, sprintf('%s_%s_mask.nii', subjectId, visCombinedMaskTag));
local_write_mask_nifti(spmC1Path, visCombinedMaskFile, visCombinedMaskData, cfg.saveGzMasks);

% Generate and save FreeView colormaps
blue2redColormapPath = fullfile(outDir, 'c1_bin_colormap_blue2red_5bins.txt');
local_save_colormap_freeview(blue2redColormapPath, visBinEdges, local_blue2red_cmap(256));

plasmaColormapPath = fullfile(outDir, 'c1_bin_colormap_plasma_5bins.txt');
local_save_colormap_freeview(plasmaColormapPath, visBinEdges, local_plasma_colormap(256));

figAll = local_plot_summary_curves(rows, subjectId, t1Distributions);
exportgraphics(figAll, fullfile(figOutDir, sprintf('%s_c1_bin_summary_curves.png', subjectId)), 'Resolution', 220);
close(figAll);

figViolin = local_plot_t1_violin_figure(rows, subjectId, t1Distributions);
exportgraphics(figViolin, fullfile(figOutDir, sprintf('%s_c1_bin_t1_violin.png', subjectId)), 'Resolution', 220);
close(figViolin);

figBox = local_plot_t1_boxplot_figure(rows, subjectId, t1Distributions);
exportgraphics(figBox, fullfile(figOutDir, sprintf('%s_c1_bin_t1_boxplot.png', subjectId)), 'Resolution', 220);
close(figBox);

figVisViolin = local_plot_t1_violin_figure(visRows, subjectId, visT1Distributions);
exportgraphics(figVisViolin, fullfile(figOutDir, sprintf('%s_c1_5bin_t1_violin.png', subjectId)), 'Resolution', 220);
close(figVisViolin);

figVisViolinFull = local_plot_t1_violin_figure(visRows, subjectId, visT1Distributions, false);
exportgraphics(figVisViolinFull, fullfile(figOutDir, sprintf('%s_c1_5bin_t1_violin_full.png', subjectId)), 'Resolution', 220);
close(figVisViolinFull);

figVisBox = local_plot_t1_boxplot_figure(visRows, subjectId, visT1Distributions);
exportgraphics(figVisBox, fullfile(figOutDir, sprintf('%s_c1_5bin_t1_boxplot.png', subjectId)), 'Resolution', 220);
close(figVisBox);

out = struct();
out.subjectId = subjectId;
out.subjectOutDir = subjectOutDir;
out.maskOutDir = maskOutDir;
out.figOutDir = figOutDir;
out.tableOutDir = tableOutDir;
out.inputOutDir = inputOutDir;
out.summaryTable = rows;
out.summaryCsv = summaryCsv;
out.visSummaryCsv = visSummaryCsv;
out.binEdges = binEdges;
out.visBinEdges = visBinEdges;
out.usedC1CopyPath = usedC1CopyPath;
out.usedR1CopyPath = usedR1CopyPath;
out.combinedMaskPath = combinedMaskFile;
out.visCombinedMaskPath = visCombinedMaskFile;
out.blue2redColormapPath = blue2redColormapPath;
out.plasmaColormapPath = plasmaColormapPath;

fprintf('[overlay-analysis] Subject %s completed. Output: %s\n', subjectId, subjectOutDir);

end

function fig = local_plot_overlay_bin(r1, mask, rgbColor, nSlices, subjectId, low, high, nVox)

zAny = squeeze(any(any(mask,1),2));
zIdx = find(zAny);

if isempty(zIdx)
    zAll = round(size(r1,3)/2);
    zSel = repmat(zAll, 1, nSlices);
else
    if numel(zIdx) <= nSlices
        zSel = zIdx(:)';
        if numel(zSel) < nSlices
            zSel = [zSel repmat(zSel(end), 1, nSlices-numel(zSel))];
        end
    else
        zSel = round(linspace(zIdx(1), zIdx(end), nSlices));
    end
end

r1Finite = r1(isfinite(r1));
if isempty(r1Finite)
    climVals = [0 1];
else
    climVals = prctile(r1Finite, [1 99]);
    if climVals(1) == climVals(2)
        climVals(2) = climVals(1) + eps;
    end
end

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 420*nSlices 420]);
tl = tiledlayout(1, nSlices, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>
legendLabel = sprintf('Bin mask: c1 in [%.4f, %.4f%s', low, high, ternary(high > 1, ']', ')'));
for i = 1:nSlices
    nexttile(i);
    z = zSel(i);

    base = rot90(r1(:,:,z));
    ov = rot90(mask(:,:,z));

    imagesc(base);
    axis image off;
    colormap(gca, gray);
    caxis(climVals);
    hold on;

    overlayRgb = zeros([size(ov), 3]);
    overlayRgb(:,:,1) = rgbColor(1);
    overlayRgb(:,:,2) = rgbColor(2);
    overlayRgb(:,:,3) = rgbColor(3);
    h = image(overlayRgb);
    set(h, 'AlphaData', 0.55 * ov);

    if i == 1
        hLeg = plot(nan, nan, 's', ...
            'MarkerFaceColor', rgbColor, ...
            'MarkerEdgeColor', rgbColor, ...
            'MarkerSize', 10, ...
            'LineStyle', 'none', ...
            'DisplayName', legendLabel);
        legend(hLeg, 'Location', 'southoutside', 'Box', 'off');
    end

    title(sprintf('z=%d', z), 'Interpreter', 'none');
end

sgtitle(sprintf('%s | c1 in [%.4f, %.4f%s | voxels=%d', ...
    subjectId, low, high, ternary(high > 1, ']', ')'), nVox), 'Interpreter', 'none');

end

function fig = local_plot_summary_curves(T, subjectId, t1Distributions)

centers = 0.5*(T.c1_lower + T.c1_upper);
centersBar = 0.5*(T.c1_lower + min(T.c1_upper, 1.0));
nBins = numel(centers);
binColors = local_linerized_cmap(nBins);

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1760 460]);
tl = tiledlayout(1, 4, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>

meanColor = [0.11 0.32 0.62];
medianColor = [0.78 0.32 0.14];

styleAxes = @() set(gca, ...
    'FontName', 'Arial', ...
    'FontSize', 12, ...
    'LineWidth', 1.0, ...
    'TickDir', 'out', ...
    'Box', 'off', ...
    'XMinorTick', 'off', ...
    'YMinorTick', 'on');

curveLineWidth = 2.0;
curveMarkerSize = 5.5;
legendFontSize = 10;
titleFontSize = 12;
labelFontSize = 12;

nexttile(1);
hMeanR1 = plot(centers, T.mean_r1, '-o', 'LineWidth', curveLineWidth, 'MarkerSize', curveMarkerSize, ...
    'Color', meanColor, 'DisplayName', 'Mean R1');
hold on;
hMedianR1 = plot(centers, T.median_r1, '-s', 'LineWidth', curveLineWidth, 'MarkerSize', curveMarkerSize, ...
    'Color', medianColor, 'DisplayName', 'Median R1');
xlabel('c1 bin center', 'FontSize', labelFontSize);
ylabel('R1', 'FontSize', labelFontSize);
grid on;
legend([hMeanR1, hMedianR1], 'Location', 'northwest', 'FontSize', legendFontSize, 'Box', 'off');
title('R1 by c1 bin', 'FontSize', titleFontSize);
styleAxes();

nexttile(2);
hMeanT1 = plot(centers, T.mean_t1_from_mean_r1, '-o', 'LineWidth', curveLineWidth, 'MarkerSize', curveMarkerSize, ...
    'Color', meanColor, 'DisplayName', 'T1 from mean R1');
hold on;
hMedianT1 = plot(centers, T.median_t1_from_median_r1, '-s', 'LineWidth', curveLineWidth, 'MarkerSize', curveMarkerSize, ...
    'Color', medianColor, 'DisplayName', 'T1 from median R1');
xlabel('c1 bin center', 'FontSize', labelFontSize);
ylabel('T1 (=1/R1)', 'FontSize', labelFontSize);
grid on;
legend([hMeanT1, hMedianT1], 'Location', 'northwest', 'FontSize', legendFontSize, 'Box', 'off');
title('T1 by c1 bin', 'FontSize', titleFontSize);
styleAxes();

nexttile(3);
hBar = bar(centersBar, T.n_voxels, 'FaceColor', 'flat');
hBar.CData = binColors;
xlabel('c1 bin center', 'FontSize', labelFontSize);
ylabel('Voxel count', 'FontSize', labelFontSize);
grid on;
title('Voxel count by c1 bin', 'FontSize', titleFontSize);
styleAxes();
xlim([0 1]);
xticks(0:0.1:1);

nexttile(4);
binPositions = 1:nBins;
binLabels = local_c1_bin_labels(T.c1_lower, T.c1_upper);
local_plot_t1_violins(binPositions, t1Distributions, binColors);
xlabel('c1 bin', 'FontSize', labelFontSize);
ylabel('T1 (=1/R1)', 'FontSize', labelFontSize);
title('T1 distribution by c1 bin', 'FontSize', titleFontSize);
grid on;
styleAxes();

xticks(binPositions);
xticklabels(binLabels);
xtickangle(45);

set(findall(fig, '-property', 'FontName'), 'FontName', 'Arial');
set(findall(fig, '-property', 'FontSize'), 'FontSize', 12);

sgtitle(sprintf('%s | c1-bin overlay summary', subjectId), 'Interpreter', 'none');

end

function fig = local_plot_t1_violin_figure(T, subjectId, t1Distributions, useTrim)

if nargin < 4
    useTrim = true;
end

nBins = numel(T.c1_lower);
binPositions = 1:nBins;
binLabels = local_c1_bin_labels(T.c1_lower, T.c1_upper);
binColors = local_linerized_cmap(nBins);

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 520]);
axesHandle = axes(fig);
local_plot_t1_violins(binPositions, t1Distributions, binColors, useTrim);
xlabel('c1 bin', 'FontSize', 12);
ylabel('T1 (=1/R1)', 'FontSize', 12);
title(sprintf('%s | T1 distribution by c1 bin', subjectId), 'Interpreter', 'none', 'FontSize', 12);
grid on;
set(gca, 'FontName', 'Arial', 'FontSize', 12, 'LineWidth', 1.0, 'TickDir', 'out', 'Box', 'off', ...
    'XMinorTick', 'off', 'YMinorTick', 'on');
xlim([0.5 nBins + 0.85]);
xticks(binPositions);
xticklabels(binLabels);
xtickangle(45);

end

function local_plot_t1_violins(centers, t1Distributions, binColors, useTrim)

if nargin < 4
    useTrim = true;
end

hold on;
box on;

for i = 1:numel(t1Distributions)
    vals = t1Distributions{i};
    vals = vals(isfinite(vals));
    if isempty(vals)
        continue;
    end

    if useTrim
        vals = local_trim_for_violin(vals);
    end

    [densityX, densityY] = local_distribution_density(vals);
    if isempty(densityX) || isempty(densityY)
        continue;
    end

    densityX = densityX(:)';
    densityY = densityY(:)';
    if max(densityY) > 0
        densityY = densityY ./ max(densityY);
    end

    halfWidth = 0.25;
    violinWidth = halfWidth * densityY;
    xLeft = centers(i) - violinWidth;
    xRight = centers(i) + violinWidth;
    patch([xLeft fliplr(xRight)], [densityX fliplr(densityX)], binColors(i, :), ...
        'FaceAlpha', 0.75, 'EdgeColor', binColors(i, :), 'LineWidth', 0.8);

    medVal = median(vals, 'omitnan');
    plot([centers(i)-0.012 centers(i)+0.012], [medVal medVal], 'k-', 'LineWidth', 1.2);
end

xlim([min(centers) - 0.5, max(centers) + 0.85]);

end

function fig = local_plot_t1_boxplot_figure(T, subjectId, t1Distributions)

centers = 1:numel(T.c1_lower);
nBins = numel(centers);
binLabels = local_c1_bin_labels(T.c1_lower, T.c1_upper);
binColors = local_linerized_cmap(nBins);

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 520]);
axes(fig);
hold on;
box on;

for i = 1:numel(t1Distributions)
    vals = t1Distributions{i};
    vals = vals(isfinite(vals));
    if isempty(vals)
        continue;
    end

    vals = vals(vals >= 0);
    if isempty(vals)
        continue;
    end

    q1 = prctile(vals, 25);
    med = median(vals, 'omitnan');
    q3 = prctile(vals, 75);
    iqrVal = q3 - q1;
    lowerWhisker = max(min(vals), q1 - 1.5 * iqrVal);
    upperWhisker = min(max(vals), q3 + 1.5 * iqrVal);

    boxWidth = 0.125;
    patch([centers(i)-boxWidth centers(i)+boxWidth centers(i)+boxWidth centers(i)-boxWidth], ...
        [q1 q1 q3 q3], binColors(i, :), 'FaceAlpha', 1.0, 'EdgeColor', binColors(i, :), 'LineWidth', 1.0);
    plot([centers(i) centers(i)], [lowerWhisker q1], '-', 'Color', 'k', 'LineWidth', 1.0);
    plot([centers(i) centers(i)], [q3 upperWhisker], '-', 'Color', 'k', 'LineWidth', 1.0);
    plot([centers(i)-boxWidth*0.6 centers(i)+boxWidth*0.6], [med med], 'k-', 'LineWidth', 1.4);
    plot([centers(i)-boxWidth*0.4 centers(i)+boxWidth*0.4], [lowerWhisker lowerWhisker], '-', 'Color', 'k', 'LineWidth', 1.0);
    plot([centers(i)-boxWidth*0.4 centers(i)+boxWidth*0.4], [upperWhisker upperWhisker], '-', 'Color', 'k', 'LineWidth', 1.0);
end

xlim([0.5 nBins + 0.85]);
xticks(centers);
xticklabels(binLabels);
xtickangle(45);
grid on;
set(gca, 'FontName', 'Arial', 'FontSize', 12, 'LineWidth', 1.0, 'TickDir', 'out', 'Box', 'off', ...
    'XMinorTick', 'off', 'YMinorTick', 'on');
xlabel('c1 bin center', 'FontSize', 12);
ylabel('T1 (=1/R1)', 'FontSize', 12);
title(sprintf('%s | T1 boxplot by c1 bin', subjectId), 'Interpreter', 'none', 'FontSize', 12);

end

function [densityX, densityY] = local_distribution_density(values)

values = values(isfinite(values));
if numel(values) < 2
    densityX = values;
    densityY = ones(size(values));
    return;
end

try
    [densityY, densityX] = ksdensity(values, 'NumPoints', 120);
catch
    nEdges = min(25, max(8, round(sqrt(numel(values)))));
    [counts, edges] = histcounts(values, nEdges, 'Normalization', 'pdf');
    densityX = edges(1:end-1) + diff(edges) / 2;
    densityY = counts;
end

end

function trimmed = local_trim_for_violin(values)

values = values(isfinite(values));
if numel(values) < 5
    trimmed = values;
    return;
end

lo = prctile(values, 1);
hi = prctile(values, 99);
trimmed = values(values >= lo & values <= hi);
if numel(trimmed) < 5
    trimmed = values;
end

end

function labels = local_c1_bin_labels(lowVals, highVals)

lowVals = lowVals(:)';
highVals = highVals(:)';
labels = strings(size(lowVals));

for i = 1:numel(lowVals)
    lowDisp = max(0, lowVals(i));
    highDisp = min(1.0, highVals(i));
    labels(i) = sprintf('%.1f-%.1f', lowDisp, highDisp);
end

end

function local_write_mask_nifti(templatePath, outFileNii, maskData, saveGz)

if endsWith(templatePath, '.gz')
    tmp = gunzip(templatePath);
    unzipped = tmp{1};
    c = onCleanup(@() local_delete_if_exists(unzipped));
    V = spm_vol(unzipped);
    clear c
else
    V = spm_vol(templatePath);
end

Vout = V;
Vout.fname = outFileNii;
Vout.dt = [4 0];
Vout.descrip = 'c1-bin overlay mask';
spm_write_vol(Vout, uint8(maskData));

if saveGz
    gzip(outFileNii);
end

end

function local_write_float_nifti(templatePath, outFileNii, volumeData, saveGz)

if endsWith(templatePath, '.gz')
    tmp = gunzip(templatePath);
    unzipped = tmp{1};
    c = onCleanup(@() local_delete_if_exists(unzipped));
    V = spm_vol(unzipped);
    clear c
else
    V = spm_vol(templatePath);
end

Vout = V;
Vout.fname = outFileNii;
Vout.dt = [16 0];
Vout.descrip = 'c1-bin overlay T1 map';
Vout.pinfo = [1; 0; 0];
Vout = spm_create_vol(Vout);
spm_write_vol(Vout, single(volumeData));

if saveGz
    gzip(outFileNii);
end

end

function data = local_read_nifti(filePath)

if endsWith(filePath, '.gz')
    tmp = gunzip(filePath);
    unzipped = tmp{1};
    c = onCleanup(@() local_delete_if_exists(unzipped));
    V = spm_vol(unzipped);
    data = spm_read_vols(V);
    clear c
else
    V = spm_vol(filePath);
    data = spm_read_vols(V);
end

end

function local_delete_if_exists(filePath)
if exist(filePath, 'file')
    delete(filePath);
end
end

function s = safe_num(x)
s = strrep(sprintf('%.4f', x), '.', 'p');
end

function y = ternary(cond, a, b)
if cond
    y = a;
else
    y = b;
end
end

function local_save_colormap_freeview(filePath, binEdges, fullMap)
% Generate viridis colormap for FreeView/FreeSurfer LUT format.
% Maps values 0-nBins with appropriate colors.
%
% Viridis colormap: dark purple/blue (low) -> green -> yellow (high)

binEdges = binEdges(:)';
nBins = numel(binEdges) - 1;

sampleIdx = round(linspace(1, size(fullMap, 1), nBins));
sampleMap = fullMap(sampleIdx, :);

% Open file for writing
fid = fopen(filePath, 'w');
if fid < 0
    error('Cannot open colormap file: %s', filePath);
end

% Write header
fprintf(fid, '#!ascii label, index, R, G, B, A\n');
fprintf(fid, '# FreeSurfer colormap for c1 bin overlays\n');
fprintf(fid, '# Labels show c1 interval thresholds used for each bin\n');
fprintf(fid, '0 None 0 0 0 0\n'); % Value 0 = transparent

% Write colors for each bin
for binIdx = 1:nBins
    low = binEdges(binIdx);
    high = binEdges(binIdx+1);
    intervalLabel = sprintf('%.3f-%.3f', low, high);
    rgb = sampleMap(binIdx, :); % [R G B] in [0, 1]
    r = round(rgb(1) * 255);
    g = round(rgb(2) * 255);
    b = round(rgb(3) * 255);
    a = 0; % FreeSurfer LUT convention: 0 = opaque
    fprintf(fid, '%d %s %d %d %d %d\n', binIdx, intervalLabel, r, g, b, a);
end

fclose(fid);
fprintf('[colormap] Saved FreeView colormap: %s\n', filePath);

end

function cmap = local_linerized_cmap(n)

sourceMap = local_linerized_cmap_source();
if n <= 0
    cmap = zeros(0, 3);
    return;
end

sampleIdx = round(linspace(1, size(sourceMap, 1), n));
cmap = sourceMap(sampleIdx, :);

end

function cmap = local_blue2red_cmap(n)

sourceMap = local_blue2red_cmap_source();
if n <= 0
    cmap = zeros(0, 3);
    return;
end

sampleIdx = round(linspace(1, size(sourceMap, 1), n));
cmap = sourceMap(sampleIdx, :);

end

function sourceMap = local_blue2red_cmap_source()

persistent cachedMap cachedPath
mapPath = local_blue2red_cmap_path();

if isempty(cachedMap) || isempty(cachedPath) || ~strcmp(cachedPath, mapPath)
    if ~isfile(mapPath)
        error('Could not find corrected blue2red colormap file: %s', mapPath);
    end
    loaded = load(mapPath, 'map');
    if ~isfield(loaded, 'map')
        error('Corrected blue2red file does not contain variable ''map'': %s', mapPath);
    end
    cachedMap = double(loaded.map);
    cachedPath = mapPath;
end

sourceMap = cachedMap;

end

function mapPath = local_blue2red_cmap_path()

codeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
mapPath = fullfile(codeRoot,'src', 'brain_colours', 'niivue_corrected', 'blue2red.mat');

end

function sourceMap = local_linerized_cmap_source()

persistent cachedMap cachedPath
mapPath = local_linerized_cmap_path();

if isempty(cachedMap) || isempty(cachedPath) || ~strcmp(cachedPath, mapPath)
    if ~isfile(mapPath)
        error('Could not find linerized colormap file: %s', mapPath);
    end
    loaded = load(mapPath, 'map');
    if ~isfield(loaded, 'map')
        error('Colormap file does not contain variable ''map'': %s', mapPath);
    end
    cachedMap = double(loaded.map);
    cachedPath = mapPath;
end

sourceMap = cachedMap;

end

function mapPath = local_linerized_cmap_path()

codeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
mapPath = fullfile(codeRoot, 'brain_colours', 'braincolour_maps', 'mat_maps', 'bc_viridis.mat');

end

function cmap = local_plasma_colormap(n)

anchors = [
    13 8 135;
    75 3 161;
    126 3 167;
    169 34 150;
    203 70 121;
    229 107 93;
    248 148 65;
    253 195 40;
    240 249 33
] / 255;

xi = linspace(0, 1, size(anchors, 1));
xq = linspace(0, 1, n)';
cmap = interp1(xi, anchors, xq, 'pchip');

end
