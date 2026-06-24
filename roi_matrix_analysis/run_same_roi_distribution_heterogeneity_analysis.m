function out = run_same_roi_distribution_heterogeneity_analysis(cfg)

requiredFields = {'outputRoot','sameRoiComparisonCsv','roiTableCsv','extractionCfg','c1Threshold','useErodedSubcorticalAsegGM','metricNames'};
for i = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{i})
        error('Missing cfg field: %s', requiredFields{i});
    end
end

mkdir(cfg.outputRoot);

if ~isfield(cfg, 'summaryTableCsv') || isempty(cfg.summaryTableCsv)
    cfg.summaryTableCsv = fullfile(cfg.outputRoot, 'same_roi_distribution_heterogeneity_summary.csv');
end
if ~isfield(cfg, 'plotOnly') || isempty(cfg.plotOnly)
    cfg.plotOnly = false;
end
if ~isfield(cfg, 'useParallel') || isempty(cfg.useParallel)
    cfg.useParallel = false;
end
if ~isfield(cfg, 'plotFull') || isempty(cfg.plotFull)
    cfg.plotFull = true;
end
if ~isfield(cfg, 'plotReduced') || isempty(cfg.plotReduced)
    cfg.plotReduced = true;
end
if ~isfield(cfg, 'reducedNBin') || isempty(cfg.reducedNBin)
    cfg.reducedNBin = 3;
end
if ~isfield(cfg, 'reducedClassAware') || isempty(cfg.reducedClassAware)
    cfg.reducedClassAware = true;  % true = nBin per class; false = nBin overall regardless of class
end
if ~isfield(cfg, 'roiClass') || isempty(cfg.roiClass)
    cfg.roiClass = 'all';  % 'all' | 'cortical' | 'subcortical'
end

comparisonTable = readtable(cfg.sameRoiComparisonCsv, 'TextType', 'string');
roiTable = readtable(cfg.roiTableCsv, 'TextType', 'string');

if ~ismember('roi', comparisonTable.Properties.VariableNames)
    error('same-ROI comparison table is missing roi column: %s', cfg.sameRoiComparisonCsv);
end
if ~ismember('roi', roiTable.Properties.VariableNames) || ~ismember('subject', roiTable.Properties.VariableNames) || ~ismember('segid', roiTable.Properties.VariableNames)
    error('ROI table must contain roi, subject, and segid columns: %s', cfg.roiTableCsv);
end

comparisonTable.roi = normalize_same_roi_names(comparisonTable.roi);
roiTable.roi = normalize_same_roi_names(roiTable.roi);
roiTable.subject = string(roiTable.subject);
if ismember('roi_class', roiTable.Properties.VariableNames)
    roiTable.roi_class = lower(string(roiTable.roi_class));
else
    roiTable.roi_class = repmat("unknown", height(roiTable), 1);
end

roiTable = roiTable(ismember(roiTable.roi, string(comparisonTable.roi)), :);
roiTable = roiTable(roiTable.roi_class == "cortical" | roiTable.roi_class == "subcortical", :);
if ~strcmpi(cfg.roiClass, 'all')
    roiTable = roiTable(roiTable.roi_class == lower(string(cfg.roiClass)), :);
end

if isempty(roiTable)
    error('No ROI rows matched the same-ROI comparison table.');
end

comparisonTable = comparisonTable(ismember(string(comparisonTable.roi), unique(roiTable.roi, 'stable')), :);

roiOrder = unique(roiTable.roi, 'stable');
if cfg.plotOnly
    if ~isfile(cfg.summaryTableCsv)
        error('Plot-only mode requested but summary table does not exist: %s', cfg.summaryTableCsv);
    end
    summaryTable = readtable(cfg.summaryTableCsv, 'TextType', 'string');
    summaryTable.roi_class = lower(string(summaryTable.roi_class));
    if ~strcmpi(cfg.roiClass, 'all')
        summaryTable = summaryTable(summaryTable.roi_class == lower(string(cfg.roiClass)), :);
    end
    legendFile = fullfile(cfg.outputRoot, 'same_roi_group_legend.png');
    save_group_legend(legendFile);
    roiSummaryTable = summarize_heterogeneity_by_roi(summaryTable);
    generate_all_xmode_plots(summaryTable, roiSummaryTable, cfg.outputRoot, cfg.plotFull, cfg.plotReduced, cfg.reducedNBin, cfg.reducedClassAware);

    out = struct();
    out.outputRoot = cfg.outputRoot;
    out.summaryCsv = cfg.summaryTableCsv;
    out.legendFile = legendFile;
    out.summaryTable = summaryTable;
    return;
end

subjectList = unique(roiTable.subject, 'stable');
exCfg = cfg.extractionCfg;
subjectTables = cell(numel(subjectList), 1);

useParallel = logical(cfg.useParallel) && license('test', 'Distrib_Computing_Toolbox');
if useParallel
    parfor s = 1:numel(subjectList)
        subjectTables{s} = build_subject_distribution_rows(subjectList(s), roiTable, exCfg, cfg);
    end
else
    for s = 1:numel(subjectList)
        subjectTables{s} = build_subject_distribution_rows(subjectList(s), roiTable, exCfg, cfg);
    end
end

subjectTables = subjectTables(~cellfun(@isempty, subjectTables));
if isempty(subjectTables)
    error('No subject-level ROI distributions could be extracted.');
end

subjectTable = vertcat(subjectTables{:});
if isempty(subjectTable)
    error('No subject-level ROI distribution rows were created.');
end

summaryTable = outerjoin(subjectTable, comparisonTable, 'Keys', 'roi', 'MergeKeys', true, 'Type', 'left');
summaryTable = sortrows(summaryTable, {'roi', 'subject'});
if ~strcmpi(cfg.roiClass, 'all')
    summaryTable = summaryTable(lower(string(summaryTable.roi_class)) == lower(string(cfg.roiClass)), :);
end

summaryCsv = cfg.summaryTableCsv;
writetable(summaryTable, summaryCsv);

legendFile = fullfile(cfg.outputRoot, 'same_roi_group_legend.png');
save_group_legend(legendFile);

roiSummaryTable = summarize_heterogeneity_by_roi(summaryTable);
generate_all_xmode_plots(summaryTable, roiSummaryTable, cfg.outputRoot, cfg.plotFull, cfg.plotReduced, cfg.reducedNBin, cfg.reducedClassAware);

out = struct();
out.outputRoot = cfg.outputRoot;
out.summaryCsv = summaryCsv;
out.legendFile = legendFile;
out.summaryTable = summaryTable;

end

%% ========================================================================
function generate_all_xmode_plots(summaryTable, roiSummaryTable, outputRoot, plotFull, plotReduced, reducedNBin, reducedClassAware)
if nargin < 4 || isempty(plotFull);          plotFull          = true; end
if nargin < 5 || isempty(plotReduced);       plotReduced       = true; end
if nargin < 6 || isempty(reducedNBin);       reducedNBin       = 3;    end
if nargin < 7 || isempty(reducedClassAware); reducedClassAware = true; end

% ---- Derive subject-level columns ----------------------------------------
summaryTable.abs_r1_skewness            = abs(summaryTable.r1_skewness);
summaryTable.abs_ratio_skewness         = abs(summaryTable.ratio_skewness);
summaryTable.abs_icvf_skewness          = abs(summaryTable.icvf_skewness);
summaryTable.diff_r1_ratio_skewness     = summaryTable.r1_skewness - summaryTable.ratio_skewness;
summaryTable.abs_diff_r1_ratio_skewness = abs(summaryTable.diff_r1_ratio_skewness);
summaryTable.diff_r1_ratio_entropy      = summaryTable.r1_entropy  - summaryTable.ratio_entropy;

% ---- Derive ROI-level abs-of-mean columns --------------------------------
roiSummaryTable.abs_r1_mean_skewness_mean    = abs(roiSummaryTable.r1_skewness_mean);
roiSummaryTable.abs_r1_mean_skewness_std     = roiSummaryTable.r1_skewness_std;
roiSummaryTable.abs_ratio_mean_skewness_mean = abs(roiSummaryTable.ratio_skewness_mean);
roiSummaryTable.abs_ratio_mean_skewness_std  = roiSummaryTable.ratio_skewness_std;
roiSummaryTable.abs_icvf_mean_skewness_mean  = abs(roiSummaryTable.icvf_skewness_mean);
roiSummaryTable.abs_icvf_mean_skewness_std   = roiSummaryTable.icvf_skewness_std;

% ---- Compute per-ROI diff stats from subject table -----------------------
nRois = height(roiSummaryTable);
diff_skew_mean     = nan(nRois,1);  diff_skew_std      = nan(nRois,1);
abs_diff_skew_mean = nan(nRois,1);  abs_diff_skew_std  = nan(nRois,1);
diff_ent_mean      = nan(nRois,1);  diff_ent_std       = nan(nRois,1);

hasCN = ismember('case_name', summaryTable.Properties.VariableNames) && ...
        ismember('case_name', roiSummaryTable.Properties.VariableNames);

for ri = 1:nRois
    mk = string(summaryTable.roi) == string(roiSummaryTable.roi(ri));
    if hasCN
        mk = mk & string(summaryTable.case_name) == string(roiSummaryTable.case_name(ri));
    end
    v = summaryTable.diff_r1_ratio_skewness(mk); v = v(isfinite(v));
    if ~isempty(v); diff_skew_mean(ri) = mean(v); diff_skew_std(ri) = std(v); end
    av = summaryTable.abs_diff_r1_ratio_skewness(mk); av = av(isfinite(av));
    if ~isempty(av); abs_diff_skew_mean(ri) = mean(av); abs_diff_skew_std(ri) = std(av); end
    ev = summaryTable.diff_r1_ratio_entropy(mk); ev = ev(isfinite(ev));
    if ~isempty(ev); diff_ent_mean(ri) = mean(ev); diff_ent_std(ri) = std(ev); end
end

roiSummaryTable.diff_r1_ratio_skewness_mean          = diff_skew_mean;
roiSummaryTable.diff_r1_ratio_skewness_std           = diff_skew_std;
roiSummaryTable.abs_diff_r1_ratio_skewness_mean      = abs_diff_skew_mean;
roiSummaryTable.abs_diff_r1_ratio_skewness_std       = abs_diff_skew_std;
roiSummaryTable.abs_diff_r1_ratio_mean_skewness_mean = abs(diff_skew_mean);
roiSummaryTable.abs_diff_r1_ratio_mean_skewness_std  = diff_skew_std;
roiSummaryTable.diff_r1_ratio_entropy_mean           = diff_ent_mean;
roiSummaryTable.diff_r1_ratio_entropy_std            = diff_ent_std;

% ---- X-axis modes --------------------------------------------------------
xModes      = {'delta', 'voxelwise', 'roiwise'};
xFieldsSets = { ...
    {'r_r1_ratio_delta',     'r_r1_icvf_delta',     'r_ratio_icvf_delta'}, ...
    {'r_r1_ratio_voxelwise', 'r_r1_icvf_voxelwise', 'r_ratio_icvf_voxelwise'}, ...
    {'r_r1_ratio_same_roi',  'r_r1_icvf_same_roi',  'r_ratio_icvf_same_roi'} ...
};
xBaseLabels = {'Delta correlation', 'Voxelwise correlation', 'ROI-wise correlation'};
symmetricX  = [true, false, false];
xLabels     = {'R1-Ratio', 'R1-ICVF', 'Ratio-ICVF'};

% ---- Y-metric definitions ------------------------------------------------
yMetrics(1).folderName = 'metric_r1';
yMetrics(1).skewTypes  = build_skew_types( ...
    'r1_skewness', 'abs_r1_skewness', 'r1_entropy', ...
    'r1_skewness_mean', 'r1_skewness_std', ...
    'abs_r1_skewness_mean', 'abs_r1_skewness_std', ...
    'abs_r1_mean_skewness_mean', 'abs_r1_mean_skewness_std', ...
    'r1_entropy_mean', 'r1_entropy_std', 'R1');

yMetrics(2).folderName = 'metric_ratio';
yMetrics(2).skewTypes  = build_skew_types( ...
    'ratio_skewness', 'abs_ratio_skewness', 'ratio_entropy', ...
    'ratio_skewness_mean', 'ratio_skewness_std', ...
    'abs_ratio_skewness_mean', 'abs_ratio_skewness_std', ...
    'abs_ratio_mean_skewness_mean', 'abs_ratio_mean_skewness_std', ...
    'ratio_entropy_mean', 'ratio_entropy_std', 'Ratio');

yMetrics(3).folderName = 'metric_icvf';
yMetrics(3).skewTypes  = build_skew_types( ...
    'icvf_skewness', 'abs_icvf_skewness', 'icvf_entropy', ...
    'icvf_skewness_mean', 'icvf_skewness_std', ...
    'abs_icvf_skewness_mean', 'abs_icvf_skewness_std', ...
    'abs_icvf_mean_skewness_mean', 'abs_icvf_mean_skewness_std', ...
    'icvf_entropy_mean', 'icvf_entropy_std', 'ICVF');

yMetrics(4).folderName = 'metric_diff_r1_ratio';
yMetrics(4).skewTypes  = build_skew_types( ...
    'diff_r1_ratio_skewness', 'abs_diff_r1_ratio_skewness', 'diff_r1_ratio_entropy', ...
    'diff_r1_ratio_skewness_mean', 'diff_r1_ratio_skewness_std', ...
    'abs_diff_r1_ratio_skewness_mean', 'abs_diff_r1_ratio_skewness_std', ...
    'abs_diff_r1_ratio_mean_skewness_mean', 'abs_diff_r1_ratio_mean_skewness_std', ...
    'diff_r1_ratio_entropy_mean', 'diff_r1_ratio_entropy_std', 'R1-Ratio diff');

% ---- Full plots (all ROIs) -----------------------------------------------
if plotFull
    run_xmode_plot_loop(roiSummaryTable, outputRoot, xModes, xFieldsSets, xBaseLabels, symmetricX, xLabels, yMetrics);
end

% ---- Reduced plots: ROIs at extreme delta correlations -------------------
if plotReduced
    % Use only the first delta column (R1-Ratio) for selection so exactly
    % reducedNBin ROIs per level are chosen (class-aware: per class; class-unaware: overall).
    reducedRoiTable = select_extreme_delta_rois(roiSummaryTable, xFieldsSets{1}(1), reducedNBin, reducedClassAware);
    reducedRoot = fullfile(outputRoot, 'reduced');
    mkdir(reducedRoot);
    run_xmode_plot_loop(reducedRoiTable, reducedRoot, xModes, xFieldsSets, xBaseLabels, symmetricX, xLabels, yMetrics);
end

end

%% ========================================================================
function st = build_skew_types(skewSubj, absSkewSubj, entSubj, ...
    skewRoi, skewStd, absSkewRoi, absSkewStd, absMeanRoi, absMeanStd, ...
    entRoi, entStd, metricLabel)

volSubj = 'roi_vol_mm3';
volRoi  = 'roi_vol_mm3_mean';
volStd  = 'roi_vol_mm3_std';

% signed
st(1).name        = 'signed';
st(1).subjFields  = {skewSubj,   entSubj,  volSubj};
st(1).subjLabels  = {[metricLabel ' Skewness'],         [metricLabel ' Entropy'],         'ROI size'};
st(1).roiFields   = {skewRoi,    entRoi,   volRoi};
st(1).roiErrFields= {skewStd,    entStd,   volStd};
st(1).roiLabels   = {[metricLabel ' Skewness mean'],    [metricLabel ' Entropy mean'],    'ROI size mean'};
st(1).roiLabelsSD = {[metricLabel ' Skewness mean +/- SD'], [metricLabel ' Entropy mean +/- SD'], 'ROI size mean +/- SD'};

% mean(|skewness per subject|)
st(2).name        = 'abs_skewness';
st(2).subjFields  = {absSkewSubj, entSubj,  volSubj};
st(2).subjLabels  = {['|' metricLabel ' Skewness|'],            [metricLabel ' Entropy'],         'ROI size'};
st(2).roiFields   = {absSkewRoi,  entRoi,   volRoi};
st(2).roiErrFields= {absSkewStd,  entStd,   volStd};
st(2).roiLabels   = {['mean |' metricLabel ' Skewness|'],       [metricLabel ' Entropy mean'],    'ROI size mean'};
st(2).roiLabelsSD = {['mean |' metricLabel ' Skewness| +/- SD'], [metricLabel ' Entropy mean +/- SD'], 'ROI size mean +/- SD'};

% |mean(signed skewness)|
st(3).name        = 'abs_mean_skewness';
st(3).subjFields  = {absSkewSubj, entSubj,  volSubj};
st(3).subjLabels  = {['|' metricLabel ' Skewness|'],            [metricLabel ' Entropy'],         'ROI size'};
st(3).roiFields   = {absMeanRoi,  entRoi,   volRoi};
st(3).roiErrFields= {absMeanStd,  entStd,   volStd};
st(3).roiLabels   = {['|mean ' metricLabel ' Skewness|'],       [metricLabel ' Entropy mean'],    'ROI size mean'};
st(3).roiLabelsSD = {['|mean ' metricLabel ' Skewness| +/- SD'], [metricLabel ' Entropy mean +/- SD'], 'ROI size mean +/- SD'};

end

%% ========================================================================
function run_xmode_plot_loop(roiSummaryTable, outputRoot, xModes, xFieldsSets, xBaseLabels, symmetricX, xLabels, yMetrics)
% Shared plotting loop used by both full and reduced pipelines.
for ym = 1:numel(yMetrics)
    for m = 1:numel(xModes)
        for s = 1:numel(yMetrics(ym).skewTypes)
            st = yMetrics(ym).skewTypes(s);
            outDir = fullfile(outputRoot, yMetrics(ym).folderName, xModes{m}, st.name);
            mkdir(outDir);
            mFile = fullfile(outDir, 'heterogeneity_roi_mean_scatter.png');
            eFile = fullfile(outDir, 'heterogeneity_roi_mean_errorbars.png');
            plot_heterogeneity_roi_summary(roiSummaryTable, mFile, false, xFieldsSets{m}, xLabels, xBaseLabels{m}, symmetricX(m), st.roiFields, st.roiErrFields, st.roiLabels);
            plot_heterogeneity_roi_summary(roiSummaryTable, eFile, true,  xFieldsSets{m}, xLabels, xBaseLabels{m}, symmetricX(m), st.roiFields, st.roiErrFields, st.roiLabelsSD);
        end
    end
end
end

%% ========================================================================
function filteredTable = select_extreme_delta_rois(roiSummaryTable, deltaCol, nBin, classAware)
% Selects nBin ROIs per level (low / zero / high delta), exclusive bins.
% classAware=true:  nBin per class (cortical + subcortical separately).
% classAware=false: nBin overall regardless of class; dots still coloured by class.
if nargin < 4 || isempty(classAware); classAware = true; end
if iscell(deltaCol); deltaCol = deltaCol{1}; end
if ~ismember(deltaCol, roiSummaryTable.Properties.VariableNames)
    filteredTable = roiSummaryTable(false(height(roiSummaryTable),1), :);
    return;
end

if classAware
    classes      = {'cortical', 'subcortical'};
    selectedRois = string([]);
    for ci = 1:numel(classes)
        cls    = classes{ci};
        clsMsk = lower(string(roiSummaryTable.roi_class)) == cls;
        Tc     = roiSummaryTable(clsMsk, :);
        dv     = Tc.(deltaCol);
        valid  = isfinite(dv);
        Tc     = Tc(valid, :); dv = dv(valid);
        nRows  = height(Tc);
        if nRows < nBin * 3; continue; end
        [~, sortIdx] = sort(dv);
        lowIdx  = sortIdx(1:nBin);
        highIdx = sortIdx(nRows-nBin+1:nRows);
        remaining = setdiff((1:nRows)', union(lowIdx, highIdx));
        [~, zRank] = sort(abs(dv(remaining)));
        zeroIdx = remaining(zRank(1:nBin));
        selectedRois = [selectedRois; string(Tc.roi(lowIdx)); string(Tc.roi(zeroIdx)); string(Tc.roi(highIdx))];
    end
else
    % Class-unaware: pick nBin ROIs overall per level
    T      = roiSummaryTable;
    dv     = T.(deltaCol);
    valid  = isfinite(dv);
    T      = T(valid, :); dv = dv(valid);
    nRows  = height(T);
    if nRows < nBin * 3
        filteredTable = roiSummaryTable(false(height(roiSummaryTable),1), :);
        return;
    end
    [~, sortIdx] = sort(dv);
    lowIdx  = sortIdx(1:nBin);
    highIdx = sortIdx(nRows-nBin+1:nRows);
    remaining = setdiff((1:nRows)', union(lowIdx, highIdx));
    [~, zRank] = sort(abs(dv(remaining)));
    zeroIdx = remaining(zRank(1:nBin));
    selectedRois = [string(T.roi(lowIdx)); string(T.roi(zeroIdx)); string(T.roi(highIdx))];
end

filteredTable = roiSummaryTable(ismember(string(roiSummaryTable.roi), selectedRois), :);
end

%% ========================================================================
function plot_heterogeneity_scatter(T, outFile, xFields, xLabels, xBaseLabel, symmetricX, rowFields, rowLabels)

%DEPRECATED CAUSE UGLY

figure('Color', 'w', 'Position', [120 120 1600 1300]);
tl = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
firstAx = [];

for r = 1:3
    yField = rowFields{r};
    for c = 1:3
        xField = xFields{c};
        ax = nexttile;
        if isempty(firstAx)
            firstAx = ax;
        end
        hold(ax, 'on');

        good = isfinite(T.(xField)) & isfinite(T.(yField));
        roiClasses = lower(string(T.roi_class));
        corticalMask = good & roiClasses == "cortical";
        subcorticalMask = good & roiClasses == "subcortical";

        if any(corticalMask)
            scatter(ax, T.(xField)(corticalMask), T.(yField)(corticalMask), 38, 'filled', ...
                'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', 'LineWidth', 0.35, 'MarkerFaceAlpha', 0.8, ...
                'DisplayName', 'cortical');
        end
        if any(subcorticalMask)
            scatter(ax, T.(xField)(subcorticalMask), T.(yField)(subcorticalMask), 38, 'filled', ...
                'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', 'LineWidth', 0.35, 'MarkerFaceAlpha', 0.8, ...
                'DisplayName', 'subcortical');
        end

        x = T.(xField)(good);
        y = T.(yField)(good);
        if numel(x) >= 3 && numel(unique(x)) > 1
            p = polyfit(x, y, 1);
            xx = linspace(min(x), max(x), 100);
            yy = polyval(p, xx);
            plot(ax, xx, yy, 'k-', 'LineWidth', 1.2);
        end

        grid(ax, 'on');
        box(ax, 'on');
        ax.LineWidth = 1;
        ax.XColor = 'k';
        ax.YColor = 'k';

        xlabel(ax, sprintf('%s\n%s', xBaseLabel, xLabels{c}), 'Interpreter', 'none');
        ylabel(ax, rowLabels{r}, 'Interpreter', 'none');

        if symmetricX
            xAbsMax = max(abs([T.(xField)(good); 0]));
            xAbsMax = ceil(xAbsMax * 10) / 10;
            if xAbsMax > 0
                xlim(ax, [-xAbsMax xAbsMax]);
                xticks(ax, -xAbsMax:0.1:xAbsMax);
            end
        end

        if r < 3
            ax.XTickLabel = [];
        end
        if c > 1
            ax.YTickLabel = [];
        end
    end
end

legendHandles(1) = scatter(nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'cortical'); %#ok<AGROW>
legendHandles(2) = scatter(nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'subcortical'); %#ok<AGROW>
lgd = legend(firstAx, legendHandles, {'cortical', 'subcortical'}, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Interpreter', 'none');
lgd.Box = 'off';

exportgraphics(gcf, outFile, 'Resolution', 220);
close(gcf);

end

%% ========================================================================
function subjectTable = build_subject_distribution_rows(subjectId, roiTable, exCfg, cfg)

subjectId = string(subjectId);
subjectRows = roiTable(roiTable.subject == subjectId, :);

baseVars = { ...
    'subject', 'roi', 'segid', 'roi_class', 'n_voxels', 'roi_vol_mm3', ...
    'r1_skewness', 'r1_entropy', 'ratio_skewness', 'ratio_entropy', 'icvf_skewness', 'icvf_entropy'};
baseTypes = { ...
    'string', 'string', 'double', 'string', 'double', 'double', ...
    'double', 'double', 'double', 'double', 'double', 'double'};
subjectTable = table('Size', [0 numel(baseVars)], 'VariableTypes', baseTypes, 'VariableNames', baseVars);

if isempty(subjectRows)
    return;
end

labelFile = find_subject_file(exCfg.labelRootDir, char(subjectId), exCfg.labelPattern);
r1File = find_subject_file(exCfg.r1RootDir, char(subjectId), exCfg.r1Pattern);
ratioFile = find_subject_file(exCfg.ratioRootDir, char(subjectId), exCfg.ratioPattern);
icvfFile = find_subject_file(exCfg.noddiRootDir, char(subjectId), exCfg.noddiICVFPattern);

if isempty(labelFile) || isempty(r1File) || isempty(ratioFile) || isempty(icvfFile)
    warning('[same-roi-heterogeneity] Skipping %s due to missing label or metric files.', char(subjectId));
    return;
end

[labelImg, labelHdr] = read_nifti_with_spm(labelFile);
labelImg = round(double(labelImg));
r1Img = double(read_nifti_with_spm(r1File));
ratioImg = double(read_nifti_with_spm(ratioFile));
icvfImg = double(read_nifti_with_spm(icvfFile));

hasCortical = any(subjectRows.roi_class == "cortical");
if hasCortical
    c1File = find_subject_file(exCfg.c1RootDir, char(subjectId), exCfg.c1Pattern);
    if isempty(c1File)
        warning('[same-roi-heterogeneity] Missing c1 file for %s; cortical ROIs will be skipped.', char(subjectId));
        c1Img = [];
    else
        c1Img = double(read_nifti_with_spm(c1File));
    end
else
    c1Img = [];
end

if ~isequal(size(labelImg), size(r1Img), size(ratioImg), size(icvfImg))
    warning('[same-roi-heterogeneity] Size mismatch for %s; skipping subject.', char(subjectId));
    return;
end
if ~isempty(c1Img) && ~isequal(size(labelImg), size(c1Img))
    warning('[same-roi-heterogeneity] c1 size mismatch for %s; skipping subject.', char(subjectId));
    return;
end

voxelVolMm3 = abs(det(labelHdr.mat(1:3,1:3)));
rows = table();

for r = 1:height(subjectRows)
    roiName = string(subjectRows.roi(r));
    segid = double(subjectRows.segid(r));
    roiClass = lower(string(subjectRows.roi_class(r)));

    roiMask = labelImg == segid;
    if roiClass == "cortical"
        if isempty(c1Img)
            continue;
        end
        roiMask = roiMask & (c1Img > cfg.c1Threshold);
    elseif roiClass == "subcortical" && cfg.useErodedSubcorticalAsegGM
        for eLayer = 1:exCfg.numErosionLayers
            boundary = bwperim(roiMask);
            roiMask = roiMask & ~boundary;
        end
    end

    nVox = sum(roiMask(:));
    if nVox == 0
        continue;
    end

    roiVolMm3 = nVox * voxelVolMm3;

    r1Vals = r1Img(roiMask);
    ratioVals = ratioImg(roiMask);
    icvfVals = icvfImg(roiMask);

    r1Vals = r1Vals(isfinite(r1Vals) & r1Vals ~= 0);
    ratioVals = ratioVals(isfinite(ratioVals) & ratioVals ~= 0);
    icvfVals = icvfVals(isfinite(icvfVals) & icvfVals ~= 0);

    row = table( ...
        subjectId, roiName, segid, roiClass, nVox, roiVolMm3, ...
        compute_skewness(r1Vals), compute_entropy(r1Vals), ...
        compute_skewness(ratioVals), compute_entropy(ratioVals), ...
        compute_skewness(icvfVals), compute_entropy(icvfVals), ...
        'VariableNames', baseVars);

    rows = [rows; row]; %#ok<AGROW>
end

subjectTable = rows;

end

function H = compute_entropy(vals)

vals = double(vals);
vals = vals(isfinite(vals));
if numel(vals) < 2 || all(vals == vals(1))
    H = 0;
    return;
end

try
    counts = histcounts(vals, 'BinMethod', 'fd');
catch
    counts = histcounts(vals, 32);
end

counts = counts(:);
totalCounts = sum(counts);
if totalCounts <= 0
    H = NaN;
    return;
end

p = counts / totalCounts;
p = p(p > 0);
H = -sum(p .* log2(p));

end

%% ========================================================================
function s = compute_skewness(vals)

vals = double(vals);
vals = vals(isfinite(vals));
if numel(vals) < 3
    s = NaN;
    return;
end

s = skewness(vals);

end

%% ========================================================================
function groupName = roi_group_from_label(roiName)

roiName = lower(string(roiName));
roiBase = regexprep(roiName, '^(lh_|rh_)', '');
subcorticalPrefixes = [ ...
    "accumbens-area", "caudate", "putamen", "pallidum", "amygdala", ...
    "ventraldc", "hippocampus", "thalamus", "cerebellum", "brain-stem", ...
    "csf", "choroid"];

if startsWith(roiBase, subcorticalPrefixes)
    groupName = "subcortical";
else
    groupName = "cortical";
end

end
%% ========================================================================
function roiNames = normalize_same_roi_names(roiNames)

roiNames = string(roiNames);
roiNames = strtrim(roiNames);
roiNames = replace(roiNames, "ctx-lh-", "lh_");
roiNames = replace(roiNames, "ctx-rh-", "rh_");
roiNames = replace(roiNames, "Left-", "lh_");
roiNames = replace(roiNames, "Right-", "rh_");
roiNames = lower(roiNames);

end


%% ========================================================================
function save_group_legend(outFile)

fig = figure('Color', 'w', 'Position', [200 200 420 120]);
ax = axes(fig, 'Visible', 'off'); %#ok<LAXES>
hold(ax, 'on');

handles(1) = scatter(ax, nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'cortical'); %#ok<AGROW>
handles(2) = scatter(ax, nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'subcortical'); %#ok<AGROW>

legend(ax, handles, {'cortical', 'subcortical'}, 'Location', 'southoutside', 'Interpreter', 'none');
exportgraphics(fig, outFile, 'Resolution', 220);
close(fig);

end

%% ========================================================================
function rgb = group_color(groupName)

switch lower(string(groupName))
    case "cortical"
        rgb = [0.10 0.35 0.90];
    case "subcortical"
        rgb = [0.10 0.65 0.20];
    otherwise
        rgb = [0.50 0.50 0.50];
end

end

%% ========================================================================
function roiSummaryTable = summarize_heterogeneity_by_roi(T)

if ~ismember('case_name', T.Properties.VariableNames)
    T.case_name = repmat("all_regions", height(T), 1);
end

roiSummaryTable = table();
caseNames = unique(string(T.case_name), 'stable');

for c = 1:numel(caseNames)
    caseMask = string(T.case_name) == caseNames(c);
    Tc = T(caseMask, :);
    if isempty(Tc)
        continue;
    end

    roiNames = unique(string(Tc.roi), 'stable');
    for r = 1:numel(roiNames)
        roiMask = string(Tc.roi) == roiNames(r);
        Tr = Tc(roiMask, :);
        if isempty(Tr)
            continue;
        end

        row = table();
        row.case_name = caseNames(c);
        row.roi = roiNames(r);
        row.segid = Tr.segid(find(isfinite(Tr.segid), 1, 'first'));
        row.roi_class = string(Tr.roi_class(find(strlength(string(Tr.roi_class)) > 0, 1, 'first')));
        row.n_subjects = height(Tr);
        row.roi_vol_mm3_mean = mean(Tr.roi_vol_mm3, 'omitnan');
        row.roi_vol_mm3_std = std(Tr.roi_vol_mm3, 0, 'omitnan');
        row.r_r1_ratio_delta = mean(Tr.r_r1_ratio_delta, 'omitnan');
        row.r_r1_icvf_delta = mean(Tr.r_r1_icvf_delta, 'omitnan');
        row.r_ratio_icvf_delta = mean(Tr.r_ratio_icvf_delta, 'omitnan');
        row.r_r1_ratio_voxelwise = mean(Tr.r_r1_ratio_voxelwise, 'omitnan');
        row.r_r1_icvf_voxelwise = mean(Tr.r_r1_icvf_voxelwise, 'omitnan');
        row.r_ratio_icvf_voxelwise = mean(Tr.r_ratio_icvf_voxelwise, 'omitnan');
        row.r_r1_ratio_same_roi = mean(Tr.r_r1_ratio_same_roi, 'omitnan');
        row.r_r1_icvf_same_roi = mean(Tr.r_r1_icvf_same_roi, 'omitnan');
        row.r_ratio_icvf_same_roi = mean(Tr.r_ratio_icvf_same_roi, 'omitnan');
        row.r1_skewness_mean = mean(Tr.r1_skewness, 'omitnan');
        row.r1_skewness_std = std(Tr.r1_skewness, 0, 'omitnan');
        row.r1_entropy_mean = mean(Tr.r1_entropy, 'omitnan');
        row.r1_entropy_std = std(Tr.r1_entropy, 0, 'omitnan');
        row.ratio_skewness_mean = mean(Tr.ratio_skewness, 'omitnan');
        row.ratio_skewness_std = std(Tr.ratio_skewness, 0, 'omitnan');
        row.ratio_entropy_mean = mean(Tr.ratio_entropy, 'omitnan');
        row.ratio_entropy_std = std(Tr.ratio_entropy, 0, 'omitnan');
        row.icvf_skewness_mean = mean(Tr.icvf_skewness, 'omitnan');
        row.icvf_skewness_std = std(Tr.icvf_skewness, 0, 'omitnan');
        row.icvf_entropy_mean = mean(Tr.icvf_entropy, 'omitnan');
        row.icvf_entropy_std = std(Tr.icvf_entropy, 0, 'omitnan');
        row.abs_r1_skewness_mean    = mean(abs(Tr.r1_skewness),    'omitnan');
        row.abs_r1_skewness_std     = std(abs(Tr.r1_skewness),    0, 'omitnan');
        row.abs_ratio_skewness_mean = mean(abs(Tr.ratio_skewness), 'omitnan');
        row.abs_ratio_skewness_std  = std(abs(Tr.ratio_skewness),  0, 'omitnan');
        row.abs_icvf_skewness_mean  = mean(abs(Tr.icvf_skewness),  'omitnan');
        row.abs_icvf_skewness_std   = std(abs(Tr.icvf_skewness),   0, 'omitnan');

        roiSummaryTable = [roiSummaryTable; row]; %#ok<AGROW>
    end
end

roiSummaryTable = sortrows(roiSummaryTable, {'case_name', 'roi'});

end

%% ========================================================================
function plot_heterogeneity_roi_summary(T, outFile, useErrorBars, xFields, xLabels, xBaseLabel, symmetricX, rowFields, rowErrorFields, rowLabels)

figure('Color', 'w', 'Position', [120 120 1600 1300]);
tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
firstAx = [];
axesGrid = gobjects(3, 3);
rowYValues = cell(3, 1);
rowYErrorValues = cell(3, 1);

for r = 1:3
    yField = rowFields{r};
    for c = 1:3
        xField = xFields{c};
        ax = nexttile;
        axesGrid(r, c) = ax;
        if isempty(firstAx)
            firstAx = ax;
        end
        hold(ax, 'on');

        good = isfinite(T.(xField)) & isfinite(T.(yField));
        roiClasses = lower(string(T.roi_class));
        corticalMask = good & roiClasses == "cortical";
        subcorticalMask = good & roiClasses == "subcortical";

        rowYValues{r} = [rowYValues{r}; T.(yField)(good)]; %#ok<AGROW>
        if useErrorBars
            yErrField = rowErrorFields{r};
            rowYErrorValues{r} = [rowYErrorValues{r}; T.(yField)(good) + T.(yErrField)(good); T.(yField)(good) - T.(yErrField)(good)]; %#ok<AGROW>
        end

        if useErrorBars
            if any(corticalMask)
                errorbar(ax, T.(xField)(corticalMask), T.(yField)(corticalMask), T.(yErrField)(corticalMask), 'o', ...
                    'Color', group_color("cortical"), 'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', ...
                    'LineStyle', 'none', 'LineWidth', 0.9, 'MarkerSize', 4, 'DisplayName', 'cortical');
            end
            if any(subcorticalMask)
                errorbar(ax, T.(xField)(subcorticalMask), T.(yField)(subcorticalMask), T.(yErrField)(subcorticalMask), 'o', ...
                    'Color', group_color("subcortical"), 'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', ...
                    'LineStyle', 'none', 'LineWidth', 0.9, 'MarkerSize', 4, 'DisplayName', 'subcortical');
            end
        else
            if any(corticalMask)
                scatter(ax, T.(xField)(corticalMask), T.(yField)(corticalMask), 42, 'filled', ...
                    'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', 'LineWidth', 0.35, 'MarkerFaceAlpha', 0.85, ...
                    'DisplayName', 'cortical');
            end
            if any(subcorticalMask)
                scatter(ax, T.(xField)(subcorticalMask), T.(yField)(subcorticalMask), 42, 'filled', ...
                    'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', 'LineWidth', 0.35, 'MarkerFaceAlpha', 0.85, ...
                    'DisplayName', 'subcortical');
            end
        end

        x = T.(xField)(good);
        y = T.(yField)(good);
        if numel(x) >= 3 && numel(unique(x)) > 1
            p = polyfit(x, y, 1);
            xx = linspace(min(x), max(x), 100);
            yy = polyval(p, xx);
            plot(ax, xx, yy, 'k-', 'LineWidth', 1.2);
        end

        grid(ax, 'on');
        box(ax, 'on');
        ax.LineWidth = 1;
        ax.XColor = 'k';
        ax.YColor = 'k';

        xlabel(ax, sprintf('%s\n%s', xBaseLabel, xLabels{c}), 'Interpreter', 'none');
        ylabel(ax, rowLabels{r}, 'Interpreter', 'none');

        if symmetricX
            xAbsMax = max(abs([T.(xField)(good); 0]));
            xAbsMax = ceil(xAbsMax * 10) / 10;
            if xAbsMax > 0
                xlim(ax, [-xAbsMax xAbsMax]);
                xticks(ax, -xAbsMax:0.1:xAbsMax);
            end
        end
    end
end

for r = 1:3
    rowVals = rowYValues{r};
    if useErrorBars && ~isempty(rowYErrorValues{r})
        rowVals = [rowVals; rowYErrorValues{r}]; %#ok<AGROW>
    end
    rowVals = rowVals(isfinite(rowVals));
    if isempty(rowVals)
        continue;
    end
    yMin = min(rowVals);
    yMax = max(rowVals);
    pad = 0.05 * max(eps, yMax - yMin);
    yLimits = [yMin - pad, yMax + pad];
    for c = 1:3
        ylim(axesGrid(r, c), yLimits);
    end
end

for c = 1:3
    linkaxes(axesGrid(:, c), 'x');
end

legendHandles(1) = scatter(nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'cortical'); %#ok<AGROW>
legendHandles(2) = scatter(nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'subcortical'); %#ok<AGROW>

exportgraphics(gcf, outFile, 'Resolution', 220);
close(gcf);

end


%% ========================================================================
function filePath = find_subject_file(rootDir, subjectID, pattern)

filePath = '';

if iscell(pattern)
    patterns = pattern;
elseif isstring(pattern)
    patterns = cellstr(pattern(:));
else
    patterns = {pattern};
end

for p = 1:numel(patterns)
    thisPattern = patterns{p};
    if isempty(thisPattern)
        continue
    end

    cand = dir(fullfile(rootDir, subjectID, '**', ['*' thisPattern]));
    if ~isempty(cand)
        filePath = fullfile(cand(1).folder, cand(1).name);
        return
    end

    cand = dir(fullfile(rootDir, '**', ['*' thisPattern]));
    for i = 1:numel(cand)
        fullPath = fullfile(cand(i).folder, cand(i).name);
        if contains(fullPath, subjectID)
            filePath = fullPath;
            return
        end
    end
end

end

%% ========================================================================
function [data, hdr] = read_nifti_with_spm(filePath)

if endsWith(filePath, '.gz')
    tmp = gunzip(filePath);
    unzipped = tmp{1};
    c = onCleanup(@() delete_if_exists(unzipped));
    V = spm_vol(unzipped);
    data = spm_read_vols(V);
    hdr = V;
    clear c
else
    V = spm_vol(filePath);
    data = spm_read_vols(V);
    hdr = V;
end

end

%% ========================================================================
function delete_if_exists(filePath)
if exist(filePath, 'file')
    delete(filePath);
end
end