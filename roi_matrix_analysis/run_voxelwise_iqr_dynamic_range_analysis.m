function out = run_voxelwise_iqr_dynamic_range_analysis(cfg)
%RUN_VOXELWISE_IQR_DYNAMIC_RANGE_ANALYSIS
% Tests whether dynamic range (voxel-level IQR across subjects) explains
% the gap between voxelwise and ROI-wise correlations.
%
% Steps:
%  1. Stack per-subject MNI maps → compute per-voxel IQR across subjects
%     → save 3D IQR NIfTIs (one per metric).
%  2. Extract ROI-average IQR using parcellation label map (maxlabel).
%  3. Load existing same-ROI comparison table (has all correlation values).
%  4. Compute ROI-level between-subject CV from the ROI extraction table
%     (using median or mean ROI values already there).
%  5. Join everything and produce scatter/comparison figures.

requiredFields = {'outputRoot','mniMapRoot','mniLabelMap', ...
    'sameRoiComparisonCsv','roiTableCsv','metricPatterns','metricNames'};
for i = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{i})
        error('Missing cfg field: %s', requiredFields{i});
    end
end
mkdir(cfg.outputRoot);

iqrCsv    = fullfile(cfg.outputRoot, 'roi_iqr_dynamic_range.csv');
figDir    = fullfile(cfg.outputRoot, 'figures');
mkdir(figDir);

%% ── 1. Compute per-voxel IQR maps ────────────────────────────────────────
nMetrics = numel(cfg.metricNames);
iqrVols  = cell(nMetrics, 1);
refHdr   = [];

for mi = 1:nMetrics
    pattern  = cfg.metricPatterns{mi};
    allFiles = dir(fullfile(cfg.mniMapRoot, '**', ['*' pattern]));
    if isempty(allFiles)
        warning('[IQR] No files found for metric %s (pattern=%s)', cfg.metricNames{mi}, pattern);
        continue;
    end

    fprintf('[IQR] Loading %d files for %s ...\n', numel(allFiles), cfg.metricNames{mi});
    stack = [];
    for fi = 1:numel(allFiles)
        fpath = fullfile(allFiles(fi).folder, allFiles(fi).name);
        [vol, hdr] = read_nifti_with_spm(fpath);
        if isempty(refHdr); refHdr = hdr; end
        if isempty(stack)
            stack = zeros([size(vol), numel(allFiles)], 'single');
        end
        stack(:,:,:,fi) = single(vol);
    end

    % per-voxel IQR across subjects (25th–75th percentile)
    stack(stack == 0) = NaN;
    iqrVol = quantile(stack, 0.75, 4) - quantile(stack, 0.25, 4);
    iqrVols{mi} = iqrVol;

    % save NIfTI
    outNii = fullfile(cfg.outputRoot, sprintf('iqr_mni_%s.nii', cfg.metricNames{mi}));
    save_nifti_like(iqrVol, refHdr, outNii);
    fprintf('[IQR] Saved %s\n', outNii);
end

%% ── 2. Load parcellation label map & extract ROI-average IQR ─────────────
[labelVol, ~] = read_nifti_with_spm(cfg.mniLabelMap);
labelVol = round(double(labelVol));

% Build segid list from the comparison table
compTable = readtable(cfg.sameRoiComparisonCsv, 'TextType', 'string');
compTable.roi = normalize_roi_names(compTable.roi);

roiTable  = readtable(cfg.roiTableCsv, 'TextType', 'string');
roiTable.roi     = normalize_roi_names(roiTable.roi);
roiTable.subject = string(roiTable.subject);
if ismember('roi_class', roiTable.Properties.VariableNames)
    roiTable.roi_class = lower(string(roiTable.roi_class));
end

segids   = unique(roiTable.segid(isfinite(roiTable.segid)));
roiNames = arrayfun(@(s) get_roi_name(roiTable, s), segids, 'UniformOutput', false);
roiClass = arrayfun(@(s) get_roi_class(roiTable, s), segids, 'UniformOutput', false);

nRois = numel(segids);
iqrTable = table();
iqrTable.roi      = string(roiNames)';
iqrTable.segid    = double(segids);
iqrTable.roi_class= string(roiClass)';

for mi = 1:nMetrics
    if isempty(iqrVols{mi}); continue; end
    iqrVol = iqrVols{mi};
    colName = sprintf('%s_iqr_voxelwise_mean', cfg.metricNames{mi});
    vals = nan(nRois, 1);
    for ri = 1:nRois
        mask = labelVol == segids(ri);
        v = iqrVol(mask);
        v = v(isfinite(v));
        if ~isempty(v); vals(ri) = mean(v, 'omitnan'); end
    end
    iqrTable.(colName) = vals;
end

%% ── 3. Compute between-subject CV of ROI means from roiTable ─────────────
% Use mean_r1 / mean_ratio / mean_icvf columns if present, else skip
roiMetricCols = {};
for mi = 1:nMetrics
    cands = {sprintf('mean_%s', cfg.metricNames{mi}), ...
             sprintf('%s_mean', cfg.metricNames{mi}), ...
             sprintf('roi_mean_%s', cfg.metricNames{mi})};
    for ci = 1:numel(cands)
        if ismember(cands{ci}, roiTable.Properties.VariableNames)
            roiMetricCols{mi} = cands{ci}; %#ok<AGROW>
            break;
        end
    end
    if numel(roiMetricCols) < mi || isempty(roiMetricCols{mi})
        roiMetricCols{mi} = '';
    end
end

for mi = 1:nMetrics
    col = roiMetricCols{mi};
    cvCol  = sprintf('%s_roi_cv',  cfg.metricNames{mi});
    iqrRoiCol = sprintf('%s_iqr_roi', cfg.metricNames{mi});
    cvVals  = nan(nRois, 1);
    iqrVals = nan(nRois, 1);

    if ~isempty(col) && ismember(col, roiTable.Properties.VariableNames)
        for ri = 1:nRois
            mask = roiTable.segid == segids(ri);
            v = double(roiTable.(col)(mask));
            v = v(isfinite(v));
            if numel(v) >= 2
                cvVals(ri)  = std(v, 0) / abs(mean(v) + eps);
                iqrVals(ri) = quantile(v, 0.75) - quantile(v, 0.25);
            end
        end
    end
    iqrTable.(cvCol)     = cvVals;
    iqrTable.(iqrRoiCol) = iqrVals;
end

%% ── 4. Join with same-ROI comparison table ────────────────────────────────
joinedTable = outerjoin(iqrTable, compTable, 'Keys', 'roi', 'MergeKeys', true, 'Type', 'left');
joinedTable = sortrows(joinedTable, 'roi');

writetable(joinedTable, iqrCsv);
fprintf('[IQR] Saved joined table: %s\n', iqrCsv);

%% ── 5. Figures ────────────────────────────────────────────────────────────
corrPairs = { ...
    'r_r1_ratio',  'R1-Ratio'; ...
    'r_r1_icvf',   'R1-ICVF'; ...
    'r_ratio_icvf','Ratio-ICVF' };

for mi = 1:nMetrics
    voxIqrCol = sprintf('%s_iqr_voxelwise_mean', cfg.metricNames{mi});
    roiIqrCol = sprintf('%s_iqr_roi',            cfg.metricNames{mi});
    cvCol      = sprintf('%s_roi_cv',             cfg.metricNames{mi});

    if ~ismember(voxIqrCol, joinedTable.Properties.VariableNames); continue; end

    %--- A. Voxelwise IQR vs delta/voxelwise/roiwise correlation -----------
    plot_iqr_vs_corr(joinedTable, voxIqrCol, corrPairs, ...
        sprintf('Voxelwise IQR (%s)', cfg.metricNames{mi}), ...
        fullfile(figDir, sprintf('iqr_voxelwise_%s_vs_corr.png', cfg.metricNames{mi})));

    %--- B. ROI IQR vs correlation -----------------------------------------
    if ismember(roiIqrCol, joinedTable.Properties.VariableNames) && ...
            any(isfinite(joinedTable.(roiIqrCol)))
        plot_iqr_vs_corr(joinedTable, roiIqrCol, corrPairs, ...
            sprintf('ROI IQR (%s)', cfg.metricNames{mi}), ...
            fullfile(figDir, sprintf('iqr_roi_%s_vs_corr.png', cfg.metricNames{mi})));
    end

    %--- C. IQR difference (voxelwise − ROI) vs delta correlation ----------
    if ismember(roiIqrCol, joinedTable.Properties.VariableNames)
        iqrDiffCol = sprintf('%s_iqr_diff', cfg.metricNames{mi});
        joinedTable.(iqrDiffCol) = joinedTable.(voxIqrCol) - joinedTable.(roiIqrCol);
        plot_iqr_vs_corr(joinedTable, iqrDiffCol, corrPairs, ...
            sprintf('IQR diff voxelwise-ROI (%s)', cfg.metricNames{mi}), ...
            fullfile(figDir, sprintf('iqr_diff_%s_vs_corr.png', cfg.metricNames{mi})));
    end

    %--- D. Between-subject CV of ROI means vs delta -----------------------
    if ismember(cvCol, joinedTable.Properties.VariableNames) && ...
            any(isfinite(joinedTable.(cvCol)))
        plot_iqr_vs_corr(joinedTable, cvCol, corrPairs, ...
            sprintf('Between-subject CV of ROI mean (%s)', cfg.metricNames{mi}), ...
            fullfile(figDir, sprintf('roi_cv_%s_vs_corr.png', cfg.metricNames{mi})));
    end
end

out.outputRoot  = cfg.outputRoot;
out.iqrCsv      = iqrCsv;
out.joinedTable = joinedTable;
end

%% =========================================================================
function plot_iqr_vs_corr(T, xCol, corrPairs, xLabel, outFile)

nPairs = size(corrPairs, 1);
suffixes = {'_delta', '_voxelwise', '_same_roi'};
suffixLabels = {'Delta corr', 'Voxelwise corr', 'ROI-wise corr'};
nSuffix = numel(suffixes);

figure('Color','w','Position',[100 100 1600 900]);
tiledlayout(nSuffix, nPairs, 'TileSpacing','compact','Padding','compact');

axGrid = gobjects(nSuffix, nPairs);

for sr = 1:nSuffix
    for cp = 1:nPairs
        yCol = [corrPairs{cp,1} suffixes{sr}];
        ax = nexttile;
        axGrid(sr,cp) = ax;
        hold(ax,'on');

        if ~ismember(xCol, T.Properties.VariableNames) || ...
           ~ismember(yCol, T.Properties.VariableNames)
            axis(ax,'off');
            continue;
        end

        good = isfinite(T.(xCol)) & isfinite(T.(yCol));
        roiClasses = lower(string(T.roi_class));
        cortMask = good & roiClasses == "cortical";
        subcMask = good & roiClasses == "subcortical";

        cort_c = [0.10 0.35 0.90];
        subc_c = [0.10 0.65 0.20];

        if any(cortMask)
            scatter(ax, T.(xCol)(cortMask), T.(yCol)(cortMask), 38, 'filled', ...
                'MarkerFaceColor', cort_c, 'MarkerEdgeColor','k', ...
                'LineWidth',0.35,'MarkerFaceAlpha',0.85,'DisplayName','cortical');
        end
        if any(subcMask)
            scatter(ax, T.(xCol)(subcMask), T.(yCol)(subcMask), 38, 'filled', ...
                'MarkerFaceColor', subc_c, 'MarkerEdgeColor','k', ...
                'LineWidth',0.35,'MarkerFaceAlpha',0.85,'DisplayName','subcortical');
        end

        x = T.(xCol)(good);
        y = T.(yCol)(good);
        if numel(x) >= 3 && numel(unique(x)) > 1
            pf = polyfit(x, y, 1);
            xx = linspace(min(x), max(x), 100);
            plot(ax, xx, polyval(pf,xx), 'k-', 'LineWidth',1.2);
            % annotate r
            [rv,pv] = corr(x, y, 'Type','Pearson','rows','complete');
            text(ax, 0.05, 0.93, sprintf('r=%.2f  p=%.3f', rv, pv), ...
                'Units','normalized','FontSize',7,'Interpreter','none');
        end

        grid(ax,'on'); box(ax,'on');
        ax.LineWidth = 1;
        xlabel(ax, xLabel, 'Interpreter','none');
        if cp == 1
            ylabel(ax, [suffixLabels{sr} newline corrPairs{cp,2}], 'Interpreter','none');
        else
            ylabel(ax, corrPairs{cp,2}, 'Interpreter','none');
        end
        if sr == 1; title(ax, corrPairs{cp,2}, 'Interpreter','none','FontWeight','normal'); end
    end
end

exportgraphics(gcf, outFile, 'Resolution', 220);
close(gcf);
end

%% =========================================================================
function save_nifti_like(vol, refHdr, outPath)
Vout        = refHdr;
Vout.fname  = outPath;
Vout.dt     = [spm_type('float32') 0];
Vout.pinfo  = [1; 0; 0];
Vout        = spm_create_vol(Vout);
spm_write_vol(Vout, double(vol));
end

%% =========================================================================
function [data, hdr] = read_nifti_with_spm(filePath)
if endsWith(filePath, '.gz')
    tmp = gunzip(filePath); unzipped = tmp{1};
    c = onCleanup(@() delete_if_exists(unzipped));
    V = spm_vol(unzipped); data = spm_read_vols(V); hdr = V; clear c
else
    V = spm_vol(filePath); data = spm_read_vols(V); hdr = V;
end
end

function delete_if_exists(f); if exist(f,'file'); delete(f); end; end

%% =========================================================================
function roiNames = normalize_roi_names(roiNames)
roiNames = string(roiNames);
roiNames = strtrim(roiNames);
roiNames = replace(roiNames, 'ctx-lh-', 'lh_');
roiNames = replace(roiNames, 'ctx-rh-', 'rh_');
roiNames = replace(roiNames, 'Left-',   'lh_');
roiNames = replace(roiNames, 'Right-',  'rh_');
roiNames = lower(roiNames);
end

function name = get_roi_name(roiTable, segid)
idx = find(roiTable.segid == segid, 1);
if isempty(idx); name = sprintf('segid_%d', segid); else; name = char(roiTable.roi(idx)); end
end

function cls = get_roi_class(roiTable, segid)
idx = find(roiTable.segid == segid, 1);
if isempty(idx) || ~ismember('roi_class', roiTable.Properties.VariableNames)
    cls = 'unknown';
else
    cls = char(roiTable.roi_class(idx));
end
end