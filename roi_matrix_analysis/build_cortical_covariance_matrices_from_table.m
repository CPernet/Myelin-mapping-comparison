function outStruct = build_cortical_covariance_matrices_from_table(cfg)
%BUILD_CORTICAL_COVARIANCE_MATRICES_FROM_TABLE
% Generic covariance/correlation matrix builder for cortical ROI tables.
%
% Supports both raw and cleaned/residual metric columns by configuring:
%   cfg.metricVars
%   cfg.metricDisplayLabels (optional)
%
% Supports either a CSV file or a preloaded table:
%   cfg.inFile   - CSV/TSV file path
%   cfg.inTable  - MATLAB table
%
% Output is organized into subfolders under:
%   fullfile(cfg.outDir, cfg.analysisTag)
%
% Author: Kalle Falk NRU 2026.

cfg = apply_defaults(cfg);
validate_cfg(cfg);

origDefaultFigureVisible = get(0, 'DefaultFigureVisible');
figureVisCleanup = onCleanup(@() set(0, 'DefaultFigureVisible', origDefaultFigureVisible)); %#ok<NASGU>
if cfg.showFigures
    set(0, 'DefaultFigureVisible', 'on');
else
    set(0, 'DefaultFigureVisible', 'off');
end

if istable(cfg.inTable)
    T = cfg.inTable;
else
    T = readtable(cfg.inFile);
end

    mkdir(cfg.outDir);

analysisRoot = fullfile(cfg.outDir, cfg.analysisTag);
subDirTables31 = fullfile(analysisRoot, 'tables', '31x31');
subDirFigs31   = fullfile(analysisRoot, 'figures', '31x31');
subDirMat      = fullfile(analysisRoot, 'mat');

ensure_dirs({analysisRoot, subDirTables31, subDirFigs31, subDirMat});

requiredVars = [{cfg.subjectVar, cfg.roiVar, cfg.hemiVar, cfg.roiClassVar}, cfg.metricVars(:)'];
for i = 1:numel(requiredVars)
    if ~ismember(requiredVars{i}, T.Properties.VariableNames)
        error('Missing required column: %s', requiredVars{i});
    end
end

% -------------------------------------------------------------------------
% Filter ROI class if requested
% -------------------------------------------------------------------------
if ~isempty(cfg.roiClassFilter)
    if iscellstr(cfg.roiClassFilter) || isstring(cfg.roiClassFilter)
        if numel(cfg.roiClassFilter) == 1
            T = T(strcmpi(string(T.(cfg.roiClassVar)), string(cfg.roiClassFilter)), :);
        else
            T = T(ismember(string(T.(cfg.roiClassVar)), string(cfg.roiClassFilter)), :);
        end
    else
        error('cfg.roiClassFilter must be a string/cellstr or empty.');
    end
end

if isempty(T)
    error('No rows left after filtering.');
end

% -------------------------------------------------------------------------
% Make bilateral ROI names
% -------------------------------------------------------------------------
if cfg.collapseHemispheres
    T.base_roi = strip_hemi_from_roi_names(T.(cfg.roiVar));
    groupVarName = 'base_roi';
else
    baseNames = string(strip_hemi_from_roi_names(T.(cfg.roiVar)));
    hemiNames = normalize_hemi_labels(T.(cfg.hemiVar), T.(cfg.roiVar));
    T.base_roi = strcat(hemiNames, "_", baseNames);
    groupVarName = 'base_roi';
end

% -------------------------------------------------------------------------
% Collapse left/right into bilateral means within each subject and ROI
% -------------------------------------------------------------------------
Tb = groupsummary(T, {cfg.subjectVar, groupVarName}, 'mean', cfg.metricVars);

for i = 1:numel(cfg.metricVars)
    oldName = ['mean_' cfg.metricVars{i}];
    if ismember(oldName, Tb.Properties.VariableNames)
        Tb.Properties.VariableNames{oldName} = cfg.metricVars{i};
    end
end

subjects = unique(string(Tb.(cfg.subjectVar)), 'stable');
rois31   = unique(string(Tb.(groupVarName)), 'stable');
rois31   = reorder_roi_labels(rois31, cfg);

nSub = numel(subjects);
nROI = numel(rois31);
nMet = numel(cfg.metricVars);

roiMatrixTag = sprintf('%dx%d', nROI, nROI);
crossMatrixSize = nROI * nMet;
crossMatrixTag = sprintf('%dx%d', crossMatrixSize, crossMatrixSize);

subDirTablesRoi = fullfile(analysisRoot, 'tables', roiMatrixTag);
subDirFigsRoi   = fullfile(analysisRoot, 'figures', roiMatrixTag);
subDirTablesCross = fullfile(analysisRoot, 'tables', crossMatrixTag);
subDirFigsCross   = fullfile(analysisRoot, 'figures', crossMatrixTag);
ensure_dirs({subDirTablesRoi, subDirFigsRoi, subDirTablesCross, subDirFigsCross});

metricData = struct();
metricCorrMatrices = cell(nMet, 1);
for m = 1:nMet
    thisMetric = cfg.metricVars{m};
    M = nan(nSub, nROI);

    for s = 1:nSub
        subjMask = string(Tb.(cfg.subjectVar)) == subjects(s);
        for r = 1:nROI
            roiMask = string(Tb.(groupVarName)) == rois31(r);
            idx = subjMask & roiMask;
            if any(idx)
                vals = Tb.(thisMetric)(idx);
                vals = vals(isfinite(vals));
                if ~isempty(vals)
                    M(s,r) = vals(1);
                end
            end
        end
    end

    metricData.(thisMetric) = M;

    [Rtmp, ~, ~, ~] = corr_pairwise_complete(M, cfg.minSubjectsPerCell);
    metricCorrMatrices{m} = Rtmp;
end

outStruct = struct();
outStruct.config = cfg;
outStruct.subjects = cellstr(subjects);
outStruct.rois31 = cellstr(rois31);
outStruct.analysisRoot = analysisRoot;
outStruct.outputDirs = struct('tables31', subDirTablesRoi, 'tables93', subDirTablesCross, ...
                              'figures31', subDirFigsRoi, 'figures93', subDirFigsCross, ...
                              'mat', subDirMat);

% -------------------------------------------------------------------------
% 31 x 31 matrices, one per metric
% -------------------------------------------------------------------------
for m = 1:nMet
    thisMetric = cfg.metricVars{m};
    thisLabel  = cfg.metricDisplayLabels{m};
    X = metricData.(thisMetric);

    [R, Praw, Pfdr, N] = corr_pairwise_complete(X, cfg.minSubjectsPerCell);
    [Rs, PsRaw, PsFdr, Ns] = corr_pairwise_complete_type(X, cfg.minSubjectsPerCell, 'Spearman');

    outStruct.(['R_' thisMetric]) = R;
    outStruct.(['P_' thisMetric]) = Pfdr;
    outStruct.(['P_' thisMetric '_raw']) = Praw;
    outStruct.(['N_' thisMetric]) = N;
    outStruct.(['R_' thisMetric '_spearman']) = Rs;
    outStruct.(['P_' thisMetric '_spearman']) = PsFdr;
    outStruct.(['P_' thisMetric '_spearman_raw']) = PsRaw;
    outStruct.(['N_' thisMetric '_spearman']) = Ns;

    if cfg.saveTables
        save_matrix_with_labels(R, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_r.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(Praw, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_p_raw.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(Pfdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_p_fdr.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(Pfdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_p.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(N, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_n.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(Rs, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_spearman_r.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(PsRaw, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_spearman_p_raw.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(PsFdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_spearman_p_fdr.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(PsFdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_spearman_p.csv', roiMatrixTag, thisMetric)));
        save_matrix_with_labels(Ns, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_%s_%s_spearman_n.csv', roiMatrixTag, thisMetric)));

        if strcmp(roiMatrixTag, '31x31')
            save_matrix_with_labels(R, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_r.csv', thisMetric)));
            save_matrix_with_labels(Praw, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_p_raw.csv', thisMetric)));
            save_matrix_with_labels(Pfdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_p_fdr.csv', thisMetric)));
            save_matrix_with_labels(Pfdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_p.csv', thisMetric)));
            save_matrix_with_labels(N, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_n.csv', thisMetric)));
            save_matrix_with_labels(Rs, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_spearman_r.csv', thisMetric)));
            save_matrix_with_labels(PsRaw, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_spearman_p_raw.csv', thisMetric)));
            save_matrix_with_labels(PsFdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_spearman_p_fdr.csv', thisMetric)));
            save_matrix_with_labels(PsFdr, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_spearman_p.csv', thisMetric)));
            save_matrix_with_labels(Ns, rois31, rois31, fullfile(subDirTablesRoi, sprintf('covariance_31x31_%s_spearman_n.csv', thisMetric)));
        end
    end

    if cfg.savePlots
        plot_31x31_matrix(R, rois31, thisLabel, fullfile(subDirFigsRoi, sprintf('covariance_%s_%s.png', roiMatrixTag, thisMetric)), cfg, roiMatrixTag, 'Pearson r');
        plot_31x31_matrix(Rs, rois31, thisLabel, fullfile(subDirFigsRoi, sprintf('covariance_%s_%s_spearman.png', roiMatrixTag, thisMetric)), cfg, roiMatrixTag, 'Spearman \rho');

        if strcmp(roiMatrixTag, '31x31')
            plot_31x31_matrix(R, rois31, thisLabel, fullfile(subDirFigsRoi, sprintf('covariance_31x31_%s.png', thisMetric)), cfg, roiMatrixTag, 'Pearson r');
            plot_31x31_matrix(Rs, rois31, thisLabel, fullfile(subDirFigsRoi, sprintf('covariance_31x31_%s_spearman.png', thisMetric)), cfg, roiMatrixTag, 'Spearman \rho');
        end
    end
end

% -------------------------------------------------------------------------
% 93 x 93 matrix - ordered by metric
% -------------------------------------------------------------------------
metricOrderIdx = (1:nROI)';
if strcmpi(cfg.metricOrderRoiOrdering, 'lowcorrfirst')
    roiScores = nan(nROI, 1);
    for r = 1:nROI
        vals = [];
        for m = 1:nMet
            Rm = metricCorrMatrices{m};
            rowVals = Rm(r, :);
            rowVals(r) = NaN;
            vals = [vals, rowVals(isfinite(rowVals))]; %#ok<AGROW>
        end
        if ~isempty(vals)
            roiScores(r) = mean(vals, 'omitnan');
        end
    end
    [~, metricOrderIdx] = sort(roiScores, 'ascend', 'MissingPlacement', 'last');
end

roisMetricOrder = rois31(metricOrderIdx);

X_metricOrder = [];
metricTickLabels = {};
metricTableLabels = {};
for m = 1:nMet
    thisMetric = cfg.metricVars{m};
    X_metricOrder = [X_metricOrder, metricData.(thisMetric)(:, metricOrderIdx)]; %#ok<AGROW>

    if strcmpi(cfg.metricOrderTickLabelMode, 'roiIndex')
        oneBlock = arrayfun(@(k) sprintf('roi%d', k), 1:nROI, 'UniformOutput', false)';
    else
        oneBlock = cellstr(roisMetricOrder);
    end
    metricTickLabels = [metricTickLabels; oneBlock]; %#ok<AGROW>

    prefix = metric_prefix(cfg.metricDisplayLabels{m}, thisMetric);
    oneBlockTable = strcat(prefix, '_', cellstr(roisMetricOrder));
    metricTableLabels = [metricTableLabels; oneBlockTable(:)]; %#ok<AGROW>
end

[R93m, P93mRaw, P93mFdr, N93m] = corr_pairwise_complete(X_metricOrder, cfg.minSubjectsPerCell);
[R93mSpearman, P93mSpearmanRaw, P93mSpearmanFdr, N93mSpearman] = corr_pairwise_complete_type(X_metricOrder, cfg.minSubjectsPerCell, 'Spearman');
R93mZeroDiag = build_metric_order_zerodiagonal_matrix(R93m, P93mFdr);
R93mSpearmanZeroDiag = build_metric_order_zerodiagonal_matrix(R93mSpearman, P93mSpearmanFdr);

outStruct.R_93_metricOrder = R93m;
outStruct.P_93_metricOrder = P93mFdr;
outStruct.P_93_metricOrder_raw = P93mRaw;
outStruct.N_93_metricOrder = N93m;
outStruct.R_93_metricOrder_zerodiagonal = R93mZeroDiag;
outStruct.R_93_metricOrder_spearman = R93mSpearman;
outStruct.P_93_metricOrder_spearman = P93mSpearmanFdr;
outStruct.P_93_metricOrder_spearman_raw = P93mSpearmanRaw;
outStruct.N_93_metricOrder_spearman = N93mSpearman;
outStruct.R_93_metricOrder_spearman_zerodiagonal = R93mSpearmanZeroDiag;
outStruct.labels_93_metricOrder = metricTickLabels;
outStruct.labels_93_metricOrder_plot = metricTickLabels;
outStruct.labels_93_metricOrder_table = metricTableLabels;
outStruct.metricLabels_93_metricOrder = cfg.metricDisplayLabels;
outStruct.roiOrder_metricOrder = cellstr(roisMetricOrder);
outStruct.metricOrderRoiOrdering = cfg.metricOrderRoiOrdering;

if cfg.saveTables
    save_matrix_with_labels(R93m, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_r.csv', crossMatrixTag)));
    save_matrix_with_labels(R93mZeroDiag, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_r_zerodiagonal.csv', crossMatrixTag)));
    save_matrix_with_labels(R93mSpearman, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_spearman_r.csv', crossMatrixTag)));
    save_matrix_with_labels(R93mSpearmanZeroDiag, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_spearman_r_zerodiagonal.csv', crossMatrixTag)));
    save_matrix_with_labels(P93mRaw, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_p_raw.csv', crossMatrixTag)));
    save_matrix_with_labels(P93mFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_p_fdr.csv', crossMatrixTag)));
    save_matrix_with_labels(P93mFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_p.csv', crossMatrixTag)));
    save_matrix_with_labels(N93m, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_n.csv', crossMatrixTag)));
    save_matrix_with_labels(P93mSpearmanRaw, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_spearman_p_raw.csv', crossMatrixTag)));
    save_matrix_with_labels(P93mSpearmanFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_spearman_p_fdr.csv', crossMatrixTag)));
    save_matrix_with_labels(P93mSpearmanFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_spearman_p.csv', crossMatrixTag)));
    save_matrix_with_labels(N93mSpearman, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, sprintf('covariance_%s_metricOrder_spearman_n.csv', crossMatrixTag)));

    if strcmp(crossMatrixTag, '93x93')
        save_matrix_with_labels(R93m, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_r.csv'));
        save_matrix_with_labels(R93mZeroDiag, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_r_zerodiagonal.csv'));
        save_matrix_with_labels(R93mSpearman, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_spearman_r.csv'));
        save_matrix_with_labels(R93mSpearmanZeroDiag, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_spearman_r_zerodiagonal.csv'));
        save_matrix_with_labels(P93mRaw, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_p_raw.csv'));
        save_matrix_with_labels(P93mFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_p_fdr.csv'));
        save_matrix_with_labels(P93mFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_p.csv'));
        save_matrix_with_labels(N93m, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_n.csv'));
        save_matrix_with_labels(P93mSpearmanRaw, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_spearman_p_raw.csv'));
        save_matrix_with_labels(P93mSpearmanFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_spearman_p_fdr.csv'));
        save_matrix_with_labels(P93mSpearmanFdr, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_spearman_p.csv'));
        save_matrix_with_labels(N93mSpearman, metricTableLabels, metricTableLabels, fullfile(subDirTablesCross, 'covariance_93x93_metricOrder_spearman_n.csv'));
    end

    save_label_order_csv(metricTableLabels, fullfile(subDirTablesCross, sprintf('label_order_%s_metricOrder.csv', crossMatrixTag)));
    if strcmp(crossMatrixTag, '93x93')
        save_label_order_csv(metricTableLabels, fullfile(subDirTablesCross, 'label_order_93x93_metricOrder.csv'));
    end
end

if cfg.savePlots
    plot_93_metric_order_matrix(R93m, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder.png', crossMatrixTag)), cfg, crossMatrixTag, 'Pearson r');
    plot_93_metric_order_matrix_zerodiagonal(R93mZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder_zerodiagonal.png', crossMatrixTag)), cfg, crossMatrixTag, 'Pearson r');
    plot_93_metric_order_matrix(R93mSpearman, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder_spearman.png', crossMatrixTag)), cfg, crossMatrixTag, 'Spearman \rho');
    plot_93_metric_order_matrix_zerodiagonal(R93mSpearmanZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder_spearman_zerodiagonal.png', crossMatrixTag)), cfg, crossMatrixTag, 'Spearman \rho');

    plot_93_metric_order_matrix(R93m, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder_nolabels.png', crossMatrixTag)), cfg, crossMatrixTag, 'Pearson r', false);
    plot_93_metric_order_matrix_zerodiagonal(R93mZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder_zerodiagonal_nolabels.png', crossMatrixTag)), cfg, crossMatrixTag, 'Pearson r', false);
    plot_93_metric_order_matrix(R93mSpearman, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder_spearman_nolabels.png', crossMatrixTag)), cfg, crossMatrixTag, 'Spearman \rho', false);
    plot_93_metric_order_matrix_zerodiagonal(R93mSpearmanZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, sprintf('covariance_%s_metricOrder_spearman_zerodiagonal_nolabels.png', crossMatrixTag)), cfg, crossMatrixTag, 'Spearman \rho', false);

    if strcmp(crossMatrixTag, '93x93')
        plot_93_metric_order_matrix(R93m, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder.png'), cfg, crossMatrixTag, 'Pearson r');
        plot_93_metric_order_matrix_zerodiagonal(R93mZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder_zerodiagonal.png'), cfg, crossMatrixTag, 'Pearson r');
        plot_93_metric_order_matrix(R93mSpearman, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder_spearman.png'), cfg, crossMatrixTag, 'Spearman \rho');
        plot_93_metric_order_matrix_zerodiagonal(R93mSpearmanZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder_spearman_zerodiagonal.png'), cfg, crossMatrixTag, 'Spearman \rho');

        plot_93_metric_order_matrix(R93m, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder_nolabels.png'), cfg, crossMatrixTag, 'Pearson r', false);
        plot_93_metric_order_matrix_zerodiagonal(R93mZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder_zerodiagonal_nolabels.png'), cfg, crossMatrixTag, 'Pearson r', false);
        plot_93_metric_order_matrix(R93mSpearman, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder_spearman_nolabels.png'), cfg, crossMatrixTag, 'Spearman \rho', false);
        plot_93_metric_order_matrix_zerodiagonal(R93mSpearmanZeroDiag, metricTickLabels, cfg.metricDisplayLabels, nROI, fullfile(subDirFigsCross, 'covariance_93x93_metricOrder_spearman_zerodiagonal_nolabels.png'), cfg, crossMatrixTag, 'Spearman \rho', false);
    end
end

% -------------------------------------------------------------------------
% 93 x 93 matrix - ordered by ROI
% -------------------------------------------------------------------------
roiOrderIdx = (1:nROI)';
if strcmpi(cfg.metricOrderRoiOrdering, 'lowcorrfirst')
    roiOrderIdx = metricOrderIdx;
end

roisRoiOrder = rois31(roiOrderIdx);

X_roiOrder = nan(nSub, nROI * nMet);
labels_roiOrder = cell(nROI * nMet, 1);

col = 1;
for r = 1:nROI
    srcRoiIdx = roiOrderIdx(r);
    for m = 1:nMet
        thisMetric = cfg.metricVars{m};
        X_roiOrder(:, col) = metricData.(thisMetric)(:, srcRoiIdx);
        labels_roiOrder{col} = sprintf('%s_%s', roisRoiOrder{r}, cfg.metricDisplayLabels{m});
        col = col + 1;
    end
end

[R93r, P93rRaw, P93rFdr, N93r] = corr_pairwise_complete(X_roiOrder, cfg.minSubjectsPerCell);
[R93rSpearman, P93rSpearmanRaw, P93rSpearmanFdr, N93rSpearman] = corr_pairwise_complete_type(X_roiOrder, cfg.minSubjectsPerCell, 'Spearman');

outStruct.R_93_roiOrder = R93r;
outStruct.P_93_roiOrder = P93rFdr;
outStruct.P_93_roiOrder_raw = P93rRaw;
outStruct.N_93_roiOrder = N93r;
outStruct.R_93_roiOrder_spearman = R93rSpearman;
outStruct.P_93_roiOrder_spearman = P93rSpearmanFdr;
outStruct.P_93_roiOrder_spearman_raw = P93rSpearmanRaw;
outStruct.N_93_roiOrder_spearman = N93rSpearman;
outStruct.labels_93_roiOrder = labels_roiOrder;
outStruct.roiOrder_roiOrder = cellstr(roisRoiOrder);

if cfg.saveTables
    save_matrix_with_labels(R93r, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_r.csv', crossMatrixTag)));
    save_matrix_with_labels(P93rRaw, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_p_raw.csv', crossMatrixTag)));
    save_matrix_with_labels(P93rFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_p_fdr.csv', crossMatrixTag)));
    save_matrix_with_labels(P93rFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_p.csv', crossMatrixTag)));
    save_matrix_with_labels(N93r, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_n.csv', crossMatrixTag)));
    save_matrix_with_labels(R93rSpearman, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_spearman_r.csv', crossMatrixTag)));
    save_matrix_with_labels(P93rSpearmanRaw, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_spearman_p_raw.csv', crossMatrixTag)));
    save_matrix_with_labels(P93rSpearmanFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_spearman_p_fdr.csv', crossMatrixTag)));
    save_matrix_with_labels(P93rSpearmanFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_spearman_p.csv', crossMatrixTag)));
    save_matrix_with_labels(N93rSpearman, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, sprintf('covariance_%s_roiOrder_spearman_n.csv', crossMatrixTag)));

    if strcmp(crossMatrixTag, '93x93')
        save_matrix_with_labels(R93r, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_r.csv'));
        save_matrix_with_labels(P93rRaw, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_p_raw.csv'));
        save_matrix_with_labels(P93rFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_p_fdr.csv'));
        save_matrix_with_labels(P93rFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_p.csv'));
        save_matrix_with_labels(N93r, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_n.csv'));
        save_matrix_with_labels(R93rSpearman, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_spearman_r.csv'));
        save_matrix_with_labels(P93rSpearmanRaw, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_spearman_p_raw.csv'));
        save_matrix_with_labels(P93rSpearmanFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_spearman_p_fdr.csv'));
        save_matrix_with_labels(P93rSpearmanFdr, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_spearman_p.csv'));
        save_matrix_with_labels(N93rSpearman, labels_roiOrder, labels_roiOrder, fullfile(subDirTablesCross, 'covariance_93x93_roiOrder_spearman_n.csv'));
    end

    save_label_order_csv(labels_roiOrder, fullfile(subDirTablesCross, sprintf('label_order_%s_roiOrder.csv', crossMatrixTag)));
    if strcmp(crossMatrixTag, '93x93')
        save_label_order_csv(labels_roiOrder, fullfile(subDirTablesCross, 'label_order_93x93_roiOrder.csv'));
    end
end

if cfg.savePlots
    plot_93_roi_order_matrix(R93r, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, sprintf('covariance_%s_roiOrder.png', crossMatrixTag)), cfg, crossMatrixTag, 'Pearson r');
    plot_93_roi_order_matrix(R93rSpearman, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, sprintf('covariance_%s_roiOrder_spearman.png', crossMatrixTag)), cfg, crossMatrixTag, 'Spearman \rho');

    plot_93_roi_order_matrix(R93r, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, sprintf('covariance_%s_roiOrder_nolabels.png', crossMatrixTag)), cfg, crossMatrixTag, 'Pearson r', false);
    plot_93_roi_order_matrix(R93rSpearman, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, sprintf('covariance_%s_roiOrder_spearman_nolabels.png', crossMatrixTag)), cfg, crossMatrixTag, 'Spearman \rho', false);

    if strcmp(crossMatrixTag, '93x93')
        plot_93_roi_order_matrix(R93r, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, 'covariance_93x93_roiOrder.png'), cfg, crossMatrixTag, 'Pearson r');
        plot_93_roi_order_matrix(R93rSpearman, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, 'covariance_93x93_roiOrder_spearman.png'), cfg, crossMatrixTag, 'Spearman \rho');

        plot_93_roi_order_matrix(R93r, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, 'covariance_93x93_roiOrder_nolabels.png'), cfg, crossMatrixTag, 'Pearson r', false);
        plot_93_roi_order_matrix(R93rSpearman, labels_roiOrder, nROI, nMet, cfg.metricDisplayLabels, fullfile(subDirFigsCross, 'covariance_93x93_roiOrder_spearman_nolabels.png'), cfg, crossMatrixTag, 'Spearman \rho', false);
    end
end

if cfg.saveMat
    save(fullfile(subDirMat, 'covariance_matrices_cortical.mat'), 'outStruct');
end

fprintf('Saved correlation-matrix outputs to:\n%s\n', analysisRoot);

end

% ========================================================================
function cfg = apply_defaults(cfg)

if ~isfield(cfg, 'inFile'); cfg.inFile = ''; end
if ~isfield(cfg, 'inTable'); cfg.inTable = []; end
if ~isfield(cfg, 'outDir'); error('cfg.outDir is required.'); end
if ~isfield(cfg, 'analysisTag') || isempty(cfg.analysisTag); cfg.analysisTag = 'analysis'; end
if ~isfield(cfg, 'metricVars') || isempty(cfg.metricVars); cfg.metricVars = {'r1','ratio','icvf'}; end
if ~isfield(cfg, 'metricDisplayLabels') || isempty(cfg.metricDisplayLabels)
    cfg.metricDisplayLabels = humanize_metric_labels(cfg.metricVars);
end
if ~isfield(cfg, 'minSubjectsPerCell') || isempty(cfg.minSubjectsPerCell); cfg.minSubjectsPerCell = 5; end
if ~isfield(cfg, 'roiClassFilter'); cfg.roiClassFilter = 'cortical'; end
if ~isfield(cfg, 'collapseHemispheres') || isempty(cfg.collapseHemispheres); cfg.collapseHemispheres = true; end
if ~isfield(cfg, 'subjectVar') || isempty(cfg.subjectVar); cfg.subjectVar = 'subject'; end
if ~isfield(cfg, 'roiVar') || isempty(cfg.roiVar); cfg.roiVar = 'roi'; end
if ~isfield(cfg, 'hemiVar') || isempty(cfg.hemiVar); cfg.hemiVar = 'hemi'; end
if ~isfield(cfg, 'roiClassVar') || isempty(cfg.roiClassVar); cfg.roiClassVar = 'roi_class'; end
if ~isfield(cfg, 'saveTables') || isempty(cfg.saveTables); cfg.saveTables = true; end
if ~isfield(cfg, 'savePlots') || isempty(cfg.savePlots); cfg.savePlots = true; end
if ~isfield(cfg, 'saveMat') || isempty(cfg.saveMat); cfg.saveMat = true; end
if ~isfield(cfg, 'showFigures') || isempty(cfg.showFigures); cfg.showFigures = false; end
if ~isfield(cfg, 'figureColor') || isempty(cfg.figureColor); cfg.figureColor = 'w'; end
if ~isfield(cfg, 'metricOrderTickLabelMode') || isempty(cfg.metricOrderTickLabelMode); cfg.metricOrderTickLabelMode = 'roiName'; end
if ~isfield(cfg, 'metricOrderRoiOrdering') || isempty(cfg.metricOrderRoiOrdering); cfg.metricOrderRoiOrdering = 'sagittalfixed'; end
if ~isfield(cfg, 'roiBaseOrder') || isempty(cfg.roiBaseOrder); cfg.roiBaseOrder = {}; end
if ~isfield(cfg, 'colorLimitsMode') || isempty(cfg.colorLimitsMode); cfg.colorLimitsMode = 'fixed'; end
if ~isfield(cfg, 'fixedColorLimits') || isempty(cfg.fixedColorLimits); cfg.fixedColorLimits = [-1 1]; end

cfg.metricVars = cellstr(cfg.metricVars);
cfg.metricDisplayLabels = cellstr(cfg.metricDisplayLabels);
cfg.roiBaseOrder = cellstr(string(cfg.roiBaseOrder));

if numel(cfg.metricDisplayLabels) ~= numel(cfg.metricVars)
    error('cfg.metricDisplayLabels must match cfg.metricVars in length.');
end

cfg.colorLimitsMode = lower(string(cfg.colorLimitsMode));
if ~ismember(cfg.colorLimitsMode, ["fixed", "data"])
    error('cfg.colorLimitsMode must be either ''fixed'' or ''data''.');
end

cfg.metricOrderRoiOrdering = lower(string(cfg.metricOrderRoiOrdering));
if ~ismember(cfg.metricOrderRoiOrdering, ["stable", "lowcorrfirst", "sagittalfixed"])
    error('cfg.metricOrderRoiOrdering must be ''stable'', ''lowCorrFirst'' or ''sagittalFixed''.');
end

if ~isnumeric(cfg.fixedColorLimits) || numel(cfg.fixedColorLimits) ~= 2
    error('cfg.fixedColorLimits must be a numeric 1x2 vector, e.g. [-1 1].');
end
cfg.fixedColorLimits = double(cfg.fixedColorLimits(:)');
if cfg.fixedColorLimits(1) >= cfg.fixedColorLimits(2)
    error('cfg.fixedColorLimits must satisfy min < max.');
end

end

% ========================================================================
function validate_cfg(cfg)

if isempty(cfg.inFile) && isempty(cfg.inTable)
    error('Either cfg.inFile or cfg.inTable must be provided.');
end

if ~isempty(cfg.inFile) && ~isfile(cfg.inFile)
    error('Input file does not exist: %s', cfg.inFile);
end

end

% ========================================================================
function ensure_dirs(paths)
for i = 1:numel(paths)
    mkdir(paths{i});
end
end

% ========================================================================
function baseROI = strip_hemi_from_roi_names(roiNames)

if isstring(roiNames)
    baseROI = cellstr(roiNames);
elseif iscellstr(roiNames)
    baseROI = roiNames;
else
    baseROI = cellstr(string(roiNames));
end

baseROI = regexprep(baseROI, '^ctx-lh-', '');
baseROI = regexprep(baseROI, '^ctx-rh-', '');
baseROI = regexprep(baseROI, '^lh_', '');
baseROI = regexprep(baseROI, '^rh_', '');
baseROI = regexprep(baseROI, '^Left-', '');
baseROI = regexprep(baseROI, '^Right-', '');

end

% ========================================================================
function hemiNorm = normalize_hemi_labels(hemiVals, roiVals)

hemiNorm = strings(numel(roiVals), 1);

for i = 1:numel(roiVals)
    h = "";
    if ~isempty(hemiVals)
        h = lower(string(hemiVals(i)));
    end
    r = lower(string(roiVals(i)));

    if startsWith(h, "lh") || contains(h, "left") || startsWith(r, "ctx-lh-") || startsWith(r, "lh_") || startsWith(r, "left-")
        hemiNorm(i) = "lh";
    elseif startsWith(h, "rh") || contains(h, "right") || startsWith(r, "ctx-rh-") || startsWith(r, "rh_") || startsWith(r, "right-")
        hemiNorm(i) = "rh";
    else
        hemiNorm(i) = "mid";
    end
end

end

% ========================================================================
function orderedLabels = reorder_roi_labels(roiLabels, cfg)

roiLabels = string(roiLabels(:));

if isempty(roiLabels)
    orderedLabels = roiLabels;
    return;
end

if strcmpi(cfg.metricOrderRoiOrdering, 'stable')
    orderedLabels = roiLabels;
    return;
end

if strcmpi(cfg.metricOrderRoiOrdering, 'lowcorrfirst')
    orderedLabels = roiLabels;
    return;
end

[hemiPart, basePart] = split_hemi_base(roiLabels);

hemiRank = ones(numel(roiLabels), 1) * 3;
hemiRank(strcmpi(hemiPart, "lh")) = 1;
hemiRank(strcmpi(hemiPart, "rh")) = 2;

if isempty(cfg.roiBaseOrder)
    [~, baseRank] = sort(lower(basePart));
    tmp = nan(numel(baseRank), 1);
    tmp(baseRank) = 1:numel(baseRank);
    baseRank = tmp;
else
    normBaseOrder = normalize_roi_token(string(cfg.roiBaseOrder(:)));
    normBase = normalize_roi_token(basePart);
    baseRank = ones(numel(normBase), 1) * (numel(normBaseOrder) + 1);

    for i = 1:numel(normBase)
        idx = find(normBaseOrder == normBase(i), 1, 'first');
        if ~isempty(idx)
            baseRank(i) = idx;
        end
    end

    missingMask = baseRank == (numel(normBaseOrder) + 1);
    if any(missingMask)
        [~, ordMissing] = sort(lower(basePart(missingMask)));
        seq = (numel(normBaseOrder) + 1) : (numel(normBaseOrder) + sum(missingMask));
        tmp = seq;
        baseRank(missingMask) = tmp(ordMissing);
    end
end

[~, ord] = sortrows([hemiRank, baseRank, (1:numel(roiLabels))']);
orderedLabels = roiLabels(ord);

end

% ========================================================================
function [hemiPart, basePart] = split_hemi_base(roiLabels)

roiLabels = string(roiLabels(:));
hemiPart = strings(numel(roiLabels), 1);
basePart = roiLabels;

for i = 1:numel(roiLabels)
    s = roiLabels(i);
    if startsWith(s, "lh_")
        hemiPart(i) = "lh";
        basePart(i) = extractAfter(s, 3);
    elseif startsWith(s, "rh_")
        hemiPart(i) = "rh";
        basePart(i) = extractAfter(s, 3);
    elseif startsWith(s, "mid_")
        hemiPart(i) = "mid";
        basePart(i) = extractAfter(s, 4);
    else
        hemiPart(i) = "mid";
        basePart(i) = s;
    end
end

end

% ========================================================================
function out = normalize_roi_token(in)

in = string(in);
out = lower(regexprep(in, '[^a-zA-Z0-9]+', ''));

end

% ========================================================================
function labels = humanize_metric_labels(metricVars)
labels = cell(size(metricVars));
for i = 1:numel(metricVars)
    s = metricVars{i};
    s = strrep(s, '_', ' ');
    if ~isempty(s)
        s(1) = upper(s(1));
    end
    labels{i} = strtrim(s);
end

end
% ========================================================================
function prefix = metric_prefix(displayLabel, metricVar)

if ~isempty(displayLabel)
    prefix = regexprep(displayLabel, '[^a-zA-Z0-9]+', '');
else
    prefix = regexprep(metricVar, '[^a-zA-Z0-9]+', '');
end

if isempty(prefix)
    prefix = regexprep(metricVar, '[^a-zA-Z0-9]+', '');
end

end
% ========================================================================
function [R, Praw, Pfdr, N] = corr_pairwise_complete(X, minN)

[R, Praw, Pfdr, N] = corr_pairwise_complete_type(X, minN, 'Pearson');

end

% ========================================================================
function [R, Praw, Pfdr, N] = corr_pairwise_complete_type(X, minN, corrType)

nVar = size(X, 2);
R = nan(nVar, nVar);
Praw = nan(nVar, nVar);
N = zeros(nVar, nVar);

for i = 1:nVar
    for j = i:nVar
        xi = X(:, i);
        xj = X(:, j);

        keep = isfinite(xi) & isfinite(xj);
        n = sum(keep);

        N(i, j) = n;
        N(j, i) = n;

        if n < minN
            r = NaN;
            p = NaN;
        else
            [r, p] = corr(xi(keep), xj(keep), 'Type', corrType);
        end

        R(i, j) = r;
        R(j, i) = r;
        Praw(i, j) = p;
        Praw(j, i) = p;
    end
end

    % Apply FDR correction to p-values
    Pfdr = apply_fdr_correction(Praw);

end

% ========================================================================
function save_matrix_with_labels(M, rowLabels, colLabels, outFile)

varNames = matlab.lang.makeValidName(colLabels);
varNames = matlab.lang.makeUniqueStrings(varNames, {}, namelengthmax);

T = array2table(M, 'VariableNames', varNames);
T = addvars(T, rowLabels(:), 'Before', 1, 'NewVariableNames', 'row_label');
writetable(T, outFile);

end

% ========================================================================
function save_label_order_csv(labels, outFile)

labels = cellstr(string(labels(:)));
idx = (1:numel(labels))';
T = table(idx, labels, 'VariableNames', {'order_index','label'});
writetable(T, outFile);

end

% ========================================================================
function plot_31x31_matrix(R, roiLabels, metricLabel, outFile, cfg, matrixTag, corrLabel)

f = figure('Color', cfg.figureColor, 'Position', [100 100 900 800]);
ax = axes('Parent', f);
imagesc(ax, R);
clim = resolve_color_limits(R, cfg);
caxis(ax, clim);
axis(ax, 'image');
colormap(ax, get_hot_cold_colormap());
c = colorbar(ax);
set(c, 'Color', 'k', 'FontSize', 16);
set_colorbar_end_ticks(c, clim);
set(ax, ...
    'XTick', 1:numel(roiLabels), ...
    'YTick', 1:numel(roiLabels), ...
    'XTickLabel', roiLabels, ...
    'YTickLabel', roiLabels, ...
    'TickLabelInterpreter', 'none', ...
    'FontSize', 8, ...
    'XColor', 'k', ...
    'YColor', 'k');
xtickangle(ax, 90);
if strcmpi(cfg.analysisTag, 'residuals')
    titleStr = sprintf('%s correlation matrix (%s, residuals): %s', matrixTag, corrLabel, metricLabel);
else
    titleStr = sprintf('%s correlation matrix (%s): %s', matrixTag, corrLabel, metricLabel);
end
title(ax, titleStr, 'Interpreter', 'none', 'Color', 'k', 'FontSize', 18);
save_figure_with_fig(f, outFile);
close(f);

end

% ========================================================================
function plot_93_metric_order_matrix(R, tickLabels, metricLabels, nROI, outFile, cfg, matrixTag, corrLabel, showTickLabels)

if nargin < 9
    showTickLabels = true;
end

f = figure('Color', cfg.figureColor, 'Position', [100 100 1300 1050]);
ax = axes('Parent', f);
imagesc(ax, R);
clim = resolve_color_limits(R, cfg);
caxis(ax, clim);
axis(ax, 'image');
colormap(ax, get_hot_cold_colormap());
c = colorbar(ax);
set(c, 'Color', 'k', 'FontSize', 18);
set_colorbar_end_ticks(c, clim);
set(ax, 'Position', [0.12 0.18 0.76 0.74]);

nTot = numel(tickLabels);
if showTickLabels
    set(ax, ...
        'XTick', 1:nTot, ...
        'YTick', 1:nTot, ...
        'XTickLabel', tickLabels, ...
        'YTickLabel', tickLabels, ...
        'TickLabelInterpreter', 'none', ...
        'FontSize', 5, ...
        'XColor', 'k', ...
        'YColor', 'k');
    xtickangle(ax, 90);
else
    set(ax, ...
        'XTick', [], ...
        'YTick', [], ...
        'XTickLabel', {}, ...
        'YTickLabel', {}, ...
        'XColor', 'k', ...
        'YColor', 'k');
end
if strcmpi(cfg.analysisTag, 'residuals')
    titleStr = sprintf('%s correlation matrix (%s, residuals): ordered by metric', matrixTag, corrLabel);
else
    titleStr = sprintf('%s correlation matrix (%s): ordered by metric', matrixTag, corrLabel);
end
title(ax, titleStr, 'Color', 'k', 'FontSize', 24);
hold(ax, 'on');

for k = nROI + 0.5 : nROI : (nTot - 0.5)
    xline(ax, k, 'k-', 'LineWidth', 1.5);
    yline(ax, k, 'k-', 'LineWidth', 1.5);
end

if showTickLabels
    for m = 1:numel(metricLabels)
        blockStart = (m - 1) * nROI + 1;
        blockEnd   = m * nROI;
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

    for m = 1:numel(metricLabels)
        blockStart = (m - 1) * nROI + 1;
        blockEnd   = m * nROI;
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
        'String', 'ROI index repeated within each metric block', ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', ...
        'FontSize', 10, ...
        'Color', 'k');
end

save_figure_with_fig(f, outFile);
close(f);

end

% ========================================================================
function plot_93_metric_order_matrix_zerodiagonal(R, tickLabels, metricLabels, nROI, outFile, cfg, matrixTag, corrLabel, showTickLabels)

if nargin < 9
    showTickLabels = true;
end

f = figure('Color', cfg.figureColor, 'Position', [100 100 1300 1050]);
ax = axes('Parent', f);
imagesc(ax, R);
clim = resolve_color_limits(R, cfg);
caxis(ax, clim);
axis(ax, 'image');
colormap(ax, get_hot_cold_colormap());
c = colorbar(ax);
set(c, 'Color', 'k', 'FontSize', 18);
set_colorbar_end_ticks(c, clim);
set(ax, 'Position', [0.12 0.18 0.76 0.74]);

nTot = numel(tickLabels);
if showTickLabels
    set(ax, ...
        'XTick', 1:nTot, ...
        'YTick', 1:nTot, ...
        'XTickLabel', tickLabels, ...
        'YTickLabel', tickLabels, ...
        'TickLabelInterpreter', 'none', ...
        'FontSize', 5, ...
        'XColor', 'k', ...
        'YColor', 'k');
    xtickangle(ax, 90);
else
    set(ax, ...
        'XTick', [], ...
        'YTick', [], ...
        'XTickLabel', {}, ...
        'YTickLabel', {}, ...
        'XColor', 'k', ...
        'YColor', 'k');
end
if strcmpi(cfg.analysisTag, 'residuals')
    titleStr = sprintf('%s correlation matrix (%s, residuals): ordered by metric (zero diagonal)', matrixTag, corrLabel);
else
    titleStr = sprintf('%s correlation matrix (%s): ordered by metric (zero diagonal)', matrixTag, corrLabel);
end
title(ax, titleStr, 'Color', 'k', 'FontSize', 24);
hold(ax, 'on');

for k = nROI + 0.5 : nROI : (nTot - 0.5)
    xline(ax, k, 'k-', 'LineWidth', 1.5);
    yline(ax, k, 'k-', 'LineWidth', 1.5);
end

if showTickLabels
    for m = 1:numel(metricLabels)
        blockStart = (m - 1) * nROI + 1;
        blockEnd   = m * nROI;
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

    for m = 1:numel(metricLabels)
        blockStart = (m - 1) * nROI + 1;
        blockEnd   = m * nROI;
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
        'String', 'ROI index repeated within each metric block', ...
        'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', ...
        'FontSize', 10, ...
        'Color', 'k');
end

save_figure_with_fig(f, outFile);
close(f);

end

% ========================================================================
function plot_93_roi_order_matrix(R, labels_roiOrder, nROI, nMet, metricLabels, outFile, cfg, matrixTag, corrLabel, showTickLabels)

if nargin < 10
    showTickLabels = true;
end

f = figure('Color', cfg.figureColor, 'Position', [100 100 1300 1050]);
ax = axes('Parent', f);
imagesc(ax, R);
clim = resolve_color_limits(R, cfg);
caxis(ax, clim);
axis(ax, 'image');
colormap(ax, get_hot_cold_colormap());
c = colorbar(ax);
set(c, 'Color', 'k', 'FontSize', 18);
set_colorbar_end_ticks(c, clim);
set(ax, 'Position', [0.17 0.18 0.71 0.74]);

nTot = numel(labels_roiOrder);

metricTickLabels = repmat(metricLabels, 1, nROI);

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
        'XTickLabel', {}, ...
        'YTickLabel', {}, ...
        'XColor', 'k', ...
        'YColor', 'k');
end
if strcmpi(cfg.analysisTag, 'residuals')
    titleStr = sprintf('%s correlation matrix (%s, residuals): ordered by ROI', matrixTag, corrLabel);
else
    titleStr = sprintf('%s correlation matrix (%s): ordered by ROI', matrixTag, corrLabel);
end
title(ax, titleStr, 'Color', 'k', 'FontSize', 24);
hold(ax, 'on');

for k = nMet + 0.5 : nMet : (nTot - 0.5)
    xline(ax, k, 'k-');
    yline(ax, k, 'k-');
end

roiNames = cell(nROI, 1);
for r = 1:nROI
    idx = (r - 1) * nMet + 1;
    thisLabel = labels_roiOrder{idx};
    suffix = ['_' metricLabels{1}];
    if endsWith(thisLabel, suffix)
        roiNames{r} = extractBefore(thisLabel, strlength(thisLabel) - strlength(suffix) + 1);
    else
        splitParts = split(thisLabel, '_');
        roiNames{r} = strjoin(splitParts(1:max(1, numel(splitParts)-1)), '_');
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

% ========================================================================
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

% ========================================================================
function clim = resolve_color_limits(R, cfg)

if strcmpi(cfg.colorLimitsMode, 'fixed')
    clim = cfg.fixedColorLimits;
    return;
end

vals = R(isfinite(R));
if isempty(vals)
    clim = cfg.fixedColorLimits;
    return;
end

minVal = min(vals);
maxVal = max(vals);
if minVal == maxVal
    delta = max(1e-6, abs(minVal) * 1e-6);
    clim = [minVal - delta, maxVal + delta];
else
    clim = [minVal, maxVal];
end

end

function Pout = apply_fdr_correction(Pin)
%APPLY_FDR_CORRECTION Apply Benjamini-Hochberg FDR correction to p-value matrix
%
% Takes a symmetric p-value matrix and applies FDR correction to the unique
% p-values (upper triangle), then fills in the symmetric lower triangle.
%
% Input:  Pin  - symmetric NxN matrix of p-values (may contain NaN)
% Output: Pout - same size matrix with FDR-adjusted p-values

Pout = Pin;

% Extract upper triangle p-values (excluding diagonal)
upper = triu(true(size(Pin)), 1);
pvals = Pin(upper);

finite_mask = isfinite(pvals);
pvals_finite = pvals(finite_mask);

if isempty(pvals_finite) || numel(pvals_finite) <= 1
    return; % Nothing to correct
end

[pvals_sorted, sortIdx] = sort(pvals_finite);
m = numel(pvals_sorted);

% Benjamini-Hochberg adjusted p-values
adjSorted = pvals_sorted .* m ./ (1:m)';
adjSorted = flip(cummin(flip(adjSorted)));
adjSorted = min(adjSorted, 1);

adj = nan(size(pvals_finite));
adj(sortIdx) = adjSorted;

pvals_adj = pvals;
pvals_adj(finite_mask) = adj;

Pout(upper) = pvals_adj;
Pout(tril(true(size(Pin)),-1)) = Pout(upper)';

diagIdx = 1:(size(Pin, 1) + 1):numel(Pin);
Pout(diagIdx) = Pin(diagIdx);

end

% ========================================================================
function set_colorbar_end_ticks(colorbarHandle, clim)

if ~isnumeric(clim) || numel(clim) ~= 2 || ~all(isfinite(clim))
    return;
end

currentTicks = colorbarHandle.Ticks;
allTicks = unique([clim(1), currentTicks(:)', clim(2)]);
allTicks = allTicks(allTicks >= clim(1) & allTicks <= clim(2));

if numel(allTicks) < 2
    allTicks = [clim(1), clim(2)];
end

colorbarHandle.Ticks = allTicks;

end

% ========================================================================
function Rout = build_metric_order_zerodiagonal_matrix(Rin, Pin)

Rout = Rin;
Rout(~isfinite(Rout)) = 0;
n = size(Rout, 1);
Rout(1:n+1:end) = 0;

% Zero out lower diagonal correlations where FDR-adjusted p-value >= 0.05
lowerMask = tril(true(size(Rout)), -1);
lowerVals = Rout(lowerMask);
lowerPvals = Pin(lowerMask);

% Keep only correlations with FDR-corrected p-value < 0.05
notSignificant = isnan(lowerPvals) | lowerPvals >= 0.05;
lowerVals(notSignificant) = 0;
Rout(lowerMask) = lowerVals;

end

function save_figure_with_fig(f, outFile)

saveas(f, outFile);
[outDir, outName, ~] = fileparts(outFile);
savefig(f, fullfile(outDir, [outName '.fig']));

end