function out = run_tissue_class_analysis(projectFolder, bidsDerivFolder, path2QSIprepdir, path2R1mapdir, path2T1T2dir, path2QSIrecondir, path2FSdir, bidsNODDIfile, outDir, varargin)
%RUN_TISSUE_CLASS_ANALYSIS_V2
% New tissue-class analysis module built on the existing pipeline, but kept
% separate from the legacy code path.
%
% Tissue classes:
%   - Cortical GM
%   - Subcortical GM
%   - White Matter
%   - CSF
%   - Cerebellar GM
%   - Cerebellar WM
%
% Main outputs:
%   - pooled histograms per metric and tissue class
%   - threshold curves (mean, std, 95% CI)
%   - derivative curves
%   - tissue-wise correlation matrices
%   - bootstrap comparison of raw vs thresholded correlations
%
% Authored by: Kalle Falk 2026

if nargin < 9 || isempty(outDir)
    outDir = fullfile(projectFolder, 'Dissemination', 'tissue_class_analysis_v2');
end

p = inputParser;
addParameter(p, 'thresholdGrid', 0.10:0.10:0.90, @(x) isnumeric(x) && isvector(x) && all(x >= 0) && all(x <= 1));
addParameter(p, 'operatingThreshold', 0.40, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x <= 1);
addParameter(p, 'noThresholdC1', 0.10, @(x) isnumeric(x) && isscalar(x) && x >= 0 && x <= 1);
addParameter(p, 'useErodedSubcorticalAsegGM', false, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'metricNames', {'R1map','Ratio','ICVF','OD','ISOVF'}, @(x) iscellstr(x) || isstring(x));
addParameter(p, 'analysisTag', 'tissue_v2', @(x) ischar(x) || isstring(x));
addParameter(p, 'maxSubjectsToRun', Inf, @(x) isnumeric(x) && isscalar(x) && x >= 0);
addParameter(p, 'maxSubjectsForHist', 3, @(x) isnumeric(x) && isscalar(x) && x >= 0);
parse(p, varargin{:});

cfg = p.Results;
metricNames = cellstr(string(cfg.metricNames));
operatingThreshold = cfg.operatingThreshold;
noThresholdC1 = cfg.noThresholdC1;
useErodedSubcorticalAsegGM = logical(cfg.useErodedSubcorticalAsegGM);
analysisTag = char(cfg.analysisTag);
histThresholds = unique([noThresholdC1, operatingThreshold]);
thresholdGrid = unique(sort([cfg.thresholdGrid(:)', histThresholds]));

analysisRoot = fullfile(outDir, analysisTag);

histDir  = fullfile(analysisRoot, 'histograms');
curveDir = fullfile(analysisRoot, 'threshold_curves');
derivDir = fullfile(analysisRoot, 'derivatives');
corrDir  = fullfile(analysisRoot, 'correlations');
tableDir = fullfile(analysisRoot, 'metric_tables');
subjectHistQcDir = fullfile(histDir, 'subject_overlay_qc');
roiHistQcDir = fullfile(analysisRoot, 'roi_histograms_overlay');
for d = {analysisRoot, histDir, curveDir, derivDir, corrDir, tableDir, subjectHistQcDir, roiHistQcDir}
    mkdir(d{1});
end

subjects = dir(fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline', 'sub-*'));
if isempty(subjects)
    error('No subjects found for tissue analysis under %s', bidsDerivFolder);
end

maxSubjectsToRun = cfg.maxSubjectsToRun;
if isfinite(maxSubjectsToRun)
    maxSubjectsToRun = floor(maxSubjectsToRun);
    if numel(subjects) > maxSubjectsToRun
        fprintf('[tissue-v2] Limiting analysis to first %d of %d subjects\n', maxSubjectsToRun, numel(subjects));
        subjects = subjects(1:maxSubjectsToRun);
    end
end

classDefs = tissue_class_definitions();
classNames = {classDefs.name};
classLabels = {classDefs.label};
plotOrder = tissue_plot_ordering();

qcMaskOutDir = fullfile(analysisRoot, 'qc_masks');
mkdir(qcMaskOutDir);
qcMasksWritten = false;
subjectOverlayQcCount = 0;
roiOverlayQcCount = 0;

% ---------------------------------------------------------------------
% Extraction stage
% ---------------------------------------------------------------------
subjectMetricTable = empty_subject_metric_summary_table();
pooledHistValues = struct();
for h = 1:numel(histThresholds)
    thrKey = threshold_to_key(histThresholds(h));
    pooledHistValues.(thrKey) = struct();
    for c = 1:numel(classNames)
        pooledHistValues.(thrKey).(classNames{c}) = struct();
        for m = 1:numel(metricNames)
            pooledHistValues.(thrKey).(classNames{c}).(metricNames{m}) = [];
        end
    end
end

skippedSubjectsLog = table('Size', [0 4], ...
    'VariableTypes', {'string','string','string','string'}, ...
    'VariableNames', {'subject','stage','reason','missing_files'});

for s = 1:numel(subjects)
    sub = subjects(s).name;
    fprintf('[tissue-v2] subject %d/%d: %s\n', s, numel(subjects), sub);

    subjData = extract_subject_tissue_values( ...
        sub, bidsDerivFolder, path2QSIprepdir, path2R1mapdir, path2T1T2dir, path2QSIrecondir, path2FSdir, ...
        classDefs, metricNames, thresholdGrid, operatingThreshold, useErodedSubcorticalAsegGM, noThresholdC1, histThresholds);

    if ~isfield(subjData, 'status') || ~strcmpi(string(subjData.status), "ok")
        missingFilesStr = "";
        if isfield(subjData, 'missingFiles') && ~isempty(subjData.missingFiles)
            missingFilesStr = strjoin(string(subjData.missingFiles), '; ');
        end

        reasonStr = "subject skipped";
        if isfield(subjData, 'skipReason') && strlength(string(subjData.skipReason)) > 0
            reasonStr = string(subjData.skipReason);
        end

        skippedSubjectsLog(end+1, :) = {string(sub), "extraction", reasonStr, missingFilesStr}; %#ok<AGROW>
        warning('[tissue-v2] Skipping %s: %s', sub, char(reasonStr));
        if strlength(missingFilesStr) > 0
            fprintf('[tissue-v2] Missing files for %s: %s\n', sub, char(missingFilesStr));
        end
        continue;
    end

    subjectMetricTable = [subjectMetricTable; subjData.summaryTable]; %#ok<AGROW>

    for h = 1:numel(histThresholds)
        thrKey = threshold_to_key(histThresholds(h));
        for c = 1:numel(classNames)
            for m = 1:numel(metricNames)
                pooledHistValues.(thrKey).(classNames{c}).(metricNames{m}) = [ ...
                    pooledHistValues.(thrKey).(classNames{c}).(metricNames{m}); ...
                    subjData.pooledByThreshold.(thrKey).(classNames{c}).(metricNames{m})]; %#ok<AGROW>
            end
        end
    end

    if ~qcMasksWritten
        try
            export_subject_qc_masks(sub, bidsDerivFolder, path2QSIprepdir, classDefs, operatingThreshold, useErodedSubcorticalAsegGM, noThresholdC1, qcMaskOutDir);
            qcMasksWritten = true;
        catch ME
            warning('[tissue-v2] Failed to export QC masks for %s: %s', sub, ME.message);
        end
    end

    if subjectOverlayQcCount < cfg.maxSubjectsForHist
        try
            plot_subject_tissue_overlay_histograms(subjData, sub, metricNames, classNames, classLabels, plotOrder, subjectHistQcDir, noThresholdC1, operatingThreshold);
            subjectOverlayQcCount = subjectOverlayQcCount + 1;
        catch ME
            warning('[tissue-v2] Failed subject-level tissue overlay histograms for %s: %s', sub, ME.message);
        end
    end

    if roiOverlayQcCount < cfg.maxSubjectsForHist
        try
            plot_subject_roi_overlay_histograms(sub, bidsDerivFolder, path2QSIprepdir, path2R1mapdir, path2T1T2dir, path2QSIrecondir, metricNames, noThresholdC1, operatingThreshold, roiHistQcDir);
            roiOverlayQcCount = roiOverlayQcCount + 1;
        catch ME
            warning('[tissue-v2] Failed subject-level ROI overlay histograms for %s: %s', sub, ME.message);
        end
    end
end

writetable(subjectMetricTable, fullfile(analysisRoot, 'tissue_subject_threshold_summary.csv'));
if ~isempty(skippedSubjectsLog)
    writetable(skippedSubjectsLog, fullfile(analysisRoot, 'subjects_skipped_log.csv'));
    fid = fopen(fullfile(analysisRoot, 'subjects_skipped_log.txt'), 'w');
    if fid ~= -1
        for i = 1:height(skippedSubjectsLog)
            fprintf(fid, 'subject=%s | stage=%s | reason=%s | missing_files=%s\n', ...
                char(skippedSubjectsLog.subject(i)), char(skippedSubjectsLog.stage(i)), char(skippedSubjectsLog.reason(i)), char(skippedSubjectsLog.missing_files(i)));
        end
        fclose(fid);
    end
end

if isempty(subjectMetricTable)
    warning('[tissue-v2] No valid subjects available after file checks. See subjects_skipped_log.csv in %s', analysisRoot);
    out = struct();
    out.analysisRoot = analysisRoot;
    out.subjectMetricTable = subjectMetricTable;
    out.rawCase = struct();
    out.thrCase = struct();
    out.adjCase = struct();
    out.thresholdGrid = thresholdGrid;
    out.operatingThreshold = operatingThreshold;
    out.classNames = classNames;
    out.metricNames = metricNames;
    out.skippedSubjectsLog = skippedSubjectsLog;
    return;
end

% ---------------------------------------------------------------------
% Correlation analyses: no threshold, thresholded
% ---------------------------------------------------------------------
rawCase = make_tissue_correlation_case_from_summary(subjectMetricTable, classDefs, metricNames, noThresholdC1);
thrCase = make_tissue_correlation_case_from_summary(subjectMetricTable, classDefs, metricNames, operatingThreshold);

corrOutDir = fullfile(corrDir, 'correlation_tables');
mkdir(corrOutDir);
write_tissue_correlation_outputs(rawCase, fullfile(corrOutDir, 'no_threshold'));
write_tissue_correlation_outputs(thrCase, fullfile(corrOutDir, 'thresholded'));

bootstrap_tissue_correlation_differences(rawCase, thrCase, corrOutDir);
plot_tissue_correlation_matrices(rawCase, fullfile(corrDir, 'no_threshold'));
plot_tissue_correlation_matrices(thrCase, fullfile(corrDir, 'thresholded'));
plot_tissue_correlation_scatterplots(rawCase, fullfile(corrDir, 'no_threshold'));
plot_tissue_correlation_scatterplots(thrCase, fullfile(corrDir, 'thresholded'));

% ---------------------------------------------------------------------
% Correlation analyses (voxel-count controlled): no threshold, thresholded
% ---------------------------------------------------------------------
corrCtrlOutDir = fullfile(corrDir, 'correlations_voxelcount_controlled');
mkdir(corrCtrlOutDir);

rawCaseCtrl = make_tissue_correlation_case_voxelcount_controlled(rawCase, classDefs, metricNames);
thrCaseCtrl = make_tissue_correlation_case_voxelcount_controlled(thrCase, classDefs, metricNames);

write_tissue_correlation_outputs(rawCaseCtrl, fullfile(corrCtrlOutDir, 'no_threshold'));
write_tissue_correlation_outputs(thrCaseCtrl, fullfile(corrCtrlOutDir, 'thresholded'));

bootstrap_tissue_correlation_differences_voxelcount_controlled(rawCase, thrCase, corrCtrlOutDir);
plot_tissue_correlation_matrices(rawCaseCtrl, fullfile(corrCtrlOutDir, 'no_threshold'));
plot_tissue_correlation_matrices(thrCaseCtrl, fullfile(corrCtrlOutDir, 'thresholded'));

% ---------------------------------------------------------------------
% Histograms: pooled operating-threshold distributions
% ---------------------------------------------------------------------
plot_tissue_histograms(pooledHistValues, metricNames, classNames, classLabels, plotOrder, histDir, histThresholds);

% ---------------------------------------------------------------------
% Export metric tables for R plotting
% ---------------------------------------------------------------------
export_tissue_metric_tables(subjectMetricTable, metricNames, classNames, thresholdGrid, tableDir);

% Curves and derivatives across threshold grid
% ---------------------------------------------------------------------
plot_tissue_threshold_curves(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, curveDir);
plot_tissue_derivatives(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, derivDir);
plot_metric_saturation_comparisons(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, curveDir);
plot_metric_saturation_derivatives(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, curveDir);

% ---------------------------------------------------------------------
% Threshold-overlay histograms: compare c1>=0.1 vs c1>=0.4 directly
% ---------------------------------------------------------------------
plot_histogram_threshold_overlay(pooledHistValues, metricNames, classNames, classLabels, plotOrder, histDir, noThresholdC1, operatingThreshold);

% ---------------------------------------------------------------------
out = struct();
out.analysisRoot = analysisRoot;
out.subjectMetricTable = subjectMetricTable;
out.rawCase = rawCase;
out.thrCase = thrCase;
out.rawCaseVoxelCountControlled = rawCaseCtrl;
out.thrCaseVoxelCountControlled = thrCaseCtrl;
out.thresholdGrid = thresholdGrid;
out.operatingThreshold = operatingThreshold;
out.useErodedSubcorticalAsegGM = useErodedSubcorticalAsegGM;
out.classNames = classNames;
out.metricNames = metricNames;
out.skippedSubjectsLog = skippedSubjectsLog;
out.noThresholdC1 = noThresholdC1;

fprintf('[tissue-v2] Output root: %s\n', analysisRoot);

end

% =====================================================================
% Extraction helpers
% =====================================================================
function subjData = extract_subject_tissue_values(sub, bidsDerivFolder, path2QSIprepdir, path2R1mapdir, path2T1T2dir, path2QSIrecondir, path2FSdir, classDefs, metricNames, thresholdGrid, operatingThreshold, useErodedSubcorticalAsegGM, noThresholdC1, poolThresholds)


spmRoot = fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline');
r1Root = path2R1mapdir;
ratioRoot = path2T1T2dir;
noddiRoot = path2QSIrecondir;
qsiPrepRoot = path2QSIprepdir;

anatSpm = fullfile(spmRoot, sub, 'anat');
anatQsi = fullfile(qsiPrepRoot, sub, 'anat');
anatR1 = fullfile(r1Root, sub, 'anat');
anatRatio = fullfile(ratioRoot, sub, 'anat');
dwiNoddi = fullfile(noddiRoot, sub, 'dwi');

labelPath = fullfile(anatQsi, sprintf('%s_space-ACPC_desc-aparc_aseg.nii.gz', sub));

probPaths = struct();
probPaths.gm = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-GM_probseg.nii', sub));
probPaths.wm = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-WM_probseg.nii', sub));
probPaths.csf = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-CSF_probseg.nii', sub));

metricPaths = struct();
metricPaths.R1map = fullfile(anatR1, sprintf('%s_space-ACPC_desc-B1corrected_R1map.nii', sub));
metricPaths.Ratio = fullfile(anatRatio, sprintf('%s_space-ACPC_desc-despiked_Ratiomap.nii', sub));
metricPaths.ICVF = fullfile(dwiNoddi, sprintf('%s_acq-mb_space-ACPC_model-noddi_param-icvf_desc-upsampled1mm_dwimap.nii.gz', sub));
metricPaths.OD = fullfile(dwiNoddi, sprintf('%s_acq-mb_space-ACPC_model-noddi_param-od_desc-upsampled1mm_dwimap.nii.gz', sub));
metricPaths.ISOVF = fullfile(dwiNoddi, sprintf('%s_acq-mb_space-ACPC_model-noddi_param-isovf_desc-upsampled1mm_dwimap.nii.gz', sub));

requiredFileMap = struct();
requiredFileMap.aparc_aseg = labelPath;
requiredFileMap.gm_probseg = probPaths.gm;
requiredFileMap.wm_probseg = probPaths.wm;
requiredFileMap.csf_probseg = probPaths.csf;
requiredFileMap.r1map = metricPaths.R1map;
requiredFileMap.ratiomap = metricPaths.Ratio;
requiredFileMap.icvf = metricPaths.ICVF;
requiredFileMap.od = metricPaths.OD;
requiredFileMap.isovf = metricPaths.ISOVF;

missingFiles = {};
requiredNames = fieldnames(requiredFileMap);
for iReq = 1:numel(requiredNames)
    reqPath = requiredFileMap.(requiredNames{iReq});
    if ~isfile(reqPath)
        missingFiles{end+1,1} = reqPath; %#ok<AGROW>
    end
end

if ~isempty(missingFiles)
    subjData = make_skipped_subject_data(sub, classDefs, metricNames, sprintf('Missing required files (%d)', numel(missingFiles)), missingFiles);
    return;
end

try
    labels = read_nifti(labelPath);
    gm = read_nifti(probPaths.gm);
    wm = read_nifti(probPaths.wm);
    csf = read_nifti(probPaths.csf);
    metrics = struct();
    for i = 1:numel(metricNames)
        metrics.(metricNames{i}) = read_nifti(metricPaths.(metricNames{i}));
    end
catch ME
    subjData = make_skipped_subject_data(sub, classDefs, metricNames, sprintf('Failed to read NIfTI data: %s', ME.message), {});
    return;
end

if ~isequal(size(labels), size(gm), size(wm), size(csf))
    subjData = make_skipped_subject_data(sub, classDefs, metricNames, 'Image size mismatch across segmentation maps', {labelPath, probPaths.gm, probPaths.wm, probPaths.csf});
    return;
end
for i = 1:numel(metricNames)
    if ~isequal(size(labels), size(metrics.(metricNames{i})))
        subjData = make_skipped_subject_data(sub, classDefs, metricNames, sprintf('Metric size mismatch (%s)', metricNames{i}), {labelPath, metricPaths.(metricNames{i})});
        return;
    end
end
summaryRows = table();
pooledByThreshold = struct();
for h = 1:numel(poolThresholds)
    thrKey = threshold_to_key(poolThresholds(h));
    pooledByThreshold.(thrKey) = struct();
    for c = 1:numel(classDefs)
        pooledByThreshold.(thrKey).(classDefs(c).name) = struct();
        for i = 1:numel(metricNames)
            pooledByThreshold.(thrKey).(classDefs(c).name).(metricNames{i}) = [];
        end
    end
end

for t = 1:numel(thresholdGrid)
    thr = thresholdGrid(t);
    masks = build_tissue_class_masks(labels, gm, wm, csf, classDefs, thr, operatingThreshold, useErodedSubcorticalAsegGM, noThresholdC1);

    for c = 1:numel(classDefs)
        className = classDefs(c).name;
        classLabel = classDefs(c).label;
        mask = masks.(className);

        for i = 1:numel(metricNames)
            metricName = metricNames{i};
            vals = metrics.(metricName)(mask);
            vals = vals(isfinite(vals) & vals > 0); % exclude zero (unset/background voxels) and non-finite
            if isempty(vals)
                m = NaN; sd = NaN; med = NaN; n = 0;
            else
                % if metricName == "Ratio"
                %     debugFlag = 1;
                % end
                m = mean(vals, 'omitnan');
                sd = std(vals, 'omitnan');
                med = median(vals, 'omitnan');
                n = numel(vals);
            end

            summaryRows = [summaryRows; table(string(sub), thr, string(className), string(classLabel), string(metricName), n, m, sd, med, 'VariableNames', {'subject','threshold','className','classLabel','metric','n_voxels','mean_value','std_value','median_value'})]; %#ok<AGROW>

            for h = 1:numel(poolThresholds)
                if abs(thr - poolThresholds(h)) < 1e-9 && n > 0
                    thrKey = threshold_to_key(poolThresholds(h));
                    pooledByThreshold.(thrKey).(className).(metricName) = vals(:);
                end
            end
        end
    end
end

subjData = struct();
subjData.summaryTable = summaryRows;
subjData.pooledByThreshold = pooledByThreshold;
subjData.subject = sub;
subjData.status = 'ok';
subjData.skipReason = '';
subjData.missingFiles = {};

end

function subjData = make_skipped_subject_data(sub, classDefs, metricNames, skipReason, missingFiles)

if nargin < 5
    missingFiles = {};
end

pooledByThreshold = struct();
thrKey = threshold_to_key(0.40);
pooledByThreshold.(thrKey) = struct();
for c = 1:numel(classDefs)
    pooledByThreshold.(thrKey).(classDefs(c).name) = struct();
    for m = 1:numel(metricNames)
        pooledByThreshold.(thrKey).(classDefs(c).name).(metricNames{m}) = [];
    end
end

subjData = struct();
subjData.summaryTable = empty_subject_metric_summary_table();
subjData.pooledByThreshold = pooledByThreshold;
subjData.subject = sub;
subjData.status = 'skipped';
subjData.skipReason = char(string(skipReason));
subjData.missingFiles = missingFiles;

end

function T = empty_subject_metric_summary_table()

T = table('Size', [0 9], ...
    'VariableTypes', {'string','double','string','string','string','double','double','double','double'}, ...
    'VariableNames', {'subject','threshold','className','classLabel','metric','n_voxels','mean_value','std_value','median_value'});

end

function masks = build_tissue_class_masks(labels, gm, wm, csf, classDefs, thr, operatingThreshold, useErodedSubcorticalAsegGM, noThresholdC1)

% FS cortical parcellation labels (ctx-lh/ctx-rh)
corticalLabels = labels >= 1000 & labels < 3000;

% Subcortical GM nuclei used for subcortical-GM compartment
subcorticalGMLabels = ismember(labels, [10 11 12 13 17 18 26 28 49 50 51 52 53 54 58 60]);

% Subcortical/deep WM labels, including corpus callosum segments
subcorticalWMLabels = ismember(labels, [2 41 77 78 192 251 252 253 254 255]);

% Combined subcortical domain (GM + WM) for broad exclusions
subcorticalAll = subcorticalGMLabels | subcorticalWMLabels;

% Cerebellar GM/WM labels
cerebellarGM = ismember(labels, [8 47]);
cerebellarWM = ismember(labels, [7 46]);
% Combined cerebellar domain for exclusions
cerebellarAll = cerebellarGM | cerebellarWM;
% Brainstem label (kept out of all compartments for now)
brainstemLabel = labels == 16;
% Ventricular/plexus labels excluded from GM compartment masks
ventricleLabels = ismember(labels, [4 5 14 15 24 31 43 44 63 72]);

% Cortical GM: exclude subcortical GM + all cerebellum + ventricles
excludeForCortical = subcorticalGMLabels | cerebellarAll | ventricleLabels | brainstemLabel;
% Cerebral WM: exclude cerebellum + cortex + subcortical GM
excludeForWhiteMatter = cerebellarAll | corticalLabels | subcorticalGMLabels | brainstemLabel;
% CSF: exclude cortical + subcortical (GM+WM) + cerebellar domains
excludeForCsf = corticalLabels | subcorticalAll | cerebellarAll | brainstemLabel;

masks = struct();
for c = 1:numel(classDefs)
    className = classDefs(c).name;
    switch className
        case 'corticalGM'
            % Thresholded GM with cortical-preserving exclusions
            masks.(className) = (gm >= thr) & ~excludeForCortical;
        case 'subcorticalGM'
            % Default: thresholded GM restricted to subcortical GM labels.
            % Optional thresholded-case alternative: eroded aseg labels.
            % Outside the operating threshold, keep the non-eroded label mask.
            % If this is the unthresholded case, use aseg labels only (no GM prob threshold)
            if abs(thr - noThresholdC1) < 1e-9
                masks.(className) = subcorticalGMLabels;
            elseif useErodedSubcorticalAsegGM && abs(thr - operatingThreshold) < 1e-9
                masks.(className) = build_eroded_subcortical_gm_mask(labels, subcorticalGMLabels);
            else
                masks.(className) = build_non_eroded_subcortical_gm_mask(labels, gm, thr, subcorticalGMLabels);
            end
        case 'whiteMatter'
            % Thresholded WM after removing cortical/cerebellar/subcortical-GM voxels
            masks.(className) = (wm >= thr) & ~excludeForWhiteMatter;
        case 'csf'
            % Thresholded CSF outside cortical, subcortical, and cerebellar domains
            masks.(className) = (csf >= thr) & ~excludeForCsf;
        case 'cerebellarGM'
            % Thresholded GM restricted to cerebellar labels; brainstem is excluded explicitly above
            masks.(className) = (gm >= thr) & cerebellarAll & ~brainstemLabel;
        case 'cerebellarWM'
            % Thresholded WM restricted to cerebellar labels; brainstem is excluded explicitly above
            masks.(className) = (wm >= thr) & cerebellarAll & ~brainstemLabel;
        otherwise
            masks.(className) = false(size(labels));
    end
end

function mask = build_eroded_subcortical_gm_mask(labels, subcorticalGMLabels)

subcorticalIds = unique(labels(subcorticalGMLabels));
subcorticalIds = subcorticalIds(isfinite(subcorticalIds) & subcorticalIds > 0);

mask = false(size(labels));
for i = 1:numel(subcorticalIds)
    roiMask = labels == subcorticalIds(i);
    if ~any(roiMask(:))
        continue;
    end
    boundary = bwperim(roiMask);
    roiMask = roiMask & ~boundary;
    mask = mask | roiMask;
end

end

function mask = build_non_eroded_subcortical_gm_mask(labels, gm, thr, subcorticalGMLabels)

mask = (gm >= thr) & subcorticalGMLabels;
mask = mask & ~isnan(labels);

end

end

function defs = tissue_class_definitions()

defs = struct( ...
    'name', {'corticalGM','subcorticalGM','whiteMatter','csf','cerebellarGM','cerebellarWM'}, ...
    'label', {'Cortical GM','Subcortical GM','Cerebral WM','CSF','Cerebellar GM','Cerebellar WM'});

end

function data = read_nifti(filePath)

if endsWith(filePath, '.gz')
    tmp = gunzip(filePath);
    unzipped = tmp{1};
    c = onCleanup(@() delete_if_exists(unzipped));
    V = spm_vol(unzipped);
    data = spm_read_vols(V);
    clear c
else
    V = spm_vol(filePath);
    data = spm_read_vols(V);
end

end

function delete_if_exists(filePath)
if exist(filePath, 'file')
    delete(filePath);
end
end

% =====================================================================
% Plotting helpers
% =====================================================================
function plot_tissue_histograms(pooledHistValues, metricNames, classNames, classLabels, plotOrder, histDir, histThresholds)

for h = 1:numel(histThresholds)
    thr = histThresholds(h);
    thrKey = threshold_to_key(thr);

    for i = 1:numel(metricNames)
        metricName = metricNames{i};
        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 900]);
        tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>
        for c = 1:numel(plotOrder)
            nexttile(c);
            className = plotOrder{c};
            classIdx = find(strcmp(classNames, className), 1);
            if isempty(classIdx)
                axis off;
                continue;
            end
            vals = pooledHistValues.(thrKey).(className).(metricName);
            if isempty(vals)
                title(classLabels{classIdx}, 'Interpreter', 'none');
                axis off;
                continue;
            end
            histogram(vals, 80, 'Normalization', 'pdf', 'FaceAlpha', 0.75, 'EdgeColor', 'none');
            valsPlot = vals(isfinite(vals) & vals ~= 0);
            xmin = max(0, min(valsPlot));
            xmax = max(valsPlot);
            xlim([xmin xmax]);
            
            title(classLabels{classIdx}, 'Interpreter', 'none');
            xlabel(metricName, 'Interpreter', 'none');
            ylabel('Density');
            grid on;
        end
        sgtitle(sprintf('Tissue distributions | %s | c1>=%.2f', metricName, thr), 'Interpreter', 'none');
        exportgraphics(fig, fullfile(histDir, sprintf('%s_tissue_histograms_threshold_%s.png', lower(metricName), strrep(num2str(thr, '%.2f'), '.', 'p'))), 'Resolution', 220);
        close(fig);
    end
end

end

function plot_tissue_threshold_curves(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, curveDir)

plotOrder = tissue_plot_ordering();
cmap = get_palette_v4();

for i = 1:numel(metricNames)
    metricName = metricNames{i};
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1400 900]);
    tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    for c = 1:numel(plotOrder)
        ax = nexttile;
        className = plotOrder{c};
        classIdx = find(strcmp(classNames, className), 1);
        if isempty(classIdx)
            axis off;
            continue;
        end
        Tm = subjectMetricTable(string(subjectMetricTable.metric) == string(metricName) & string(subjectMetricTable.className) == string(classNames{classIdx}), :);
        if isempty(Tm)
            title(classLabels{classIdx}, 'Interpreter', 'none');
            axis off;
            continue;
        end
        means = arrayfun(@(t) mean(Tm.mean_value(Tm.threshold == t), 'omitnan'), thresholdGrid);
        sds = arrayfun(@(t) std(Tm.mean_value(Tm.threshold == t), 'omitnan'), thresholdGrid);
        ns = arrayfun(@(t) sum(Tm.threshold == t), thresholdGrid);
        ses = sds ./ sqrt(max(ns,1));
        ci = 1.96 .* ses;
        
        color = cmap(mod(c-1, size(cmap,1))+1, :);
        hold(ax, 'on');
        
        % Plot CI ribbon
        x = thresholdGrid;
        fill([x fliplr(x)], [means-ci fliplr(means+ci)], color, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        
        % Plot mean line and points (metric coloring handled in panel plots)
        plot(ax, x, means, 'Color', color, 'LineWidth', 2.2, 'Marker', 'o', 'MarkerSize', 6);
        
        % Do not force y-axis to include zero for mean plots
        set(ax, 'XLim', [min(thresholdGrid)-0.05, max(thresholdGrid)+0.05]);
        set(ax, 'XTick', thresholdGrid);
        xlabel('Threshold');
        ylabel(metricName, 'Interpreter', 'none');
        title(classLabels{classIdx});
        grid(ax, 'on');
        set(ax, 'GridAlpha', 0.3);
        hold(ax, 'off');
    end
    
    sgtitle(sprintf('Tissue threshold curves | %s', metricName), 'Interpreter', 'none');
    exportgraphics(fig, fullfile(curveDir, sprintf('%s_threshold_curves.png', lower(metricName))), 'Resolution', 220);
    close(fig);
end

end

function plot_tissue_derivatives(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, derivDir)

plotOrder = tissue_plot_ordering();
cmap = get_palette_v4();

for i = 1:numel(metricNames)
    metricName = metricNames{i};
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1400 900]);
    tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    for c = 1:numel(plotOrder)
        ax = nexttile;
        className = plotOrder{c};
        classIdx = find(strcmp(classNames, className), 1);
        if isempty(classIdx)
            axis off;
            continue;
        end
        Tm = subjectMetricTable(string(subjectMetricTable.metric) == string(metricName) & string(subjectMetricTable.className) == string(classNames{classIdx}), :);
        if isempty(Tm)
            title(classLabels{classIdx}, 'Interpreter', 'none');
            axis off;
            continue;
        end
        
        means = arrayfun(@(t) mean(Tm.mean_value(Tm.threshold == t), 'omitnan'), thresholdGrid);
        stds = arrayfun(@(t) std(Tm.mean_value(Tm.threshold == t), 'omitnan'), thresholdGrid);
        ns = arrayfun(@(t) sum(Tm.threshold == t), thresholdGrid);
        % standard error per threshold (fallback to std when n==0 handled by max)
        ses = stds ./ sqrt(max(ns,1));
        
        % Compute discrete derivatives at midpoints
        validIdx = ~isnan(means);
        threshValid = thresholdGrid(validIdx);
        meanValid = means(validIdx);
        if numel(threshValid) < 2
            title(classLabels{classIdx});
            continue;
        end
        
        % Derivative at midpoints
        steps = diff(threshValid);
        derivs = diff(meanValid) ./ steps;
        % derivative ribbons removed by request; keep slope only
        seValid = ses(validIdx);
        midpoints = threshValid(1:end-1) + steps / 2;
        
        % Compute spline for smooth curve
        if numel(midpoints) > 2
            splineX = linspace(min(midpoints), max(midpoints), 200);
            splineY = interp1(midpoints, derivs, splineX, 'spline', 'extrap');
        else
            splineX = midpoints;
            splineY = derivs;
        end
        
        color = cmap(mod(c-1, size(cmap,1))+1, :);
        hold(ax, 'on');
        
        % Plot spline (smooth curve)
        plot(ax, splineX, splineY, 'Color', color, 'LineWidth', 2.2, 'LineStyle', '-');
        
        % Plot discrete points
        plot(ax, midpoints, derivs, 'Color', color, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 5.5);
        
        % Add zero line (stippled, gray to simulate transparency)
        plot(ax, xlim(ax), [0 0], 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, 'LineStyle', '--');
        
        set(ax, 'XLim', [min(midpoints)-0.05, max(midpoints)+0.05]);
        set(ax, 'XTick', midpoints);
        xlabel('Threshold (midpoint)');
        ylabel(sprintf('d(%s)/d(threshold)', metricName), 'Interpreter', 'none');
        title(classLabels{classIdx});
        grid(ax, 'on');
        set(ax, 'GridAlpha', 0.3);
        hold(ax, 'off');
    end
    
    sgtitle(sprintf('Tissue derivatives | %s (spline-smoothed, x=midpoints)', metricName), 'Interpreter', 'none');
    exportgraphics(fig, fullfile(derivDir, sprintf('%s_derivatives.png', lower(metricName))), 'Resolution', 220);
    close(fig);
end

end

function plotOrder = tissue_plot_ordering()

plotOrder = {'corticalGM','subcorticalGM','cerebellarGM','whiteMatter','cerebellarWM','csf'};

end

function plot_metric_saturation_comparisons(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, curveDir)

outDir = fullfile(curveDir, 'metric_saturation_comparisons');
mkdir(outDir);

plot_compartment_metric_panel(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, {'R1map','Ratio','ICVF'}, ...
    fullfile(outDir, 'metric_saturation_core_r1_ratio_icvf.png'), 'Compartment saturation curves | core metrics (R1map, Ratio, ICVF)');

plot_compartment_metric_panel(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, metricNames, ...
    fullfile(outDir, 'metric_saturation_all_metrics.png'), 'Compartment saturation curves | all metrics');

end

function plot_metric_saturation_derivatives(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, curveDir)

outDir = fullfile(curveDir, 'metric_saturation_comparisons');
mkdir(outDir);

plot_compartment_metric_panel(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, {'R1map','Ratio','ICVF'}, ...
    fullfile(outDir, 'metric_saturation_core_r1_ratio_icvf_derivative.png'), 'Compartment saturation derivatives | core metrics (R1map, Ratio, ICVF)', true);

plot_compartment_metric_panel(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, metricNames, ...
    fullfile(outDir, 'metric_saturation_all_metrics_derivative.png'), 'Compartment saturation derivatives | all metrics', true);

end

function plot_compartment_metric_panel(subjectMetricTable, thresholdGrid, metricNames, classNames, classLabels, plotOrder, metricSubset, outFile, figureTitle, useDerivative)

if nargin < 10
    useDerivative = false;
end

subset = metricSubset(ismember(metricSubset, metricNames));
if isempty(subset)
    return;
end

fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 900]);
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
% Use a reproducible color palette for metrics (Okabe-Ito-like)
palette = get_palette_v4();
metricColors = palette(mod(0:numel(subset)-1, size(palette,1))+1, :);
% Prepare handles for legend (capture from first tile)
metricHandles = gobjects(numel(subset),1);

for iClass = 1:numel(plotOrder)
    nexttile(iClass);
    className = plotOrder{iClass};
    classIdx = find(strcmp(classNames, className), 1);
    if isempty(classIdx)
        axis off;
        continue;
    end

    hold on;
    hasCurve = false;
    for iMetric = 1:numel(subset)
        metricName = subset{iMetric};
        Tm = subjectMetricTable(string(subjectMetricTable.metric) == string(metricName) & string(subjectMetricTable.className) == string(className), :);
        if isempty(Tm)
            continue;
        end
        means = arrayfun(@(t) mean(Tm.mean_value(Tm.threshold == t), 'omitnan'), thresholdGrid);
        if useDerivative
            means = gradient(means, thresholdGrid);
        end
        if all(~isfinite(means))
            continue;
        end
        h = plot(thresholdGrid, means, '-o', 'LineWidth', 1.8, 'MarkerSize', 4, 'Color', metricColors(iMetric,:));
        if ~isgraphics(metricHandles(iMetric))
            metricHandles(iMetric) = h;
        end
        hasCurve = true;
    end
    hold off;

    if ~hasCurve
        axis off;
        title(classLabels{classIdx}, 'Interpreter', 'none');
        continue;
    end

    xlabel('Probability threshold', 'Interpreter', 'none');
    ylabel('Mean value', 'Interpreter', 'none');
    title(classLabels{classIdx}, 'Interpreter', 'none');
    % For cortical GM (first tile), increase y-tick density so small changes are visible
    if iClass == 1
        ay = gca;
        yl = ylim(ay);
        yt = linspace(yl(1), yl(2), 7);
        set(ay, 'YTick', yt);
    end
    grid on;

    % If derivative plot requested, add dashed zero line inside each tile
    if useDerivative
        ax = gca;
        yl = ylim(ax);
        plot(ax, xlim(ax), [0 0], 'k--', 'LineWidth', 1.2);
        ylim(yl); % keep auto-scaled limits
    end
end

% Create a single legend outside the tiled layout using captured handles
metricHandles = metricHandles(isgraphics(metricHandles));
if ~isempty(metricHandles)
    lg = legend(metricHandles, subset, 'Interpreter', 'none', 'Location', 'eastoutside');
    lg.Box = 'off';
end

sgtitle(figureTitle, 'Interpreter', 'none');
exportgraphics(fig, outFile, 'Resolution', 220);
close(fig);

end

function plot_histogram_threshold_overlay(pooledHistValues, metricNames, classNames, classLabels, plotOrder, histDir, noThresholdC1, operatingThreshold) %#ok<DEFNU>

outDir = fullfile(histDir, 'threshold_overlay');
mkdir(outDir);

thrKeys = {threshold_to_key(noThresholdC1), threshold_to_key(operatingThreshold)};
thrColors = {[0.00 0.4470 0.7410], [0.85 0.25 0.20]};
thrLabels = {sprintf('c1>=%.2f', noThresholdC1), sprintf('c1>=%.2f', operatingThreshold)};
histBinCount = 100;

for i = 1:numel(metricNames)
    metricName = metricNames{i};
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 900]);
    tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    axHandles = gobjects(1, numel(plotOrder));

    for iClass = 1:numel(plotOrder)
        nexttile(iClass);
        className = plotOrder{iClass};
        classIdx = find(strcmp(classNames, className), 1);
        if isempty(classIdx)
            axis off;
            continue;
        end
        axHandles(iClass) = gca;

        valsLow = pooledHistValues.(thrKeys{1}).(className).(metricName);
        valsHigh = pooledHistValues.(thrKeys{2}).(className).(metricName);
        if isempty(valsLow) && isempty(valsHigh)
            title(classLabels{classIdx}, 'Interpreter', 'none');
            axis off;
            continue;
        end

        [sharedEdges, allVals] = shared_hist_edges(valsLow, valsHigh, histBinCount);

        hold on;
        hLeg = [];
        if ~isempty(valsLow)
            if isempty(sharedEdges)
                hHistLow = histogram(valsLow, histBinCount, 'Normalization', 'pdf', 'FaceColor', thrColors{1}, 'FaceAlpha', 1.0, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{1});
            else
                hHistLow = histogram(valsLow, 'BinEdges', sharedEdges, 'Normalization', 'pdf', 'FaceColor', thrColors{1}, 'FaceAlpha', 1.0, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{1});
            end
            hLeg = [hLeg hHistLow]; %#ok<AGROW>
        end
        if ~isempty(valsHigh)
            if isempty(sharedEdges)
                hHistHigh = histogram(valsHigh, histBinCount, 'Normalization', 'pdf', 'FaceColor', thrColors{2}, 'FaceAlpha', 0.50, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{2});
            else
                hHistHigh = histogram(valsHigh, 'BinEdges', sharedEdges, 'Normalization', 'pdf', 'FaceColor', thrColors{2}, 'FaceAlpha', 0.50, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{2});
            end
            hLeg = [hLeg hHistHigh]; %#ok<AGROW>
        end

        if ~isempty(valsHigh)
            mu = mean(valsHigh, 'omitnan');
            med = median(valsHigh, 'omitnan');
            hLeg = [hLeg ...
                xline(mu, ':', 'Color', [1 0 0], 'LineWidth', 1.6, 'DisplayName', [thrLabels{2} ' mean']) ...
                xline(med, '-', 'Color', [1 0 0], 'LineWidth', 1.3, 'DisplayName', [thrLabels{2} ' median'])]; %#ok<AGROW>
        end
        hold off;

        if strcmpi(metricName, 'R1map')
            xlim([0 1.8]);
        else
            xmin = max(0, min(allVals));
            xmax = max(allVals);
            xlim([xmin xmax]);
        end
        title(classLabels{classIdx}, 'Interpreter', 'none');
        xlabel(metricName, 'Interpreter', 'none');
        ylabel('Density');
        box on;
        grid on;
        set(gca, 'GridAlpha', 0.45, 'MinorGridAlpha', 0.22, 'GridColor', [0.65 0.65 0.65], 'LineWidth', 0.9);
        if iClass == 1
            hLeg = hLeg(isgraphics(hLeg));
            if ~isempty(hLeg)
                legend(hLeg, 'Interpreter', 'none', 'Location', 'northeast');
            end
        end
    end

    axHandles = axHandles(isgraphics(axHandles));
    if ~isempty(axHandles)
        maxY = max(arrayfun(@(ax) ax.YLim(2), axHandles));
        for ax = reshape(axHandles, 1, [])
            ylim(ax, [0 maxY]);
        end
    end

    sgtitle(sprintf('Threshold overlay histograms | %s', metricName), 'Interpreter', 'none');
    exportgraphics(fig, fullfile(outDir, sprintf('%s_threshold_overlay_histograms.png', lower(metricName))), 'Resolution', 220);
    close(fig);
end

end

function plot_subject_tissue_overlay_histograms(subjData, subjectId, metricNames, classNames, classLabels, plotOrder, outRoot, noThresholdC1, operatingThreshold)

subDir = fullfile(outRoot, subjectId);
mkdir(subDir);

thrLowKey = threshold_to_key(noThresholdC1);
thrHighKey = threshold_to_key(operatingThreshold);

if ~isfield(subjData, 'pooledByThreshold') || ~isfield(subjData.pooledByThreshold, thrLowKey) || ~isfield(subjData.pooledByThreshold, thrHighKey)
    warning('Subject-level tissue overlay skipped for %s: threshold pools missing.', subjectId);
    return;
end

thrColors = {[0.00 0.4470 0.7410], [0.85 0.25 0.20]};
thrLabels = {sprintf('c1>=%.2f', noThresholdC1), sprintf('c1>=%.2f', operatingThreshold)};
histBinCount = 100;

for i = 1:numel(metricNames)
    metricName = metricNames{i};
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 900]);
    tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    axHandles = gobjects(1, numel(plotOrder));

    for iClass = 1:numel(plotOrder)
        nexttile(iClass);
        className = plotOrder{iClass};
        classIdx = find(strcmp(classNames, className), 1);
        if isempty(classIdx)
            axis off;
            continue;
        end
        axHandles(iClass) = gca;

        valsLow = subjData.pooledByThreshold.(thrLowKey).(className).(metricName);
        valsHigh = subjData.pooledByThreshold.(thrHighKey).(className).(metricName);
        if isempty(valsLow) && isempty(valsHigh)
            title(classLabels{classIdx}, 'Interpreter', 'none');
            axis off;
            continue;
        end

        [sharedEdges, allVals] = shared_hist_edges(valsLow, valsHigh, histBinCount);

        hold on;
        hLeg = [];
        if ~isempty(valsLow)
            if isempty(sharedEdges)
                hHistLow = histogram(valsLow, histBinCount, 'Normalization', 'pdf', 'FaceColor', thrColors{1}, 'FaceAlpha', 1.0, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{1});
            else
                hHistLow = histogram(valsLow, 'BinEdges', sharedEdges, 'Normalization', 'pdf', 'FaceColor', thrColors{1}, 'FaceAlpha', 1.0, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{1});
            end
            hLeg = [hLeg hHistLow]; %#ok<AGROW>
        end
        if ~isempty(valsHigh)
            if isempty(sharedEdges)
                hHistHigh = histogram(valsHigh, histBinCount, 'Normalization', 'pdf', 'FaceColor', thrColors{2}, 'FaceAlpha', 0.50, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{2});
            else
                hHistHigh = histogram(valsHigh, 'BinEdges', sharedEdges, 'Normalization', 'pdf', 'FaceColor', thrColors{2}, 'FaceAlpha', 0.50, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', thrLabels{2});
            end
            hLeg = [hLeg hHistHigh]; %#ok<AGROW>
        end

        if ~isempty(valsHigh)
            mu = mean(valsHigh, 'omitnan');
            med = median(valsHigh, 'omitnan');
            hLeg = [hLeg ...
                xline(mu, ':', 'Color', [1 0 0], 'LineWidth', 1.6, 'DisplayName', [thrLabels{2} ' mean']) ...
                xline(med, '-', 'Color', [1 0 0], 'LineWidth', 1.3, 'DisplayName', [thrLabels{2} ' median'])]; %#ok<AGROW>
        end
        hold off;

        if strcmpi(metricName, 'R1map')
            xlim([0 1.8]);
        elseif ~isempty(allVals)
            xmin = max(0, min(allVals));
            xmax = max(allVals);
            if xmax <= xmin
                xmax = xmin + max(1e-6, abs(xmin) * 0.01);
            end
            xlim([xmin xmax]);
        end

        title(classLabels{classIdx}, 'Interpreter', 'none');
        xlabel(metricName, 'Interpreter', 'none');
        ylabel('Density');
        box on;
        grid on;
        set(gca, 'GridAlpha', 0.45, 'MinorGridAlpha', 0.22, 'GridColor', [0.65 0.65 0.65], 'LineWidth', 0.9);
        if iClass == 1
            hLeg = hLeg(isgraphics(hLeg));
            if ~isempty(hLeg)
                legend(hLeg, 'Interpreter', 'none', 'Location', 'northeast');
            end
        end
    end

    axHandles = axHandles(isgraphics(axHandles));
    if ~isempty(axHandles)
        maxY = max(arrayfun(@(ax) ax.YLim(2), axHandles));
        for ax = reshape(axHandles, 1, [])
            ylim(ax, [0 maxY]);
        end
    end

    sgtitle(sprintf('Subject tissue overlay | %s | %s', subjectId, metricName), 'Interpreter', 'none');
    exportgraphics(fig, fullfile(subDir, sprintf('%s_subject_tissue_overlay_histograms.png', lower(metricName))), 'Resolution', 220);
    close(fig);
end

end

function plot_subject_roi_overlay_histograms(subjectId, bidsDerivFolder, path2QSIprepdir, path2R1mapdir, path2T1T2dir, path2QSIrecondir, metricNames, noThresholdC1, operatingThreshold, outRoot)

anatQsi = fullfile(path2QSIprepdir, subjectId, 'anat');
anatSpm = fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline', subjectId, 'anat');
anatR1 = fullfile(path2R1mapdir, subjectId, 'anat');
anatRatio = fullfile(path2T1T2dir, subjectId, 'anat');
dwiNoddi = fullfile(path2QSIrecondir, subjectId, 'dwi');

labelPath = fullfile(anatQsi, sprintf('%s_space-ACPC_desc-aparc_aseg.nii.gz', subjectId));
c1Path = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-GM_probseg.nii', subjectId));
if ~isfile(labelPath) || ~isfile(c1Path)
    warning('ROI overlay skipped for %s: missing label/c1.', subjectId);
    return;
end

labels = read_nifti(labelPath);
c1 = read_nifti(c1Path);
if isempty(labels) || isempty(c1) || ~isequal(size(labels), size(c1))
    warning('ROI overlay skipped for %s: label/c1 size mismatch.', subjectId);
    return;
end

classLabelSets = roi_label_sets_for_qc(labels);

subDir = fullfile(outRoot, subjectId);
mkdir(subDir);

for i = 1:numel(metricNames)
    metricName = metricNames{i};
    mapPath = metric_path_for_subject_metric(metricName, subjectId, anatR1, anatRatio, dwiNoddi);
    if isempty(mapPath) || ~isfile(mapPath)
        continue;
    end

    map = read_nifti(mapPath);
    if isempty(map) || ~isequal(size(map), size(labels))
        continue;
    end

    classNames = fieldnames(classLabelSets);
    for iClass = 1:numel(classNames)
        className = classNames{iClass};
        labelIds = classLabelSets.(className);
        if isempty(labelIds)
            continue;
        end

        classOutDir = fullfile(subDir, className, lower(metricName));
        mkdir(classOutDir);

        for iLabel = 1:numel(labelIds)
            labelId = labelIds(iLabel);
            labelMask = labels == labelId;
            labelName = fs_label_name_from_id(labelId);

            valsLow = map(labelMask & c1 >= noThresholdC1);
            valsHigh = map(labelMask & c1 >= operatingThreshold);
            valsLow = valsLow(isfinite(valsLow) & valsLow ~= 0);
            valsHigh = valsHigh(isfinite(valsHigh) & valsHigh ~= 0);
            if isempty(valsLow) && isempty(valsHigh)
                continue;
            end

            [sharedEdges, allVals] = shared_hist_edges(valsLow, valsHigh, 161);

            fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1000 550]);
            hold on;
            hLeg = [];
            if ~isempty(valsLow)
                if isempty(sharedEdges)
                    hHistLow = histogram(valsLow, 100, 'Normalization', 'pdf', 'FaceColor', [0.00 0.4470 0.7410], 'FaceAlpha', 1.0, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', sprintf('c1>=%.2f', noThresholdC1));
                else
                    hHistLow = histogram(valsLow, 'BinEdges', sharedEdges, 'Normalization', 'pdf', 'FaceColor', [0.00 0.4470 0.7410], 'FaceAlpha', 1.0, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', sprintf('c1>=%.2f', noThresholdC1));
                end
                hLeg = [hLeg hHistLow]; %#ok<AGROW>
            end
            if ~isempty(valsHigh)
                if isempty(sharedEdges)
                    hHistHigh = histogram(valsHigh, 100, 'Normalization', 'pdf', 'FaceColor', [0.85 0.25 0.20], 'FaceAlpha', 0.50, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', sprintf('c1>=%.2f', operatingThreshold));
                else
                    hHistHigh = histogram(valsHigh, 'BinEdges', sharedEdges, 'Normalization', 'pdf', 'FaceColor', [0.85 0.25 0.20], 'FaceAlpha', 0.50, 'EdgeColor', 'k', 'LineWidth', 0.75, 'DisplayName', sprintf('c1>=%.2f', operatingThreshold));
                end
                hLeg = [hLeg hHistHigh]; %#ok<AGROW>
            end

            lowLabel = sprintf('c1>=%.2f', noThresholdC1);
            highLabel = sprintf('c1>=%.2f', operatingThreshold);
            if ~isempty(valsHigh)
                mu = mean(valsHigh, 'omitnan');
                med = median(valsHigh, 'omitnan');
                hLeg = [hLeg ...
                    xline(mu, ':', 'Color', [1 0 0], 'LineWidth', 1.6, 'DisplayName', [highLabel ' mean']) ...
                    xline(med, '-', 'Color', [1 0 0], 'LineWidth', 1.3, 'DisplayName', [highLabel ' median'])]; %#ok<AGROW>
            end
            hold off;


            if strcmpi(metricName, 'R1map')
                xlim([0 1.8]);
            else
                xmin = max(0, min(allVals));
                xmax = max(allVals);
                xlim([xmin xmax]);
            end


            xlabel(metricName, 'Interpreter', 'none');
            ylabel('Density');
            title(sprintf('%s | %s | %s (%d)', subjectId, className, labelName, labelId), 'Interpreter', 'none');
            hLeg = hLeg(isgraphics(hLeg));
            if ~isempty(hLeg)
                legend(hLeg, 'Interpreter', 'none', 'Location', 'northeast');
            end
            box on;
            grid on;
            set(gca, 'GridAlpha', 0.45, 'MinorGridAlpha', 0.22, 'GridColor', [0.65 0.65 0.65], 'LineWidth', 0.9);

            if strcmpi(metricName, 'R1map')
                ylim([0 max(ylim)]);
            end

            safeLabel = regexprep(labelName, '[^A-Za-z0-9_\-]', '_');
            exportgraphics(fig, fullfile(classOutDir, sprintf('%s_%s_segid%d_overlay_histogram.png', lower(metricName), safeLabel, labelId)), 'Resolution', 220);
            close(fig);

            Tlow = table(valsLow(:), 'VariableNames', {sprintf('%s_%s_segid%d_c1ge_%s', metricName, safeLabel, labelId, strrep(num2str(noThresholdC1, '%.2f'), '.', 'p'))});
            Thigh = table(valsHigh(:), 'VariableNames', {sprintf('%s_%s_segid%d_c1ge_%s', metricName, safeLabel, labelId, strrep(num2str(operatingThreshold, '%.2f'), '.', 'p'))});
            writetable(Tlow, fullfile(classOutDir, sprintf('%s_%s_segid%d_overlay_low.csv', lower(metricName), safeLabel, labelId)));
            writetable(Thigh, fullfile(classOutDir, sprintf('%s_%s_segid%d_overlay_high.csv', lower(metricName), safeLabel, labelId)));
        end
    end
end

end

function labelSets = roi_label_sets_for_qc(labels)

presentLabels = unique(labels(:));

subcorticalGMIds = [10 11 12 13 17 18 26 28 49 50 51 52 53 54 58 60];
subcorticalWMIds = [2 41 77 78 192 251 252 253 254 255];
cerebellarIds = [7 8 46 47];
csfRelatedIds = [4 5 14 15 24 31 43 44 63 72];

labelSets = struct();
labelSets.corticalGM = presentLabels(presentLabels >= 1000 & presentLabels < 3000);
labelSets.subcorticalGM = intersect(presentLabels, subcorticalGMIds(:));
labelSets.whiteMatter = intersect(presentLabels, subcorticalWMIds(:));
labelSets.cerebellar = intersect(presentLabels, cerebellarIds(:));
labelSets.csfRelated = intersect(presentLabels, csfRelatedIds(:));

end

function labelName = fs_label_name_from_id(labelId)

persistent labelMap
if isempty(labelMap)
    labelMap = containers.Map('KeyType', 'double', 'ValueType', 'char');
    lutPath = fullfile(fileparts(mfilename('fullpath')), '..', 'brain_visualiation', 'FreeSurferColorLUT.txt');
    if isfile(lutPath)
        fid = fopen(lutPath, 'r');
        if fid ~= -1
            cleanup = onCleanup(@() fclose(fid));
            while ~feof(fid)
                line = strtrim(fgetl(fid));
                if isempty(line) || startsWith(line, '#')
                    continue;
                end
                parts = strsplit(line);
                if numel(parts) < 2
                    continue;
                end
                id = str2double(parts{1});
                if isnan(id)
                    continue;
                end
                labelMap(id) = strjoin(parts(2:end-3), ' ');
            end
        end
    end
end

if isKey(labelMap, double(labelId))
    labelName = labelMap(double(labelId));
else
    labelName = sprintf('segid%d', labelId);
end

end

function mapPath = metric_path_for_subject_metric(metricName, subjectId, anatR1, anatRatio, dwiNoddi)

switch lower(metricName)
    case 'r1map'
        mapPath = fullfile(anatR1, sprintf('%s_space-ACPC_desc-B1corrected_R1map.nii', subjectId));
    case 'ratio'
        mapPath = fullfile(anatRatio, sprintf('%s_space-ACPC_desc-despiked_Ratiomap.nii', subjectId));
    case 'icvf'
        mapPath = fullfile(dwiNoddi, sprintf('%s_acq-mb_space-ACPC_model-noddi_param-icvf_desc-upsampled1mm_dwimap.nii.gz', subjectId));
    case 'od'
        mapPath = fullfile(dwiNoddi, sprintf('%s_acq-mb_space-ACPC_model-noddi_param-od_desc-upsampled1mm_dwimap.nii.gz', subjectId));
    case 'isovf'
        mapPath = fullfile(dwiNoddi, sprintf('%s_acq-mb_space-ACPC_model-noddi_param-isovf_desc-upsampled1mm_dwimap.nii.gz', subjectId));
    otherwise
        mapPath = '';
end

end

function export_subject_qc_masks(sub, bidsDerivFolder, path2QSIprepdir, classDefs, maskThreshold, useErodedSubcorticalAsegGM, noThresholdC1, qcMaskOutDir)

spmRoot = fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline');
anatSpm = fullfile(spmRoot, sub, 'anat');
anatQsi = fullfile(path2QSIprepdir, sub, 'anat');

labelPath = fullfile(anatQsi, sprintf('%s_space-ACPC_desc-aparc_aseg.nii.gz', sub));
gmPath = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-GM_probseg.nii', sub));
wmPath = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-WM_probseg.nii', sub));
csfPath = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-CSF_probseg.nii', sub));

required = {labelPath, gmPath, wmPath, csfPath};
for i = 1:numel(required)
    if ~isfile(required{i})
        error('Missing QC mask input file: %s', required{i});
    end
end

labels = read_nifti(labelPath);
gm = read_nifti(gmPath);
wm = read_nifti(wmPath);
csf = read_nifti(csfPath);

if ~isequal(size(labels), size(gm), size(wm), size(csf))
    error('Cannot export QC masks for %s: shape mismatch.', sub);
end

    masks = build_tissue_class_masks(labels, gm, wm, csf, classDefs, maskThreshold, maskThreshold, useErodedSubcorticalAsegGM, noThresholdC1);

subDir = fullfile(qcMaskOutDir, sub);
mkdir(subDir);

for c = 1:numel(classDefs)
    className = classDefs(c).name;
    outFile = fullfile(subDir, sprintf('%s_thr%s_mask.nii', className, strrep(num2str(maskThreshold, '%.2f'), '.', 'p')));
    write_binary_mask_nifti(labelPath, outFile, masks.(className));
end

end

function write_binary_mask_nifti(templatePath, outFile, maskData)

if endsWith(templatePath, '.gz')
    tmp = gunzip(templatePath);
    unzipped = tmp{1};
    c = onCleanup(@() delete_if_exists(unzipped));
    V = spm_vol(unzipped);
    clear c
else
    V = spm_vol(templatePath);
end

Vout = V;
Vout.fname = outFile;
Vout.descrip = 'tissue-v2 QC mask';
Vout.dt = [2 0];

spm_write_vol(Vout, uint8(maskData));

end

function [edges, allVals] = shared_hist_edges(valsLow, valsHigh, nBins)
% Compute shared bin edges for overlaid histograms of two distributions.
allVals = [valsLow(:); valsHigh(:)];
allVals = allVals(isfinite(allVals) & allVals > 0);
if numel(allVals) >= 2 && min(allVals) < max(allVals)
    edges = linspace(min(allVals), max(allVals), nBins + 1);
else
    edges = [];
end
end

function key = threshold_to_key(thr)

key = ['thr_' strrep(num2str(thr, '%.2f'), '.', 'p')];

end

% =====================================================================
% Correlation helpers
% =====================================================================
function caseStruct = make_tissue_correlation_case_from_summary(subjectMetricTable, classDefs, metricNames, threshold)

rows = table();
subjRows = subjectMetricTable(subjectMetricTable.threshold == threshold, :);
subjects = unique(string(subjRows.subject), 'stable');
for s = 1:numel(subjects)
    sub = subjects(s);
    subjRow = subjRows(string(subjRows.subject) == sub, :);
    if isempty(subjRow)
        continue;
    end

    for c = 1:numel(classDefs)
        className = classDefs(c).name;
        for m = 1:numel(metricNames)
            metricName = metricNames{m};
            sel = subjRow(string(subjRow.className) == string(className) & string(subjRow.metric) == string(metricName), :);
            if isempty(sel)
                continue;
            end
            rows = [rows; table(sub, string(className), string(metricName), sel.mean_value(1), sel.median_value(1), sel.std_value(1), sel.n_voxels(1), 'VariableNames', {'subject','className','metric','mean_value','median_value','std_value','n_voxels'})]; %#ok<AGROW>
        end
    end
end

if isempty(rows)
    caseStruct = struct('summaryTable', rows, 'corrTables', struct(), 'caseLabel', 'empty');
    return;
end

corrTables = struct();
for c = 1:numel(classDefs)
    className = classDefs(c).name;
    Tclass = rows(string(rows.className) == string(className), :);
    corrTables.(className) = compute_pairwise_correlations(Tclass, metricNames);
end

caseStruct = struct();
caseStruct.summaryTable = rows;
caseStruct.corrTables = corrTables;
caseStruct.caseLabel = sprintf('thr%.2f', threshold);
caseStruct.threshold = threshold;

end


function caseStruct = make_tissue_correlation_case_voxelcount_controlled(baseCase, classDefs, metricNames)

if isempty(baseCase) || ~isfield(baseCase, 'summaryTable') || isempty(baseCase.summaryTable)
    caseStruct = struct('summaryTable', table(), 'corrTables', struct(), 'caseLabel', 'empty');
    return;
end

rows = baseCase.summaryTable;
corrTables = struct();
for c = 1:numel(classDefs)
    className = classDefs(c).name;
    Tclass = rows(string(rows.className) == string(className), :);
    corrTables.(className) = compute_pairwise_correlations_voxelcount_controlled(Tclass, metricNames);
end

caseStruct = struct();
caseStruct.summaryTable = rows;
caseStruct.corrTables = corrTables;
caseStruct.caseLabel = sprintf('%s_voxcountctrl', baseCase.caseLabel);
if isfield(baseCase, 'threshold')
    caseStruct.threshold = baseCase.threshold;
end

end



function C = compute_pairwise_correlations(Tclass, metricNames)

pairs = nchoosek(1:numel(metricNames), 2);
rows = table();
statNames = ["mean", "median"];
valueVars = ["mean_value", "median_value"];
for s = 1:numel(statNames)
    valueVar = valueVars(s);
    statName = statNames(s);

    for i = 1:size(pairs,1)
        m1 = string(metricNames{pairs(i,1)});
        m2 = string(metricNames{pairs(i,2)});
        x = Tclass.(valueVar)(string(Tclass.metric) == m1);
        y = Tclass.(valueVar)(string(Tclass.metric) == m2);
        n = min(numel(x), numel(y));
        x = x(1:n); y = y(1:n);
        good = isfinite(x) & isfinite(y);
        if sum(good) < 3
            r = NaN; p = NaN;
        else
            [r,p] = corr(x(good), y(good), 'type', 'Pearson');
        end
        rows = [rows; table(m1, m2, string(statName), r, p, n, 'VariableNames', {'metric1','metric2','summary_stat','r','p','n'})]; %#ok<AGROW>
    end
end
C = rows;

end


function C = compute_pairwise_correlations_voxelcount_controlled(Tclass, metricNames)

pairs = nchoosek(1:numel(metricNames), 2);
rows = table();
statNames = ["mean", "median"];
valueVars = ["mean_value", "median_value"];
for s = 1:numel(statNames)
    valueVar = char(valueVars(s));
    statName = char(statNames(s));

    for i = 1:size(pairs,1)
        m1 = string(metricNames{pairs(i,1)});
        m2 = string(metricNames{pairs(i,2)});

        sel1 = strcmp(string(Tclass.metric), m1);
        sel2 = strcmp(string(Tclass.metric), m2);
        if ~any(sel1) || ~any(sel2)
            rows = [rows; table(m1, m2, string(statName), NaN, NaN, 0, 'VariableNames', {'metric1','metric2','summary_stat','r','p','n'})]; %#ok<AGROW>
            continue;
        end

        T1 = Tclass(sel1, {'subject', valueVar, 'n_voxels'});
        T2 = Tclass(sel2, {'subject', valueVar, 'n_voxels'});
        T1.Properties.VariableNames = {'subject','x','n1'};
        T2.Properties.VariableNames = {'subject','y','n2'};
        Tjoin = innerjoin(T1, T2, 'Keys', 'subject');

        if isempty(Tjoin)
            rows = [rows; table(m1, m2, string(statName), NaN, NaN, 0, 'VariableNames', {'metric1','metric2','summary_stat','r','p','n'})]; %#ok<AGROW>
            continue;
        end

        z1 = log(Tjoin.n1);
        z2 = log(Tjoin.n2);
        good = isfinite(Tjoin.x) & isfinite(Tjoin.y) & isfinite(z1) & isfinite(z2) & Tjoin.n1 > 0 & Tjoin.n2 > 0;
        x = Tjoin.x(good);
        y = Tjoin.y(good);
        Z = [z1(good), z2(good)];
        n = numel(x);

        if n < 3 || size(unique(Z, 'rows'), 1) < 2 || std(x, 'omitnan') == 0 || std(y, 'omitnan') == 0
            r = NaN; p = NaN;
        else
            [r, p] = partialcorr(x, y, Z, 'Type', 'Pearson', 'Rows', 'complete');
        end

        rows = [rows; table(m1, m2, string(statName), r, p, n, 'VariableNames', {'metric1','metric2','summary_stat','r','p','n'})]; %#ok<AGROW>
    end
end
C = rows;

end


function write_tissue_correlation_outputs(caseStruct, outDir)

mkdir(outDir);
if isempty(caseStruct) || ~isfield(caseStruct, 'corrTables')
    return;
end
classes = fieldnames(caseStruct.corrTables);
for c = 1:numel(classes)
    writetable(caseStruct.corrTables.(classes{c}), fullfile(outDir, sprintf('%s_%s_correlations.csv', caseStruct.caseLabel, classes{c})));
end
writetable(caseStruct.summaryTable, fullfile(outDir, sprintf('%s_summary.csv', caseStruct.caseLabel)));

end

function bootstrap_tissue_correlation_differences(rawCase, thrCase, outDir)

bootOut = fullfile(outDir, 'bootstrap_differences');
mkdir(bootOut);

nBoot = 1000;
summaryRows = table();
classes = fieldnames(thrCase.corrTables);
statNames = ["mean", "median"];
valueVars = ["mean_value", "median_value"];
for c = 1:numel(classes)
    className = classes{c};
    Traw = rawCase.summaryTable(strcmp(string(rawCase.summaryTable.className), string(className)), :);
    Tthr = thrCase.summaryTable(strcmp(string(thrCase.summaryTable.className), string(className)), :);
    metrics = unique(string([thrCase.corrTables.(className).metric1; thrCase.corrTables.(className).metric2]));
    
    pairs = nchoosek(1:numel(metrics), 2);
    for s = 1:numel(statNames)
        valueVar = char(valueVars(s));
        statName = char(statNames(s));

        for i = 1:size(pairs, 1)
            m1 = metrics(pairs(i,1));
            m2 = metrics(pairs(i,2));

            raw_m1 = Traw.(valueVar)(strcmp(string(Traw.metric), m1));
            raw_m2 = Traw.(valueVar)(strcmp(string(Traw.metric), m2));
            thr_m1 = Tthr.(valueVar)(strcmp(string(Tthr.metric), m1));
            thr_m2 = Tthr.(valueVar)(strcmp(string(Tthr.metric), m2));

            keep_all = isfinite(raw_m1) & isfinite(raw_m2) & isfinite(thr_m1) & isfinite(thr_m2);
            raw_m1 = raw_m1(keep_all);
            raw_m2 = raw_m2(keep_all);
            thr_m1 = thr_m1(keep_all);
            thr_m2 = thr_m2(keep_all);
            N = numel(raw_m1);

            if N < 3
                continue;
            end

            boot_rho_raw = nan(nBoot, 1);
            boot_rho_thr = nan(nBoot, 1);
            for b = 1:nBoot
                idx = randi(N, N, 1);
                boot_rho_raw(b) = corr(raw_m1(idx), raw_m2(idx), 'Type', 'Pearson', 'Rows', 'complete');
                boot_rho_thr(b) = corr(thr_m1(idx), thr_m2(idx), 'Type', 'Pearson', 'Rows', 'complete');
            end

            Diff = boot_rho_thr - boot_rho_raw;
            ci = prctile(Diff, [2.5 97.5]);

            [r_raw, ~] = corr(raw_m1, raw_m2, 'Type', 'Pearson', 'Rows', 'complete');
            [r_thr, ~] = corr(thr_m1, thr_m2, 'Type', 'Pearson', 'Rows', 'complete');

            summaryRows = [summaryRows; table(string(className), m1, m2, string(statName), r_raw, r_thr, ci(1), ci(2), N, 'VariableNames', {'className','metric1','metric2','summary_stat','r_raw','r_thr','ci_lower','ci_upper','n_subjects'})]; %#ok<AGROW>
        end
    end
end
writetable(summaryRows, fullfile(bootOut, 'bootstrap_correlation_differences.csv'));

end


function bootstrap_tissue_correlation_differences_voxelcount_controlled(rawCase, thrCase, outDir)

bootOut = fullfile(outDir, 'bootstrap_differences');
mkdir(bootOut);

nBoot = 1000;
summaryRows = table();
classes = fieldnames(thrCase.corrTables);
statNames = ["mean", "median"];
valueVars = ["mean_value", "median_value"];
for c = 1:numel(classes)
    className = classes{c};
    TrawClass = rawCase.summaryTable(strcmp(string(rawCase.summaryTable.className), string(className)), :);
    TthrClass = thrCase.summaryTable(strcmp(string(thrCase.summaryTable.className), string(className)), :);
    metrics = unique(string([thrCase.corrTables.(className).metric1; thrCase.corrTables.(className).metric2]));

    pairs = nchoosek(1:numel(metrics), 2);
    for s = 1:numel(statNames)
        valueVar = char(valueVars(s));
        statName = char(statNames(s));

        for i = 1:size(pairs, 1)
            m1 = metrics(pairs(i,1));
            m2 = metrics(pairs(i,2));

            rawSel1 = strcmp(string(TrawClass.metric), m1);
            rawSel2 = strcmp(string(TrawClass.metric), m2);
            thrSel1 = strcmp(string(TthrClass.metric), m1);
            thrSel2 = strcmp(string(TthrClass.metric), m2);
            if ~any(rawSel1) || ~any(rawSel2) || ~any(thrSel1) || ~any(thrSel2)
                continue;
            end

            Traw1 = TrawClass(rawSel1, {'subject', valueVar, 'n_voxels'});
            Traw2 = TrawClass(rawSel2, {'subject', valueVar, 'n_voxels'});
            Traw1.Properties.VariableNames = {'subject','x_raw','nx_raw'};
            Traw2.Properties.VariableNames = {'subject','y_raw','ny_raw'};
            TrawPair = innerjoin(Traw1, Traw2, 'Keys', 'subject');

            Tthr1 = TthrClass(thrSel1, {'subject', valueVar, 'n_voxels'});
            Tthr2 = TthrClass(thrSel2, {'subject', valueVar, 'n_voxels'});
            Tthr1.Properties.VariableNames = {'subject','x_thr','nx_thr'};
            Tthr2.Properties.VariableNames = {'subject','y_thr','ny_thr'};
            TthrPair = innerjoin(Tthr1, Tthr2, 'Keys', 'subject');
            if isempty(TrawPair) || isempty(TthrPair)
                continue;
            end

            Tjoin = innerjoin(TrawPair, TthrPair, 'Keys', 'subject');
            if isempty(Tjoin)
                continue;
            end

            keep_all = isfinite(Tjoin.x_raw) & isfinite(Tjoin.y_raw) & isfinite(Tjoin.nx_raw) & isfinite(Tjoin.ny_raw) & Tjoin.nx_raw > 0 & Tjoin.ny_raw > 0 & ...
                       isfinite(Tjoin.x_thr) & isfinite(Tjoin.y_thr) & isfinite(Tjoin.nx_thr) & isfinite(Tjoin.ny_thr) & Tjoin.nx_thr > 0 & Tjoin.ny_thr > 0;
            Tjoin = Tjoin(keep_all, :);
            N = height(Tjoin);
            if N < 3
                continue;
            end

            zRaw = [log(Tjoin.nx_raw), log(Tjoin.ny_raw)];
            zThr = [log(Tjoin.nx_thr), log(Tjoin.ny_thr)];

            boot_rho_raw = nan(nBoot, 1);
            boot_rho_thr = nan(nBoot, 1);
            for b = 1:nBoot
                idx = randi(N, N, 1);
                xr = Tjoin.x_raw(idx); yr = Tjoin.y_raw(idx); Zr = zRaw(idx, :);
                xt = Tjoin.x_thr(idx); yt = Tjoin.y_thr(idx); Zt = zThr(idx, :);

                if numel(xr) >= 3 && size(unique(Zr, 'rows'), 1) >= 2 && std(xr, 'omitnan') > 0 && std(yr, 'omitnan') > 0
                    boot_rho_raw(b) = partialcorr(xr, yr, Zr, 'Type', 'Pearson', 'Rows', 'complete');
                end
                if numel(xt) >= 3 && size(unique(Zt, 'rows'), 1) >= 2 && std(xt, 'omitnan') > 0 && std(yt, 'omitnan') > 0
                    boot_rho_thr(b) = partialcorr(xt, yt, Zt, 'Type', 'Pearson', 'Rows', 'complete');
                end
            end

            diffVals = boot_rho_thr - boot_rho_raw;
            diffVals = diffVals(isfinite(diffVals));
            if isempty(diffVals)
                ci = [NaN NaN];
            else
                ci = prctile(diffVals, [2.5 97.5]);
            end

            if size(unique(zRaw, 'rows'), 1) >= 2 && std(Tjoin.x_raw, 'omitnan') > 0 && std(Tjoin.y_raw, 'omitnan') > 0
                r_raw = partialcorr(Tjoin.x_raw, Tjoin.y_raw, zRaw, 'Type', 'Pearson', 'Rows', 'complete');
            else
                r_raw = NaN;
            end
            if size(unique(zThr, 'rows'), 1) >= 2 && std(Tjoin.x_thr, 'omitnan') > 0 && std(Tjoin.y_thr, 'omitnan') > 0
                r_thr = partialcorr(Tjoin.x_thr, Tjoin.y_thr, zThr, 'Type', 'Pearson', 'Rows', 'complete');
            else
                r_thr = NaN;
            end

            summaryRows = [summaryRows; table(string(className), m1, m2, string(statName), r_raw, r_thr, ci(1), ci(2), N, ...
                'VariableNames', {'className','metric1','metric2','summary_stat','r_raw_controlled','r_thr_controlled','ci_lower','ci_upper','n_subjects'})]; %#ok<AGROW>
        end
    end
end

writetable(summaryRows, fullfile(bootOut, 'bootstrap_correlation_differences_voxelcount_controlled.csv'));

end

function plot_tissue_correlation_matrices(caseStruct, outDir)

mkdir(outDir);
if isempty(caseStruct) || ~isfield(caseStruct, 'corrTables')
    return;
end
classes = fieldnames(caseStruct.corrTables);
for c = 1:numel(classes)
    T = caseStruct.corrTables.(classes{c});
    if ismember('summary_stat', T.Properties.VariableNames)
        statList = unique(string(T.summary_stat), 'stable');
    else
        statList = "mean";
        T.summary_stat = repmat("mean", height(T), 1);
    end

    for s = 1:numel(statList)
        statName = statList(s);
        Ts = T(string(T.summary_stat) == statName, :);
        if isempty(Ts)
            continue;
        end

        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 700]);
        vals = nan(numel(unique([Ts.metric1; Ts.metric2])), numel(unique([Ts.metric1; Ts.metric2])));
        mets = unique([Ts.metric1; Ts.metric2], 'stable');
        for i = 1:height(Ts)
            idx1 = find(mets == Ts.metric1(i));
            idx2 = find(mets == Ts.metric2(i));
            vals(idx1, idx2) = Ts.r(i);
            vals(idx2, idx1) = Ts.r(i);
        end
        imagesc(vals, [-1 1]);
        colormap(gca, redblue_colormap(256));
        axis image;
        cbar = colorbar;
        ylabel(cbar, 'correlation coefficient');
        title(sprintf('%s correlation matrix | %s | %s', caseStruct.caseLabel, classes{c}, statName), 'Interpreter', 'none');
        set(gca, 'XTick', 1:numel(mets), 'XTickLabel', mets, 'YTick', 1:numel(mets), 'YTickLabel', mets);

        for i = 1:numel(mets)
            for j = 1:numel(mets)
                if ~isnan(vals(i,j))
                    text(j, i, sprintf('%.2f', vals(i,j)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', 10, 'Color', 'k', 'FontWeight', 'bold');
                end
            end
        end

        exportgraphics(fig, fullfile(outDir, sprintf('%s_%s_%s_corr_matrix.png', caseStruct.caseLabel, classes{c}, lower(char(statName)))), 'Resolution', 220);
        close(fig);
    end
end
end


function plot_tissue_correlation_scatterplots(caseStruct, outDir)

mkdir(outDir);
if isempty(caseStruct) || ~isfield(caseStruct, 'summaryTable') || isempty(caseStruct.summaryTable)
    return;
end

scatterOutDir = fullfile(outDir, 'scatterplots');
mkdir(scatterOutDir);

rows = caseStruct.summaryTable;
classes = unique(string(rows.className), 'stable');
statNames = ["mean", "median"];
valueVars = ["mean_value", "median_value"];

for c = 1:numel(classes)
    className = classes(c);
    Tclass = rows(string(rows.className) == className, :);
    metrics = unique(string(Tclass.metric), 'stable');
    if numel(metrics) < 2
        continue;
    end

    pairs = nchoosek(1:numel(metrics), 2);
    for s = 1:numel(statNames)
        statName = char(statNames(s));
        valueVar = char(valueVars(s));

        for i = 1:size(pairs, 1)
            m1 = metrics(pairs(i,1));
            m2 = metrics(pairs(i,2));

            sel1 = string(Tclass.metric) == m1;
            sel2 = string(Tclass.metric) == m2;
            T1 = Tclass(sel1, {'subject', valueVar});
            T2 = Tclass(sel2, {'subject', valueVar});
            T1.Properties.VariableNames = {'subject','x'};
            T2.Properties.VariableNames = {'subject','y'};

            Tpair = innerjoin(T1, T2, 'Keys', 'subject');
            if isempty(Tpair)
                continue;
            end

            keep = isfinite(Tpair.x) & isfinite(Tpair.y);
            x = Tpair.x(keep);
            y = Tpair.y(keep);
            n = numel(x);
            if n == 0
                continue;
            end

            r = NaN;
            p = NaN;
            if n >= 3
                [r, p] = corr(x, y, 'Type', 'Pearson', 'Rows', 'complete');
            end

            fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 680 580]);
            scatter(x, y, 28, 'MarkerFaceColor', [0.22 0.39 0.74], 'MarkerEdgeColor', [0.1 0.1 0.1], 'MarkerFaceAlpha', 0.75);
            hold on;
            if n >= 2 && std(x, 'omitnan') > 0
                P = polyfit(x, y, 1);
                xline = linspace(min(x), max(x), 150);
                yline = polyval(P, xline);
                plot(xline, yline, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.8);
            end
            grid on;
            box on;
            xlabel(char(m1), 'Interpreter', 'none');
            ylabel(char(m2), 'Interpreter', 'none');
            title(sprintf('%s | %s | %s vs %s (%s)', caseStruct.caseLabel, char(className), char(m1), char(m2), lower(statName)), 'Interpreter', 'none');

            if isfinite(r)
                txt = sprintf('r = %.3f\\np = %.3g\\nn = %d', r, p, n);
            else
                txt = sprintf('r = NaN\\np = NaN\\nn = %d', n);
            end
            text(0.03, 0.97, txt, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
                'FontSize', 10, 'BackgroundColor', [1 1 1], 'EdgeColor', [0.8 0.8 0.8], 'Margin', 4);

            outName = sprintf('%s_%s_%s_%s_vs_%s_scatter.png', caseStruct.caseLabel, char(className), lower(statName), char(m1), char(m2));
            exportgraphics(fig, fullfile(scatterOutDir, outName), 'Resolution', 220);
            close(fig);
        end
    end
end

end


function cmap = redblue_colormap(n)
% RED-BLUE DIVERGING COLORMAP centered at white
% Blue for negative values, Red for positive values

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

function cmap = get_palette_v4()
% Viridis perceptually-uniform palette (5-6 colors)
% Using viridis-like hex: "#440154", "#3b528b", "#21918c", "#5ec962", "#fde725", add one mid
cmap = [
    0.27051 0.004874 0.329415;  % #440154
    0.20803 0.16603 0.529983;   % #3b528b (approx)
    0.127568 0.566949 0.550556;  % #21918c (approx)
    0.350091 0.70461 0.396464;   % #5ec962 (approx)
    0.993248 0.906157 0.143936;  % #fde725 (approx)
    0.4700 0.2600 0.5600        % additional mid tone
];
end

function export_tissue_metric_tables(subjectMetricTable, metricNames, classNames, thresholdGrid, tableDir)
% Export mean/std/n values per threshold for each tissue class and metric
% Format suitable for loading into R

for c = 1:numel(classNames)
    className = classNames{c};
    classTable = subjectMetricTable(strcmp(subjectMetricTable.className, className), :);
    
    for m = 1:numel(metricNames)
        metricName = metricNames{m};
        metricData = classTable(strcmp(classTable.metric, metricName), :);
        
        if isempty(metricData)
            continue;
        end
        
        % Build output table: rows = ["mean", "std", "n"], columns = thresholds
        outTable = table();
        
        for t = 1:numel(thresholdGrid)
            thr = thresholdGrid(t);
            thrData = metricData(abs(metricData.threshold - thr) < 1e-6, :);
            
            if isempty(thrData)
                meanVal = NaN;
                stdVal = NaN;
                nVal = 0;
            else
                meanVal = nanmean(thrData.mean_value);
                % Compute std of subject means (not mean of per-subject stds)
                % for correct 95% CI: std / sqrt(n)
                stdVal = nanstd(thrData.mean_value);
                nVal = sum(~isnan(thrData.n_voxels));
            end
            
            colName = sprintf('thr_%s', strrep(num2str(thr, '%.2f'), '.', 'p'));
            if t == 1
                outTable.statistic = {'mean'; 'std'; 'n_subjects'};
            end
            outTable.(colName) = [meanVal; stdVal; double(nVal)];
        end
        
        % Export to CSV
        outFile = fullfile(tableDir, sprintf('%s_%s_by_threshold.csv', className, metricName));
        writetable(outTable, outFile);
    end
end

fprintf('[tissue-analysis] Metric tables exported to %s\n', tableDir);

end
