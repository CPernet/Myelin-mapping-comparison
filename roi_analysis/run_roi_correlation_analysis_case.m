function out = run_roi_correlation_analysis_case(roiTablepath, caseRoot, bidsNODDIfile, runQC, metricOrderRoiOrdering, qcCollapseHemispheres)
%RUN_ROI_CORRELATION_ANALYSIS_CASE
% Run first-order/covariance analysis from an existing ROI table.
%
% This function is intentionally decoupled from extraction so that
% correlation/covariance analysis can be rerun quickly after code tweaks.

if nargin < 3 || isempty(bidsNODDIfile)
    error('bidsNODDIfile is required.');
end

if nargin < 4 || isempty(runQC)
    runQC = false;
end

if nargin < 5 || isempty(metricOrderRoiOrdering)
    metricOrderRoiOrdering = 'stable';
end

if nargin < 6 || isempty(qcCollapseHemispheres)
    qcCollapseHemispheres = false;
end

if nargin < 2 || isempty(caseRoot)
    caseRoot = fileparts(roiTablepath);
end

if ~isfile(roiTablepath)
    error('ROI table does not exist: %s', roiTablepath);
end

firstOrderRawDir = fullfile(caseRoot, 'first_order', 'raw');
qcDir = fullfile(caseRoot, 'QC');
subjectInfoDir = fullfile(caseRoot, 'subject_info');
covarianceRoot = fullfile(caseRoot, 'covariance');
covarianceRawDir = fullfile(covarianceRoot, 'raw');
covarianceResidualDir = fullfile(covarianceRoot, 'residuals');
covarianceSubcorticalRoot = fullfile(caseRoot, 'covariance_subcortical');
covarianceSubcorticalRawDir = fullfile(covarianceSubcorticalRoot, 'raw');
covarianceSubcorticalResidualDir = fullfile(covarianceSubcorticalRoot, 'residuals');
firstOrderResidualDir = fullfile(caseRoot, 'first_order', 'residuals');

dirsToCreate = {firstOrderRawDir, qcDir, subjectInfoDir, covarianceRawDir, covarianceResidualDir, covarianceSubcorticalRawDir, covarianceSubcorticalResidualDir, firstOrderResidualDir};
for i = 1:numel(dirsToCreate)
    mkdir(dirsToCreate{i});
end

roiOrders = get_sagittal_roi_orders();

outFileFirstOrder = first_order_correlations_from_roi_table_v2(roiTablepath, firstOrderRawDir);
plot_first_order_cortical_correlations(outFileFirstOrder, firstOrderRawDir);
if runQC
    qc_out = qc_problematic_rois(roiTablepath, qcDir, {'entorhinal','parahippocampal','transversetemporal','pericalcarine','middletemporal'}, ...
        'collapseHemispheres', qcCollapseHemispheres); %#ok<NASGU>
end

mergedFile = fullfile(subjectInfoDir, 'all_subjects_roi_values_with_subjectinfo.csv');
regressionFile = add_subject_info_to_roi_table(roiTablepath, bidsNODDIfile, mergedFile);
T = readtable(regressionFile);

ctxROInames = unique(T.roi(contains(T.roi, {'ctx-lh','ctx-rh'})));
T.r1_residual    = NaN(size(T,1),1);
T.ratio_residual = NaN(size(T,1),1);
T.icvf_residual  = NaN(size(T,1),1);

metricPrefixes = {'r1','ratio','icvf'};
metricResidualFields = {'r1_residual','ratio_residual','icvf_residual'};
metricDisplayLabels = {'R1','Ratio','ICVF'};
betaFieldNames = {'intercept','age','gender','tiv','curvature','thickness'};
coefNamesForFdr = {'age','gender','tiv','curvature','thickness'};

summaryTemplate = struct();
summaryTemplate.roi = "";
summaryTemplate.segid = NaN;
summaryTemplate.hemi = "";
summaryTemplate.roi_class = "";
for m = 1:numel(metricPrefixes)
    prefix = metricPrefixes{m};
    summaryTemplate.([prefix '_r2']) = NaN;
    for b = 1:numel(betaFieldNames)
        summaryTemplate.([prefix '_beta_' betaFieldNames{b}]) = NaN;
    end
    for c = 1:numel(coefNamesForFdr)
        coefName = coefNamesForFdr{c};
        summaryTemplate.([prefix '_t_' coefName]) = NaN;
        summaryTemplate.([prefix '_p_' coefName]) = NaN;
        summaryTemplate.([prefix '_p_fdr_' coefName]) = NaN;
    end
end

roiCovariateSummary = repmat(summaryTemplate, numel(ctxROInames), 1);
fdrRawPValues = struct();
for m = 1:numel(metricPrefixes)
    prefix = metricPrefixes{m};
    for c = 1:numel(coefNamesForFdr)
        coefName = coefNamesForFdr{c};
        fdrRawPValues.(prefix).(coefName) = NaN(numel(ctxROInames), 1);
    end
end

for roiIDX = 1:numel(ctxROInames)
    roi = ctxROInames(roiIDX);
    roiName = string(roi);
    roiMask = contains(T.roi, roi);
    roiFirstIdx = find(roiMask, 1, 'first');

    roiCovariateSummary(roiIDX).roi = roiName;
    roiCovariateSummary(roiIDX).segid = T.segid(roiFirstIdx);
    roiCovariateSummary(roiIDX).hemi = string(T.hemi{roiFirstIdx});
    roiCovariateSummary(roiIDX).roi_class = string(T.roi_class{roiFirstIdx});

    [R1_parcel1,Ratio_parcel1,ICVF_parcel1,age, gender, TIV, curvature, thickness] = extract_covariate_data(T, roi);
    metricResponses = {R1_parcel1, Ratio_parcel1, ICVF_parcel1};

    for m = 1:numel(metricPrefixes)
        prefix = metricPrefixes{m};
        response = metricResponses{m};

        keep = isfinite(response) & isfinite(age) & isfinite(gender) & isfinite(TIV) & isfinite(curvature) & isfinite(thickness);
        if ~any(keep)
            warning('No finite observations available for ROI %s metric %s.', roiName, metricDisplayLabels{m});
            continue;
        end

        Tfit = table( ...
            response(keep), age(keep), gender(keep), TIV(keep), curvature(keep), thickness(keep), ...
            'VariableNames', {'response','age','gender','TIV','curvature','thickness'});

        mdl = fitlm(Tfit, 'response ~ age + gender + TIV + curvature + thickness');
        resid = mdl.Residuals.Raw;

        summaryRow = roiCovariateSummary(roiIDX);
        summaryRow.([prefix '_r2']) = mdl.Rsquared.Ordinary;

        coeffTable = mdl.Coefficients;
        summaryRow.([prefix '_beta_intercept']) = coeffTable.Estimate(strcmp(coeffTable.Properties.RowNames, '(Intercept)'));
        summaryRow.([prefix '_beta_age']) = coeffTable.Estimate(strcmp(coeffTable.Properties.RowNames, 'age'));
        summaryRow.([prefix '_beta_gender']) = coeffTable.Estimate(strcmp(coeffTable.Properties.RowNames, 'gender'));
        summaryRow.([prefix '_beta_tiv']) = coeffTable.Estimate(strcmp(coeffTable.Properties.RowNames, 'TIV'));
        summaryRow.([prefix '_beta_curvature']) = coeffTable.Estimate(strcmp(coeffTable.Properties.RowNames, 'curvature'));
        summaryRow.([prefix '_beta_thickness']) = coeffTable.Estimate(strcmp(coeffTable.Properties.RowNames, 'thickness'));

        summaryRow.([prefix '_t_age']) = coeffTable.tStat(strcmp(coeffTable.Properties.RowNames, 'age'));
        summaryRow.([prefix '_t_gender']) = coeffTable.tStat(strcmp(coeffTable.Properties.RowNames, 'gender'));
        summaryRow.([prefix '_t_tiv']) = coeffTable.tStat(strcmp(coeffTable.Properties.RowNames, 'TIV'));
        summaryRow.([prefix '_t_curvature']) = coeffTable.tStat(strcmp(coeffTable.Properties.RowNames, 'curvature'));
        summaryRow.([prefix '_t_thickness']) = coeffTable.tStat(strcmp(coeffTable.Properties.RowNames, 'thickness'));

        pAge = coeffTable.pValue(strcmp(coeffTable.Properties.RowNames, 'age'));
        pGender = coeffTable.pValue(strcmp(coeffTable.Properties.RowNames, 'gender'));
        pTIV = coeffTable.pValue(strcmp(coeffTable.Properties.RowNames, 'TIV'));
        pCurvature = coeffTable.pValue(strcmp(coeffTable.Properties.RowNames, 'curvature'));
        pThickness = coeffTable.pValue(strcmp(coeffTable.Properties.RowNames, 'thickness'));

        summaryRow.([prefix '_p_age']) = pAge;
        summaryRow.([prefix '_p_gender']) = pGender;
        summaryRow.([prefix '_p_tiv']) = pTIV;
        summaryRow.([prefix '_p_curvature']) = pCurvature;
        summaryRow.([prefix '_p_thickness']) = pThickness;

        fdrRawPValues.(prefix).age(roiIDX) = pAge;
        fdrRawPValues.(prefix).gender(roiIDX) = pGender;
        fdrRawPValues.(prefix).tiv(roiIDX) = pTIV;
        fdrRawPValues.(prefix).curvature(roiIDX) = pCurvature;
        fdrRawPValues.(prefix).thickness(roiIDX) = pThickness;

        roiCovariateSummary(roiIDX) = summaryRow;

        tmp = NaN(sum(roiMask), 1);
        tmp(keep) = resid;
        T.(metricResidualFields{m})(roiMask) = tmp;
    end
end

% -------------------------------------------------------------------------
% Subcortical residualization: regress out only age, gender, TIV
% -------------------------------------------------------------------------
subROInames = unique(T.roi(strcmpi(string(T.roi_class),'subcortical')));
for sIdx = 1:numel(subROInames)
    roi = subROInames(sIdx);
    roiMask = contains(T.roi, roi);

    [R1_parcel1,Ratio_parcel1,ICVF_parcel1,age, gender, TIV, curvature, thickness] = extract_covariate_data(T, roi);
    metricResponsesSub = {R1_parcel1, Ratio_parcel1, ICVF_parcel1};

    for m = 1:numel(metricPrefixes)
        response = metricResponsesSub{m};

        keep = isfinite(response) & isfinite(age) & isfinite(gender) & isfinite(TIV);
        if ~any(keep)
            continue;
        end

        Tfit = table(response(keep), age(keep), gender(keep), TIV(keep), 'VariableNames', {'response','age','gender','TIV'});
        mdl = fitlm(Tfit, 'response ~ age + gender + TIV');
        resid = mdl.Residuals.Raw;

        tmp = NaN(sum(roiMask), 1);
        tmp(keep) = resid;
        T.(metricResidualFields{m})(roiMask) = tmp;
    end
end

for m = 1:numel(metricPrefixes)
    prefix = metricPrefixes{m};
    for c = 1:numel(coefNamesForFdr)
        coefName = coefNamesForFdr{c};
        roiCovariateSummary = assign_fdr_column(roiCovariateSummary, prefix, coefName, fdr_bh(fdrRawPValues.(prefix).(coefName)));
    end
end

roiTablepathResiduals = fullfile(caseRoot, 'all_subjects_roi_values_with_residuals.csv');
writetable(T, roiTablepathResiduals);

roiCovariateSummaryFile = fullfile(subjectInfoDir, 'roi_covariate_model_summary.csv');
roiCovariateSummaryTable = struct2table(roiCovariateSummary);
writetable(roiCovariateSummaryTable, roiCovariateSummaryFile);

outFileFirstOrderResiduals = first_order_correlations_from_roi_table_residuals(roiTablepathResiduals, firstOrderResidualDir);
plot_first_order_cortical_correlations_residuals(outFileFirstOrderResiduals, firstOrderResidualDir);

cfgCov = struct();
cfgCov.inFile = roiTablepath;
cfgCov.outDir = covarianceRoot;
cfgCov.analysisTag = 'raw';
cfgCov.metricVars = {'r1_median','ratio_median','icvf_median'};
cfgCov.metricDisplayLabels = {'R1','Ratio','ICVF'};
cfgCov.minSubjectsPerCell = 5;
cfgCov.roiClassFilter = "cortical";
cfgCov.collapseHemispheres = false;
cfgCov.roiBaseOrder = roiOrders.cortical;
cfgCov.metricOrderTickLabelMode = 'roiName';
cfgCov.metricOrderRoiOrdering = metricOrderRoiOrdering;
cfgCov.saveTables = true;
cfgCov.savePlots = true;
cfgCov.saveMat = true;
    cfgCov.colorLimitsMode = 'fixed';
    cfgCov.fixedColorLimits = [-1 1];
outStruct = build_cortical_covariance_matrices_from_table(cfgCov); %#ok<NASGU>

[rawMetricRFile, rawMetricNFile] = find_metric_order_matrix_files(outStruct.outputDirs.tables93);
rawSameRoiDir = fullfile(covarianceRawDir, 'same_roi_summary');
sameRoiRaw = summarize_same_roi_metric_order_matrix(rawMetricRFile, rawMetricNFile, rawSameRoiDir, {'R1','Ratio','ICVF'});

cfgCovResidual = struct();
cfgCovResidual.inFile = roiTablepathResiduals;
cfgCovResidual.outDir = covarianceRoot;
cfgCovResidual.analysisTag = 'residuals';
cfgCovResidual.metricVars = {'r1_residual','ratio_residual','icvf_residual'};
cfgCovResidual.metricDisplayLabels = {'R1','Ratio','ICVF'};
cfgCovResidual.minSubjectsPerCell = 5;
cfgCovResidual.roiClassFilter = "cortical";
cfgCovResidual.collapseHemispheres = false;
cfgCovResidual.roiBaseOrder = roiOrders.cortical;
cfgCovResidual.metricOrderTickLabelMode = 'roiName';
cfgCovResidual.metricOrderRoiOrdering = metricOrderRoiOrdering;
cfgCovResidual.saveTables = true;
cfgCovResidual.savePlots = true;
cfgCovResidual.saveMat = true;
    cfgCovResidual.colorLimitsMode = 'fixed';
    cfgCovResidual.fixedColorLimits = [-1 1];
outStructResidual = build_cortical_covariance_matrices_from_table(cfgCovResidual); %#ok<NASGU>

[resMetricRFile, resMetricNFile] = find_metric_order_matrix_files(outStructResidual.outputDirs.tables93);
residualSameRoiDir = fullfile(covarianceResidualDir, 'same_roi_summary');
sameRoiResidual = summarize_same_roi_metric_order_matrix(resMetricRFile, resMetricNFile, residualSameRoiDir, {'R1','Ratio','ICVF'});

% Subcortical covariance matrices (kept labels only)
Tsubcortical = filter_kept_subcortical_rows(T);
if isempty(Tsubcortical)
    warning('No kept subcortical rows available for subcortical covariance matrices in %s.', caseRoot);
else
    cfgCovSubcortical = struct();
    cfgCovSubcortical.inTable = Tsubcortical;
    cfgCovSubcortical.outDir = covarianceSubcorticalRoot;
    cfgCovSubcortical.analysisTag = 'raw';
    cfgCovSubcortical.metricVars = {'r1_median','ratio_median','icvf_median'};
    cfgCovSubcortical.metricDisplayLabels = {'R1','Ratio','ICVF'};
    cfgCovSubcortical.minSubjectsPerCell = 5;
    cfgCovSubcortical.roiClassFilter = "subcortical";
    cfgCovSubcortical.collapseHemispheres = false;
    cfgCovSubcortical.roiBaseOrder = roiOrders.subcortical;
    cfgCovSubcortical.metricOrderTickLabelMode = 'roiName';
    cfgCovSubcortical.metricOrderRoiOrdering = metricOrderRoiOrdering;
    cfgCovSubcortical.saveTables = true;
    cfgCovSubcortical.savePlots = true;
    cfgCovSubcortical.saveMat = true;
    cfgCovSubcortical.colorLimitsMode = 'fixed';
    cfgCovSubcortical.fixedColorLimits = [-1 1];
    outStructSubcortical = build_cortical_covariance_matrices_from_table(cfgCovSubcortical); %#ok<NASGU>

    [subMetricRFile, subMetricNFile] = find_metric_order_matrix_files(outStructSubcortical.outputDirs.tables93);
    subSameRoiRawDir = fullfile(covarianceSubcorticalRawDir, 'same_roi_summary');
    sameRoiSubcorticalRaw = summarize_same_roi_metric_order_matrix(subMetricRFile, subMetricNFile, subSameRoiRawDir, {'R1','Ratio','ICVF'});

    cfgCovSubcorticalResidual = struct();
    cfgCovSubcorticalResidual.inTable = Tsubcortical;
    cfgCovSubcorticalResidual.outDir = covarianceSubcorticalRoot;
    cfgCovSubcorticalResidual.analysisTag = 'residuals';
    cfgCovSubcorticalResidual.metricVars = {'r1_residual','ratio_residual','icvf_residual'};
    cfgCovSubcorticalResidual.metricDisplayLabels = {'R1','Ratio','ICVF'};
    cfgCovSubcorticalResidual.minSubjectsPerCell = 5;
    cfgCovSubcorticalResidual.roiClassFilter = "subcortical";
    cfgCovSubcorticalResidual.collapseHemispheres = false;
    cfgCovSubcorticalResidual.roiBaseOrder = roiOrders.subcortical;
    cfgCovSubcorticalResidual.metricOrderTickLabelMode = 'roiName';
    cfgCovSubcorticalResidual.metricOrderRoiOrdering = metricOrderRoiOrdering;
    cfgCovSubcorticalResidual.saveTables = true;
    cfgCovSubcorticalResidual.savePlots = true;
    cfgCovSubcorticalResidual.saveMat = true;
    cfgCovSubcorticalResidual.colorLimitsMode = 'fixed';
    cfgCovSubcorticalResidual.fixedColorLimits = [-1 1];
    outStructSubcorticalResidual = build_cortical_covariance_matrices_from_table(cfgCovSubcorticalResidual); %#ok<NASGU>

    [subResMetricRFile, subResMetricNFile] = find_metric_order_matrix_files(outStructSubcorticalResidual.outputDirs.tables93);
    subSameRoiResidualDir = fullfile(covarianceSubcorticalResidualDir, 'same_roi_summary');
    sameRoiSubcorticalResidual = summarize_same_roi_metric_order_matrix(subResMetricRFile, subResMetricNFile, subSameRoiResidualDir, {'R1','Ratio','ICVF'});
end

out = struct();
out.caseRoot = caseRoot;
out.roiTablepath = roiTablepath;
out.roiTableWithSubjectInfo = regressionFile;
out.roiTablepathResiduals = roiTablepathResiduals;
out.roiCovariateSummaryFile = roiCovariateSummaryFile;
out.firstOrderRawDir = firstOrderRawDir;
out.firstOrderResidualDir = firstOrderResidualDir;
out.qcDir = qcDir;
out.runQC = runQC;
out.metricOrderRoiOrdering = metricOrderRoiOrdering;
out.qcCollapseHemispheres = qcCollapseHemispheres;
out.subjectInfoDir = subjectInfoDir;
out.covarianceRawDir = covarianceRawDir;
out.covarianceResidualDir = covarianceResidualDir;
out.covarianceSubcorticalRawDir = covarianceSubcorticalRawDir;
out.covarianceSubcorticalResidualDir = covarianceSubcorticalResidualDir;
out.sameRoiSubcorticalRaw = sameRoiSubcorticalRaw;
out.sameRoiSubcorticalResidual = sameRoiSubcorticalResidual;
out.sameRoiRaw = sameRoiRaw;
out.sameRoiResidual = sameRoiResidual;

end

function T = assign_fdr_column(T, prefix, coefName, qValues)

fieldName = [prefix '_p_fdr_' coefName];
for i = 1:numel(T)
    T(i).(fieldName) = qValues(i);
end

end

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

function [rFile, nFile] = find_metric_order_matrix_files(tablesDir)

rList = dir(fullfile(tablesDir, 'covariance_*_metricOrder_r.csv'));
nList = dir(fullfile(tablesDir, 'covariance_*_metricOrder_n.csv'));

if isempty(rList)
    error('Could not find metric-order correlation matrix in %s', tablesDir);
end

if isempty(nList)
    error('Could not find metric-order N matrix in %s', tablesDir);
end

rFile = fullfile(rList(1).folder, rList(1).name);
nFile = fullfile(nList(1).folder, nList(1).name);

end

function Tsub = filter_kept_subcortical_rows(T)

if isempty(T)
    Tsub = T;
    return;
end

isSubcortical = strcmpi(string(T.roi_class), "subcortical");
Ts = T(isSubcortical, :);

if isempty(Ts)
    Tsub = Ts;
    return;
end

roiLower = lower(string(Ts.roi));
segidVals = double(Ts.segid);

excludeByName = contains(roiLower, "ventricle") | ...
                contains(roiLower, "inf-lat-vent") | ...
                contains(roiLower, "lat-vent") | ...
                contains(roiLower, "3rd-vent") | ...
                contains(roiLower, "4th-vent") | ...
                contains(roiLower, "5th-vent") | ...
                contains(roiLower, "cerebell") | ...
                contains(roiLower, "choroid") | ...
                contains(roiLower, "csf") | ...
                contains(roiLower, "brain") | ...
                startsWith(roiLower, "cc_") | ...
                startsWith(roiLower, "cc-") | ...
                contains(roiLower, "corpus callosum") | ...
                contains(roiLower, "corpuscallosum");

excludeSegIDs = [4, 5, 14, 15, 16, 24, 31, 43, 44, 63, 77, 251, 252, 253, 254, 255];
excludeBySegID = ismember(segidVals, excludeSegIDs);

keepMask = ~(excludeByName | excludeBySegID);
Tsub = Ts(keepMask, :);

end
