function out = run_roi_correlation_analysis_case_LOO_subcortical(roiTablepath, caseRoot, bidsNODDIfile, runQC, metricOrderRoiOrdering, qcCollapseHemispheres)
%RUN_ROI_CORRELATION_ANALYSIS_CASE_LOO_SUBCORTICAL
% Run the standard ROI correlation analysis and add a leave-one-covariate-out
% model comparison table for the subcortical ROI regression.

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

out = run_roi_correlation_analysis_case(roiTablepath, caseRoot, bidsNODDIfile, runQC, metricOrderRoiOrdering, qcCollapseHemispheres);

if ~isfield(out, 'roiTableWithSubjectInfo') || ~isfile(out.roiTableWithSubjectInfo)
    error('Could not find subject-info ROI table for subcortical LOO analysis.');
end

T = readtable(out.roiTableWithSubjectInfo);
subcorticalGMList = matrix_subcortical_gm_roi_names();
T = T(ismember(string(T.roi), subcorticalGMList), :);

if isempty(T)
    error('No subcortical rows found for LOO analysis.');
end

subROInames = unique(T.roi, 'stable');
metrics = struct( ...
    'prefix', {'r1','ratio','icvf'}, ...
    'displayLabel', {'R1','Ratio','ICVF'});
covariates = {'age','gender','TIV'};

rowCount = numel(subROInames) * numel(metrics) * numel(covariates);
looRows = repmat(struct( ...
    'roi', "", ...
    'segid', NaN, ...
    'hemi', "", ...
    'roi_class', "", ...
    'metric', "", ...
    'left_out_covariate', "", ...
    'full_r2', NaN, ...
    'reduced_r2', NaN, ...
    'delta_r2', NaN, ...
    'full_beta', NaN, ...
    'full_t', NaN, ...
    'full_p', NaN, ...
    'std_full_r2', NaN, ...
    'std_full_beta', NaN, ...
    'std_full_t', NaN, ...
    'std_full_p', NaN, ...
    'full_p_fdr', NaN), rowCount, 1);

rowIDX = 0;
for roiIDX = 1:numel(subROInames)
    roi = subROInames(roiIDX);
    roiMask = strcmpi(string(T.roi), string(roi));
    roiFirstIdx = find(roiMask, 1, 'first');

    roiName = string(roi);
    roiSegid = T.segid(roiFirstIdx);
    roiHemi = string(T.hemi{roiFirstIdx});
    roiClass = string(T.roi_class{roiFirstIdx});

    [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV] = extract_subcortical_covariate_data(T, roi);
    metricResponses = {R1_parcel1, Ratio_parcel1, ICVF_parcel1};

    for m = 1:numel(metrics)
        response = metricResponses{m};

        keep = isfinite(response) & isfinite(age) & isfinite(gender) & isfinite(TIV);
        if sum(keep) < 5
            continue;
        end

        Tfit = table(response(keep), age(keep), gender(keep), TIV(keep), ...
            'VariableNames', {'response','age','gender','TIV'});

        fullMdl = fitlm(Tfit, 'response ~ age + gender + TIV');
        coeffTable = fullMdl.Coefficients;

        [responseStd, ageStd, genderStd, TIVStd] = standardize_lm_inputs(response(keep), age(keep), gender(keep), TIV(keep));
        TfitStd = table(responseStd, ageStd, genderStd, TIVStd, ...
            'VariableNames', {'response','age','gender','TIV'});

        try
            stdFullMdl = fitlm(TfitStd, 'response ~ age + gender + TIV');
            stdCoeffTable = stdFullMdl.Coefficients;
            stdFullR2 = stdFullMdl.Rsquared.Ordinary;
        catch
            stdCoeffTable = table();
            stdFullR2 = NaN;
        end

        for c = 1:numel(covariates)
            leftOut = covariates{c};
            reducedCovariates = covariates(~strcmp(covariates, leftOut));
            reducedFormula = ['response ~ ' strjoin(reducedCovariates, ' + ')];
            reducedMdl = fitlm(Tfit, reducedFormula);

            rowIDX = rowIDX + 1;
            looRows(rowIDX).roi = roiName;
            looRows(rowIDX).segid = roiSegid;
            looRows(rowIDX).hemi = roiHemi;
            looRows(rowIDX).roi_class = roiClass;
            looRows(rowIDX).metric = metrics(m).displayLabel;
            looRows(rowIDX).left_out_covariate = string(leftOut);
            looRows(rowIDX).full_r2 = fullMdl.Rsquared.Ordinary;
            looRows(rowIDX).reduced_r2 = reducedMdl.Rsquared.Ordinary;
            looRows(rowIDX).delta_r2 = fullMdl.Rsquared.Ordinary - reducedMdl.Rsquared.Ordinary;
            looRows(rowIDX).full_beta = get_coeff_value(coeffTable, leftOut, 'Estimate');
            looRows(rowIDX).full_t = get_coeff_value(coeffTable, leftOut, 'tStat');
            looRows(rowIDX).full_p = get_coeff_value(coeffTable, leftOut, 'pValue');
            looRows(rowIDX).std_full_r2 = stdFullR2;
            looRows(rowIDX).std_full_beta = get_coeff_value(stdCoeffTable, leftOut, 'Estimate');
            looRows(rowIDX).std_full_t = get_coeff_value(stdCoeffTable, leftOut, 'tStat');
            looRows(rowIDX).std_full_p = get_coeff_value(stdCoeffTable, leftOut, 'pValue');
        end
    end
end

looRows = looRows(1:rowIDX);
looTable = struct2table(looRows);
looTable = add_fdr_qvalues(looTable);

looSummaryFile = fullfile(out.subjectInfoDir, 'roi_covariate_loo_subcortical_summary.csv');
writetable(looTable, looSummaryFile);

out.roiCovariateLooSubcorticalSummaryFile = looSummaryFile;
out.roiCovariateLooSubcorticalSummaryTable = looTable;

end

function [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV] = extract_subcortical_covariate_data(Table, roi)

roitable = Table(strcmpi(string(Table.roi), string(roi)), :);
R1_parcel1 = roitable.r1_median;
Ratio_parcel1 = roitable.ratio_median;
ICVF_parcel1 = roitable.icvf_median;
age = roitable.AgeAtMRScan;
genderCell = roitable.Gender;
TIV = roitable.eTIV;

gender = NaN(size(genderCell,1),1);
gender(contains(genderCell,'Female')) = 1;
gender(contains(genderCell,'Male')) = -1;

end

function [responseStd, ageStd, genderStd, TIVStd] = standardize_lm_inputs(response, age, gender, TIV)

responseStd = safe_standardize(response);
ageStd = safe_standardize(age);
genderStd = safe_standardize(gender);
TIVStd = safe_standardize(TIV);

end

function xStd = safe_standardize(x)

x = double(x(:));
mu = mean(x, 'omitnan');
sigma = std(x, 0, 'omitnan');

if ~isfinite(sigma) || sigma == 0
    xStd = zeros(size(x));
else
    xStd = (x - mu) ./ sigma;
end

end

function value = get_coeff_value(coeffTable, coeffName, fieldName)

rowName = find(strcmp(coeffTable.Properties.RowNames, coeffName), 1, 'first');
if isempty(rowName)
    value = NaN;
    return;
end

value = coeffTable.(fieldName)(rowName);

end

function looTable = add_fdr_qvalues(looTable)

looTable.full_p_fdr = NaN(height(looTable), 1);

metrics = unique(string(looTable.metric), 'stable');
covariates = unique(string(looTable.left_out_covariate), 'stable');

for m = 1:numel(metrics)
    for c = 1:numel(covariates)
        mask = string(looTable.metric) == metrics(m) & string(looTable.left_out_covariate) == covariates(c);
        looTable.full_p_fdr(mask) = fdr_bh(looTable.full_p(mask));
    end
end

end

function roiNames = matrix_subcortical_gm_roi_names()

roiNames = string({ ...
    'Left-Thalamus','Left-Caudate','Left-Putamen','Left-Pallidum', ...
    'Left-Hippocampus','Left-Amygdala','Left-Accumbens-area','Left-VentralDC', ...
    'Right-Thalamus','Right-Caudate','Right-Putamen','Right-Pallidum', ...
    'Right-Hippocampus','Right-Amygdala','Right-Accumbens-area','Right-VentralDC'});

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