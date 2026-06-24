function out = run_roi_covariate_resampling_analysis_case_LOO_subcortical(looOut, nPerm, rngSeed)
%RUN_ROI_COVARIATE_RESAMPLING_ANALYSIS_CASE_LOO_SUBCORTICAL
% Permutation testing for the subcortical LOO analysis.

if nargin < 2 || isempty(nPerm)
    nPerm = 1000;
end

if nargin < 3 || isempty(rngSeed)
    rngSeed = 1;
end

if ~isstruct(looOut)
    error('looOut must be the struct returned by the subcortical LOO summary function.');
end

if ~isfield(looOut, 'roiTableWithSubjectInfo') || ~isfile(looOut.roiTableWithSubjectInfo)
    error('Could not find subject-info ROI table for permutation analysis.');
end

if isfield(looOut, 'roiCovariateLooSubcorticalSummaryTable') && ~isempty(looOut.roiCovariateLooSubcorticalSummaryTable)
    looSummary = looOut.roiCovariateLooSubcorticalSummaryTable;
elseif isfield(looOut, 'roiCovariateLooSubcorticalSummaryFile') && isfile(looOut.roiCovariateLooSubcorticalSummaryFile)
    looSummary = readtable(looOut.roiCovariateLooSubcorticalSummaryFile);
else
    error('Could not find subcortical LOO summary table for permutation analysis.');
end

T = readtable(looOut.roiTableWithSubjectInfo);
T = T(ismember(string(T.roi), matrix_subcortical_gm_roi_names()), :);

if isempty(T)
    error('No subcortical GM rows found for permutation analysis.');
end

rng(rngSeed, 'twister');

summaryCols = {'roi','segid','hemi','roi_class','metric','left_out_covariate'};
betaTable = looSummary(:, summaryCols);
r2Table = looSummary(:, summaryCols);

betaTable.observed_std_beta = looSummary.std_full_beta;
betaTable.permutation_p = NaN(height(betaTable), 1);
betaTable.permutation_q = NaN(height(betaTable), 1);
betaTable.n_perm = repmat(nPerm, height(betaTable), 1);

r2Table.observed_delta_r2 = looSummary.delta_r2;
r2Table.permutation_p = NaN(height(r2Table), 1);
r2Table.permutation_q = NaN(height(r2Table), 1);
r2Table.n_perm = repmat(nPerm, height(r2Table), 1);

for rowIDX = 1:height(looSummary)
    roi = string(looSummary.roi(rowIDX));
    metric = string(looSummary.metric(rowIDX));
    leftOut = string(looSummary.left_out_covariate(rowIDX));

    [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV] = extract_subcortical_covariate_data(T, roi);
    [response, observedStdBeta, observedDeltaR2, permStdBeta, permDeltaR2] = run_single_family_permutation_subcortical( ...
        metric, leftOut, R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, nPerm);

    if isempty(response)
        continue;
    end

    betaTable.observed_std_beta(rowIDX) = observedStdBeta;
    betaTable.permutation_p(rowIDX) = empirical_p_value(permStdBeta, observedStdBeta);

    r2Table.observed_delta_r2(rowIDX) = observedDeltaR2;
    r2Table.permutation_p(rowIDX) = empirical_p_value(permDeltaR2, observedDeltaR2);
end

betaTable.permutation_q = fdr_bh(betaTable.permutation_p);
r2Table.permutation_q = fdr_bh(r2Table.permutation_p);

betaSummaryFile = fullfile(looOut.subjectInfoDir, 'roi_covariate_beta_permutation_summary_subcortical.csv');
r2SummaryFile = fullfile(looOut.subjectInfoDir, 'roi_covariate_partial_r2_permutation_summary_subcortical.csv');
writetable(betaTable, betaSummaryFile);
writetable(r2Table, r2SummaryFile);

metricPairs = {'R1','ICVF'; 'R1','Ratio'; 'ICVF','Ratio'};
[betaPairTable, r2PairTable] = run_metric_pair_permutation_all_subcortical(looSummary, T, metricPairs, nPerm);

betaPairFile = fullfile(looOut.subjectInfoDir, 'roi_metricpair_beta_difference_permutation_summary_subcortical.csv');
r2PairFile = fullfile(looOut.subjectInfoDir, 'roi_metricpair_partial_r2_difference_permutation_summary_subcortical.csv');
writetable(betaPairTable, betaPairFile);
writetable(r2PairTable, r2PairFile);

out.betaPermutationSummaryFile = betaSummaryFile;
out.partialR2PermutationSummaryFile = r2SummaryFile;
out.betaPermutationTable = betaTable;
out.partialR2PermutationTable = r2Table;
out.betaPairPermutationSummaryFile = betaPairFile;
out.r2PairPermutationSummaryFile = r2PairFile;
out.betaPairPermutationTable = betaPairTable;
out.r2PairPermutationTable = r2PairTable;

end

function [response, observedStdBeta, observedDeltaR2, permStdBeta, permDeltaR2] = run_single_family_permutation_subcortical( ...
    metric, leftOut, R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, nPerm)

response = select_metric(metric, R1_parcel1, Ratio_parcel1, ICVF_parcel1);

response = response(:);
age = age(:);
gender = gender(:);
TIV = TIV(:);

keep = isfinite(response) & isfinite(age) & isfinite(gender) & isfinite(TIV);
if sum(keep) < 5
    response = [];
    observedStdBeta = NaN;
    observedDeltaR2 = NaN;
    permStdBeta = NaN(nPerm, 1);
    permDeltaR2 = NaN(nPerm, 1);
    return;
end

response = response(keep);
age = age(keep);
gender = gender(keep);
TIV = TIV(keep);

responseStd = safe_standardize(response);
ageStd = safe_standardize(age);
genderStd = safe_standardize(gender);
TIVStd = safe_standardize(TIV);

TfitRaw = table(response, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'});
TfitStd = table(responseStd, ageStd, genderStd, TIVStd, 'VariableNames', {'response','age','gender','TIV'});

fullRawMdl = fitlm(TfitRaw, 'response ~ age + gender + TIV');
reducedCovariates = {'age','gender','TIV'};
reducedCovariates(strcmpi(reducedCovariates, char(leftOut))) = [];
reducedFormula = ['response ~ ' strjoin(reducedCovariates, ' + ')];
reducedRawMdl = fitlm(TfitRaw, reducedFormula);

fullStdMdl = fitlm(TfitStd, 'response ~ age + gender + TIV');

observedStdBeta = get_coeff_value(fullStdMdl.Coefficients, char(leftOut), 'Estimate');
observedDeltaR2 = fullRawMdl.Rsquared.Ordinary - reducedRawMdl.Rsquared.Ordinary;

permStdBeta = NaN(nPerm, 1);
permDeltaR2 = NaN(nPerm, 1);

for permIDX = 1:nPerm
    permOrder = randperm(numel(response));

    permResponse = response(permOrder);
    permResponseStd = responseStd(permOrder);

    permRawMdl = fitlm(table(permResponse, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
    permReducedRawMdl = fitlm(table(permResponse, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), reducedFormula);
    permStdMdl = fitlm(table(permResponseStd, ageStd, genderStd, TIVStd, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');

    permStdBeta(permIDX) = get_coeff_value(permStdMdl.Coefficients, char(leftOut), 'Estimate');
    permDeltaR2(permIDX) = permRawMdl.Rsquared.Ordinary - permReducedRawMdl.Rsquared.Ordinary;
end

end

function [betaPairTable, r2PairTable] = run_metric_pair_permutation_all_subcortical(looSummary, T, metricPairs, nPerm)

keyTable = unique(looSummary(:, {'roi','left_out_covariate'}));
nTests = height(keyTable) * size(metricPairs, 1);

betaPairTable = table('Size', [nTests, 7], 'VariableTypes', {'string','string','string','double','double','double','double'}, ...
    'VariableNames', {'roi','left_out_covariate','metric_pair','observed_diff_beta','permutation_p','permutation_q','n_perm'});
r2PairTable = table('Size', [nTests, 7], 'VariableTypes', {'string','string','string','double','double','double','double'}, ...
    'VariableNames', {'roi','left_out_covariate','metric_pair','observed_diff_delta_r2','permutation_p','permutation_q','n_perm'});

rowIdx = 0;
for k = 1:height(keyTable)
    roi = string(keyTable.roi(k));
    leftOut = string(keyTable.left_out_covariate(k));

    [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV] = extract_subcortical_covariate_data(T, roi);

    for p = 1:size(metricPairs, 1)
        rowIdx = rowIdx + 1;
        metricA = string(metricPairs{p,1});
        metricB = string(metricPairs{p,2});

        [observedDiffBeta, permDiffBeta, observedDiffR2, permDiffR2] = run_single_metric_pair_permutation_subcortical( ...
            metricA, metricB, leftOut, R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, nPerm);

        betaPairTable.roi(rowIdx) = roi;
        betaPairTable.left_out_covariate(rowIdx) = leftOut;
        betaPairTable.metric_pair(rowIdx) = metricA + "-" + metricB;
        betaPairTable.observed_diff_beta(rowIdx) = observedDiffBeta;
        betaPairTable.permutation_p(rowIdx) = empirical_p_value(permDiffBeta, observedDiffBeta);
        betaPairTable.n_perm(rowIdx) = nPerm;

        r2PairTable.roi(rowIdx) = roi;
        r2PairTable.left_out_covariate(rowIdx) = leftOut;
        r2PairTable.metric_pair(rowIdx) = metricA + "-" + metricB;
        r2PairTable.observed_diff_delta_r2(rowIdx) = observedDiffR2;
        r2PairTable.permutation_p(rowIdx) = empirical_p_value(permDiffR2, observedDiffR2);
        r2PairTable.n_perm(rowIdx) = nPerm;
    end
end

betaPairTable.permutation_q = fdr_bh(betaPairTable.permutation_p);
r2PairTable.permutation_q = fdr_bh(r2PairTable.permutation_p);

end

function [observedDiffBeta, permDiffBeta, observedDiffR2, permDiffR2] = run_single_metric_pair_permutation_subcortical( ...
    metricA, metricB, leftOut, R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, nPerm)

respA = select_metric(metricA, R1_parcel1, Ratio_parcel1, ICVF_parcel1);
respB = select_metric(metricB, R1_parcel1, Ratio_parcel1, ICVF_parcel1);

respA = respA(:);
respB = respB(:);
age = age(:);
gender = gender(:);
TIV = TIV(:);

keep = isfinite(respA) & isfinite(respB) & isfinite(age) & isfinite(gender) & isfinite(TIV);
respA = respA(keep);
respB = respB(keep);
age = age(keep);
gender = gender(keep);
TIV = TIV(keep);

if numel(respA) < 5
    observedDiffBeta = NaN;
    observedDiffR2 = NaN;
    permDiffBeta = NaN(nPerm, 1);
    permDiffR2 = NaN(nPerm, 1);
    return;
end

respAStd = safe_standardize(respA);
respBStd = safe_standardize(respB);
ageStd = safe_standardize(age);
genderStd = safe_standardize(gender);
TIVStd = safe_standardize(TIV);

fullStdA = fitlm(table(respAStd, ageStd, genderStd, TIVStd, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
fullStdB = fitlm(table(respBStd, ageStd, genderStd, TIVStd, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
observedDiffBeta = get_coeff_value(fullStdA.Coefficients, char(leftOut), 'Estimate') - get_coeff_value(fullStdB.Coefficients, char(leftOut), 'Estimate');

fullRawA = fitlm(table(respA, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
fullRawB = fitlm(table(respB, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
reducedCovariates = {'age','gender','TIV'};
reducedCovariates(strcmpi(reducedCovariates, char(leftOut))) = [];
reducedFormula = ['response ~ ' strjoin(reducedCovariates, ' + ')];
redA = fitlm(table(respA, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), reducedFormula);
redB = fitlm(table(respB, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), reducedFormula);
observedDiffR2 = (fullRawA.Rsquared.Ordinary - redA.Rsquared.Ordinary) - (fullRawB.Rsquared.Ordinary - redB.Rsquared.Ordinary);

permDiffBeta = NaN(nPerm, 1);
permDiffR2 = NaN(nPerm, 1);
for permIDX = 1:nPerm
    swapMask = rand(numel(respA), 1) > 0.5;
    permA = respA;
    permB = respB;
    permA(swapMask) = respB(swapMask);
    permB(swapMask) = respA(swapMask);

    permAStd = safe_standardize(permA);
    permBStd = safe_standardize(permB);
    mdlA = fitlm(table(permAStd, ageStd, genderStd, TIVStd, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
    mdlB = fitlm(table(permBStd, ageStd, genderStd, TIVStd, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
    permDiffBeta(permIDX) = get_coeff_value(mdlA.Coefficients, char(leftOut), 'Estimate') - get_coeff_value(mdlB.Coefficients, char(leftOut), 'Estimate');

    rawA = fitlm(table(permA, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
    rawB = fitlm(table(permB, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), 'response ~ age + gender + TIV');
    redA = fitlm(table(permA, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), reducedFormula);
    redB = fitlm(table(permB, age, gender, TIV, 'VariableNames', {'response','age','gender','TIV'}), reducedFormula);
    permDiffR2(permIDX) = (rawA.Rsquared.Ordinary - redA.Rsquared.Ordinary) - (rawB.Rsquared.Ordinary - redB.Rsquared.Ordinary);
end

end

function response = select_metric(metric, R1_parcel1, Ratio_parcel1, ICVF_parcel1)

switch char(metric)
    case 'R1'
        response = R1_parcel1;
    case 'Ratio'
        response = Ratio_parcel1;
    case 'ICVF'
        response = ICVF_parcel1;
    otherwise
        error('Unknown metric: %s', metric);
end

end

function [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV] = extract_subcortical_covariate_data(Table, roi)

roitable = Table(strcmpi(string(Table.roi), string(roi)), :);
R1_parcel1 = roitable.r1_median;
Ratio_parcel1 = roitable.ratio_median;
ICVF_parcel1 = roitable.icvf_median;
age = roitable.AgeAtMRScan;
genderCell = roitable.Gender;
TIV = roitable.eTIV;

gender = NaN(size(genderCell, 1), 1);
gender(contains(genderCell, 'Female')) = 1;
gender(contains(genderCell, 'Male')) = -1;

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

function pValue = empirical_p_value(nullDist, observedValue)

nullDist = nullDist(:);
nullDist = nullDist(isfinite(nullDist));
if isempty(nullDist) || ~isfinite(observedValue)
    pValue = NaN;
    return;
end

pValue = (1 + sum(abs(nullDist) >= abs(observedValue))) / (numel(nullDist) + 1);

end

function value = get_coeff_value(coeffTable, coeffName, fieldName)

rowName = find(strcmp(coeffTable.Properties.RowNames, coeffName), 1, 'first');
if isempty(rowName)
    value = NaN;
    return;
end

value = coeffTable.(fieldName)(rowName);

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

function roiNames = matrix_subcortical_gm_roi_names()

roiNames = string({ ...
    'Left-Thalamus','Left-Caudate','Left-Putamen','Left-Pallidum', ...
    'Left-Hippocampus','Left-Amygdala','Left-Accumbens-area','Left-VentralDC', ...
    'Right-Thalamus','Right-Caudate','Right-Putamen','Right-Pallidum', ...
    'Right-Hippocampus','Right-Amygdala','Right-Accumbens-area','Right-VentralDC'});

end