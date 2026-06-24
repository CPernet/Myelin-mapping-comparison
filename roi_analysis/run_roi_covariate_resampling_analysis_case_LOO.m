function out = run_roi_covariate_resampling_analysis_case_LOO(looOut, nPerm, rngSeed)
%RUN_ROI_COVARIATE_RESAMPLING_ANALYSIS_CASE_LOO
% Permutation-based testing for the LOO analysis.
% Family 1: standardized beta of the left-out covariate in the full model.
% Family 2: delta adjusted R^2 between the full and reduced model.

if nargin < 2 || isempty(nPerm)
    nPerm = 1000;
end

function [betaMeanTable, r2MeanTable] = run_metric_pair_permutation_mean_across_rois(looSummary, T, metricPairs, nPerm)

% unique left-out covariates
covs = unique(looSummary.left_out_covariate);
covs = string(covs(:));

pairs = metricPairs;
npairs = size(pairs,1);

nTests = numel(covs) * npairs;
betaMeanTable = table('Size',[nTests, 6], 'VariableTypes', {'string','string','string','double','double','double'}, ...
    'VariableNames', {'left_out_covariate','metric_pair','observed_mean_diff_beta','permutation_p','permutation_q','n_perm'});

r2MeanTable = table('Size',[nTests, 6], 'VariableTypes', {'string','string','string','double','double','double'}, ...
    'VariableNames', {'left_out_covariate','metric_pair','observed_mean_diff_delta_r2','permutation_p','permutation_q','n_perm'});

row = 0;
% list of ROIs to average across: use unique ROIs from looSummary
rois = unique(looSummary.roi);

for ci = 1:numel(covs)
    leftOut = covs(ci);
    for p = 1:npairs
        row = row + 1;
        metricA = string(pairs{p,1});
        metricB = string(pairs{p,2});

        % collect observed effects across ROIs
        obsBetasA = NaN(numel(rois),1);
        obsBetasB = NaN(numel(rois),1);
        obsR2A = NaN(numel(rois),1);
        obsR2B = NaN(numel(rois),1);
        validROI = false(numel(rois),1);

        % Pre-extract covariates to reuse across ROIs
        for ri = 1:numel(rois)
            roi = string(rois(ri));
            [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, curvature, thickness] = extract_covariate_data(T, roi);

            switch char(metricA)
                case 'R1'
                    respA = R1_parcel1(:);
                case 'Ratio'
                    respA = Ratio_parcel1(:);
                case 'ICVF'
                    respA = ICVF_parcel1(:);
            end
            switch char(metricB)
                case 'R1'
                    respB = R1_parcel1(:);
                case 'Ratio'
                    respB = Ratio_parcel1(:);
                case 'ICVF'
                    respB = ICVF_parcel1(:);
            end

            age = age(:); gender = gender(:); TIV = TIV(:); curvature = curvature(:); thickness = thickness(:);
            keep = isfinite(respA) & isfinite(respB) & isfinite(age) & isfinite(gender) & isfinite(TIV) & isfinite(curvature) & isfinite(thickness);
            if sum(keep) < 5
                continue;
            end

            respA_k = respA(keep); respB_k = respB(keep);
            age_k = age(keep); gender_k = gender(keep); TIV_k = TIV(keep); curvature_k = curvature(keep); thickness_k = thickness(keep);

            % standardized models for beta
            respAStd = safe_standardize(respA_k);
            respBStd = safe_standardize(respB_k);
            ageStd = safe_standardize(age_k); genderStd = safe_standardize(gender_k); TIVStd = safe_standardize(TIV_k); curvatureStd = safe_standardize(curvature_k); thicknessStd = safe_standardize(thickness_k);

            fullStdA = fitlm(table(respAStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
            fullStdB = fitlm(table(respBStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');

            obsBetasA(ri) = get_coeff_value(fullStdA.Coefficients, char(leftOut), 'Estimate');
            obsBetasB(ri) = get_coeff_value(fullStdB.Coefficients, char(leftOut), 'Estimate');

            % raw models for deltaR2
            fullRawA = fitlm(table(respA_k, age_k, gender_k, TIV_k, curvature_k, thickness_k, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
            fullRawB = fitlm(table(respB_k, age_k, gender_k, TIV_k, curvature_k, thickness_k, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');

            reducedCovariates = {'age','gender','TIV','curvature','thickness'}; reducedCovariates(strcmpi(reducedCovariates, char(leftOut))) = [];
            reducedFormula = ['response ~ ' strjoin(reducedCovariates, ' + ')];
            reducedRawA = fitlm(table(respA_k, age_k, gender_k, TIV_k, curvature_k, thickness_k, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), reducedFormula);
            reducedRawB = fitlm(table(respB_k, age_k, gender_k, TIV_k, curvature_k, thickness_k, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), reducedFormula);

            obsR2A(ri) = fullRawA.Rsquared.Ordinary - reducedRawA.Rsquared.Ordinary;
            obsR2B(ri) = fullRawB.Rsquared.Ordinary - reducedRawB.Rsquared.Ordinary;

            validROI(ri) = true;
        end

        % average observed differences across valid ROIs
        observedMeanDiffBeta = mean(obsBetasA(validROI) - obsBetasB(validROI), 'omitnan');
        observedMeanDiffR2 = mean(obsR2A(validROI) - obsR2B(validROI), 'omitnan');

        % prepare permutation nulls: for efficiency we'll build perm null by
        % applying the same subject-level swap across all ROIs.
        permMeanDiffBeta = NaN(nPerm,1);
        permMeanDiffR2 = NaN(nPerm,1);

        % Pre-store ROI-specific data for permutations to avoid repeated extract
        ROI_data = struct();
        validIdxs = find(validROI);
        for ii = 1:numel(validIdxs)
            ri = validIdxs(ii);
            roi = string(rois(ri));
            [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age_all, gender_all, TIV_all, curvature_all, thickness_all] = extract_covariate_data(T, roi);
            switch char(metricA)
                case 'R1', vecA = R1_parcel1(:);
                case 'Ratio', vecA = Ratio_parcel1(:);
                case 'ICVF', vecA = ICVF_parcel1(:);
            end
            switch char(metricB)
                case 'R1', vecB = R1_parcel1(:);
                case 'Ratio', vecB = Ratio_parcel1(:);
                case 'ICVF', vecB = ICVF_parcel1(:);
            end
            keep_all = isfinite(vecA) & isfinite(vecB) & isfinite(age_all) & isfinite(gender_all) & isfinite(TIV_all) & isfinite(curvature_all) & isfinite(thickness_all);
            ROI_data(ii).vecA = vecA(keep_all);
            ROI_data(ii).vecB = vecB(keep_all);
            ROI_data(ii).age = age_all(keep_all);
            ROI_data(ii).gender = gender_all(keep_all);
            ROI_data(ii).TIV = TIV_all(keep_all);
            ROI_data(ii).curvature = curvature_all(keep_all);
            ROI_data(ii).thickness = thickness_all(keep_all);
        end

        for perm = 1:nPerm
            % generate common swap mask across subjects for this permutation
            % Note: ROIs might have different subject sets; we apply swap per-ROI
            % using each ROI's own subject indexing but the swap decision is
            % made independently per ROI to preserve missingness — conservative.
            % Alternative: restrict to intersection of subjects across ROIs.
            meanDiffBetas = NaN(numel(validIdxs),1);
            meanDiffR2s = NaN(numel(validIdxs),1);
            for ii = 1:numel(validIdxs)
                data = ROI_data(ii);
                nsub = numel(data.vecA);
                swapMask = rand(nsub,1) > 0.5;
                pA = data.vecA; pB = data.vecB;
                pA(swapMask) = data.vecB(swapMask);
                pB(swapMask) = data.vecA(swapMask);

                % standardized betas
                pAStd = safe_standardize(pA);
                pBStd = safe_standardize(pB);
                ageStd = safe_standardize(data.age); genderStd = safe_standardize(data.gender); TIVStd = safe_standardize(data.TIV); curvatureStd = safe_standardize(data.curvature); thicknessStd = safe_standardize(data.thickness);
                mdlA = fitlm(table(pAStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
                mdlB = fitlm(table(pBStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
                betaA = get_coeff_value(mdlA.Coefficients, char(leftOut), 'Estimate');
                betaB = get_coeff_value(mdlB.Coefficients, char(leftOut), 'Estimate');

                % R2
                rawA = fitlm(table(pA, data.age, data.gender, data.TIV, data.curvature, data.thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
                rawB = fitlm(table(pB, data.age, data.gender, data.TIV, data.curvature, data.thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
                reducedCovariates = {'age','gender','TIV','curvature','thickness'}; reducedCovariates(strcmpi(reducedCovariates, char(leftOut))) = [];
                reducedFormula = ['response ~ ' strjoin(reducedCovariates, ' + ')];
                redA = fitlm(table(pA, data.age, data.gender, data.TIV, data.curvature, data.thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), reducedFormula);
                redB = fitlm(table(pB, data.age, data.gender, data.TIV, data.curvature, data.thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), reducedFormula);

                r2A = rawA.Rsquared.Ordinary - redA.Rsquared.Ordinary;
                r2B = rawB.Rsquared.Ordinary - redB.Rsquared.Ordinary;

                meanDiffBetas(ii) = betaA - betaB;
                meanDiffR2s(ii) = r2A - r2B;
            end
            permMeanDiffBeta(perm) = mean(meanDiffBetas, 'omitnan');
            permMeanDiffR2(perm) = mean(meanDiffR2s, 'omitnan');
        end

        betaMeanTable.left_out_covariate(row) = leftOut;
        betaMeanTable.metric_pair(row) = metricA + "-" + metricB;
        betaMeanTable.observed_mean_diff_beta(row) = observedMeanDiffBeta;
        betaMeanTable.permutation_p(row) = empirical_p_value(permMeanDiffBeta, observedMeanDiffBeta);
        betaMeanTable.n_perm(row) = nPerm;

        r2MeanTable.left_out_covariate(row) = leftOut;
        r2MeanTable.metric_pair(row) = metricA + "-" + metricB;
        r2MeanTable.observed_mean_diff_delta_r2(row) = observedMeanDiffR2;
        r2MeanTable.permutation_p(row) = empirical_p_value(permMeanDiffR2, observedMeanDiffR2);
        r2MeanTable.n_perm(row) = nPerm;
    end
end

betaMeanTable.permutation_q = fdr_bh(betaMeanTable.permutation_p);
r2MeanTable.permutation_q = fdr_bh(r2MeanTable.permutation_p);

end

if nargin < 3 || isempty(rngSeed)
    rngSeed = 1;
end

if ~isstruct(looOut)
    error('looOut must be a struct returned by run_roi_correlation_analysis_case_LOO.');
end

if ~isfield(looOut, 'roiTableWithSubjectInfo') || ~isfile(looOut.roiTableWithSubjectInfo)
    error('Could not find subject-info ROI table for permutation analysis.');
end

if ~isfield(looOut, 'roiCovariateLooSummaryTable') || isempty(looOut.roiCovariateLooSummaryTable)
    if ~isfield(looOut, 'roiCovariateLooSummaryFile') || ~isfile(looOut.roiCovariateLooSummaryFile)
        error('Could not find LOO summary table for permutation analysis.');
    end
    looSummary = readtable(looOut.roiCovariateLooSummaryFile);
else
    looSummary = looOut.roiCovariateLooSummaryTable;
end

T = readtable(looOut.roiTableWithSubjectInfo);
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

    [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, curvature, thickness] = extract_covariate_data(T, roi);
    [response, observedStdBeta, observedDeltaR2, permStdBeta, permDeltaR2] = run_single_family_permutation( ...
        metric, leftOut, R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, curvature, thickness, nPerm);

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

betaSummaryFile = fullfile(looOut.subjectInfoDir, 'roi_covariate_beta_permutation_summary.csv');
r2SummaryFile = fullfile(looOut.subjectInfoDir, 'roi_covariate_partial_r2_permutation_summary.csv');

writetable(betaTable, betaSummaryFile);
writetable(r2Table, r2SummaryFile);

% Also run paired metric-pair permutation tests (within-subject comparison
% between two metrics). We test the common unordered pairs: R1-ICVF,
% R1-Ratio, ICVF-Ratio. Results are written to separate CSVs for beta and
% partial R^2 differences.
metricPairs = {'R1','ICVF'; 'R1','Ratio'; 'ICVF','Ratio'};
[betaPairTable, r2PairTable] = run_metric_pair_permutation_all(looSummary, T, metricPairs, nPerm);

betaPairFile = fullfile(looOut.subjectInfoDir, 'roi_metricpair_beta_difference_permutation_summary.csv');
r2PairFile = fullfile(looOut.subjectInfoDir, 'roi_metricpair_partial_r2_difference_permutation_summary.csv');

writetable(betaPairTable, betaPairFile);
writetable(r2PairTable, r2PairFile);

% Also run metric-pair permutation on the mean effect across ROIs (smaller
% family size: metric pairs × left-out covariates). This tests whether the
% average effect across ROIs differs between metrics.
[betaPairMeanTable, r2PairMeanTable] = run_metric_pair_permutation_mean_across_rois(looSummary, T, metricPairs, nPerm);

betaPairMeanFile = fullfile(looOut.subjectInfoDir, 'metricpair_beta_difference_mean_across_rois_permutation_summary.csv');
r2PairMeanFile = fullfile(looOut.subjectInfoDir, 'metricpair_r2_difference_mean_across_rois_permutation_summary.csv');

writetable(betaPairMeanTable, betaPairMeanFile);
writetable(r2PairMeanTable, r2PairMeanFile);

out.betaPairMeanPermutationSummaryFile = betaPairMeanFile;
out.r2PairMeanPermutationSummaryFile = r2PairMeanFile;
out.betaPairMeanPermutationTable = betaPairMeanTable;
out.r2PairMeanPermutationTable = r2PairMeanTable;

out.betaPermutationSummaryFile = betaSummaryFile;
out.partialR2PermutationSummaryFile = r2SummaryFile;
out.betaPermutationTable = betaTable;
out.partialR2PermutationTable = r2Table;

out.betaPairPermutationSummaryFile = betaPairFile;
out.r2PairPermutationSummaryFile = r2PairFile;
out.betaPairPermutationTable = betaPairTable;
out.r2PairPermutationTable = r2PairTable;

end

function [response, observedStdBeta, observedDeltaR2, permStdBeta, permDeltaR2] = run_single_family_permutation(...
    metric, leftOut, R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, curvature, thickness, nPerm)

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

response = response(:);
age = age(:);
gender = gender(:);
TIV = TIV(:);
curvature = curvature(:);
thickness = thickness(:);

keep = isfinite(response) & isfinite(age) & isfinite(gender) & isfinite(TIV) & isfinite(curvature) & isfinite(thickness);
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
curvature = curvature(keep);
thickness = thickness(keep);

responseStd = safe_standardize(response);
ageStd = safe_standardize(age);
genderStd = safe_standardize(gender);
TIVStd = safe_standardize(TIV);
curvatureStd = safe_standardize(curvature);
thicknessStd = safe_standardize(thickness);

TfitRaw = table(response, age, gender, TIV, curvature, thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'});
TfitStd = table(responseStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'});

fullRawMdl = fitlm(TfitRaw, 'response ~ age + gender + TIV + curvature + thickness');
reducedCovariates = {'age','gender','TIV','curvature','thickness'};
reducedCovariates(strcmpi(reducedCovariates, char(leftOut))) = [];
reducedFormula = ['response ~ ' strjoin(reducedCovariates, ' + ')];
reducedRawMdl = fitlm(TfitRaw, reducedFormula);

fullStdMdl = fitlm(TfitStd, 'response ~ age + gender + TIV + curvature + thickness');

observedStdBeta = get_coeff_value(fullStdMdl.Coefficients, char(leftOut), 'Estimate');
observedDeltaR2 = fullRawMdl.Rsquared.Ordinary - reducedRawMdl.Rsquared.Ordinary;

permStdBeta = NaN(nPerm, 1);
permDeltaR2 = NaN(nPerm, 1);

for permIDX = 1:nPerm
    permOrder = randperm(numel(response));

    permResponse = response(permOrder);
    permResponseStd = responseStd(permOrder);

    permRawMdl = fitlm(table(permResponse, age, gender, TIV, curvature, thickness, ...
        'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');

    permReducedRawMdl = fitlm(table(permResponse, age, gender, TIV, curvature, thickness, ...
        'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), reducedFormula);

    permStdMdl = fitlm(table(permResponseStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, ...
        'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');

    permStdBeta(permIDX) = get_coeff_value(permStdMdl.Coefficients, char(leftOut), 'Estimate');
    permDeltaR2(permIDX) = permRawMdl.Rsquared.Ordinary - permReducedRawMdl.Rsquared.Ordinary;
end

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

function p = empirical_p_value(nullValues, observedValue)

nullValues = nullValues(isfinite(nullValues));
if isempty(nullValues) || ~isfinite(observedValue)
    p = NaN;
    return;
end

p = (1 + sum(abs(nullValues) >= abs(observedValue))) / (numel(nullValues) + 1);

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

% --- paired metric-pair permutation helpers ---------------------------------
function [betaPairTable, r2PairTable] = run_metric_pair_permutation_all(looSummary, T, metricPairs, nPerm)

% Build list of unique ROI x left_out_covariate pairs to test
keyTable = unique(looSummary(:, {'roi','left_out_covariate'}));

nTests = height(keyTable) * size(metricPairs,1);
betaPairTable = table('Size',[nTests, 7], 'VariableTypes', {'string','string','string','double','double','double','double'}, ...
    'VariableNames', {'roi','left_out_covariate','metric_pair','observed_diff_beta','permutation_p','permutation_q','n_perm'});

r2PairTable = table('Size',[nTests, 7], 'VariableTypes', {'string','string','string','double','double','double','double'}, ...
    'VariableNames', {'roi','left_out_covariate','metric_pair','observed_diff_delta_r2','permutation_p','permutation_q','n_perm'});

rowIdx = 0;
for k = 1:height(keyTable)
    roi = string(keyTable.roi(k));
    leftOut = string(keyTable.left_out_covariate(k));

    % extract metrics & covariates for this ROI
    [R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, curvature, thickness] = extract_covariate_data(T, roi);

    for p = 1:size(metricPairs,1)
        rowIdx = rowIdx + 1;
        metricA = string(metricPairs{p,1});
        metricB = string(metricPairs{p,2});

        [observedDiffBeta, permDiffBeta, observedDiffR2, permDiffR2] = run_single_metric_pair_permutation(metricA, metricB, leftOut, ...
            R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, curvature, thickness, nPerm);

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

% Apply FDR within each family (here the family is all tests in the table)
betaPairTable.permutation_q = fdr_bh(betaPairTable.permutation_p);
r2PairTable.permutation_q = fdr_bh(r2PairTable.permutation_p);

end

function [observedDiffBeta, permDiffBeta, observedDiffR2, permDiffR2] = run_single_metric_pair_permutation(metricA, metricB, leftOut, ...
    R1_parcel1, Ratio_parcel1, ICVF_parcel1, age, gender, TIV, curvature, thickness, nPerm)

% Map metric names to vectors
switch char(metricA)
    case 'R1'
        respA = R1_parcel1(:);
    case 'Ratio'
        respA = Ratio_parcel1(:);
    case 'ICVF'
        respA = ICVF_parcel1(:);
    otherwise
        error('Unknown metricA: %s', metricA);
end

switch char(metricB)
    case 'R1'
        respB = R1_parcel1(:);
    case 'Ratio'
        respB = Ratio_parcel1(:);
    case 'ICVF'
        respB = ICVF_parcel1(:);
    otherwise
        error('Unknown metricB: %s', metricB);
end

age = age(:);
gender = gender(:);
TIV = TIV(:);
curvature = curvature(:);
thickness = thickness(:);

keep = isfinite(respA) & isfinite(respB) & isfinite(age) & isfinite(gender) & isfinite(TIV) & isfinite(curvature) & isfinite(thickness);
if sum(keep) < 5
    observedDiffBeta = NaN;
    permDiffBeta = NaN(nPerm,1);
    observedDiffR2 = NaN;
    permDiffR2 = NaN(nPerm,1);
    return;
end

respA = respA(keep);
respB = respB(keep);
age = age(keep);
gender = gender(keep);
TIV = TIV(keep);
curvature = curvature(keep);
thickness = thickness(keep);

% Standardize responses and covariates
respAStd = safe_standardize(respA);
respBStd = safe_standardize(respB);
ageStd = safe_standardize(age);
genderStd = safe_standardize(gender);
TIVStd = safe_standardize(TIV);
curvatureStd = safe_standardize(curvature);
thicknessStd = safe_standardize(thickness);

% Fit observed models for both metrics
TfitRawA = table(respA, age, gender, TIV, curvature, thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'});
TfitStdA = table(respAStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'});

TfitRawB = table(respB, age, gender, TIV, curvature, thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'});
TfitStdB = table(respBStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'});

fullRawMdlA = fitlm(TfitRawA, 'response ~ age + gender + TIV + curvature + thickness');
fullRawMdlB = fitlm(TfitRawB, 'response ~ age + gender + TIV + curvature + thickness');

reducedCovariates = {'age','gender','TIV','curvature','thickness'};
reducedCovariates(strcmpi(reducedCovariates, char(leftOut))) = [];
reducedFormula = ['response ~ ' strjoin(reducedCovariates, ' + ')];

reducedRawMdlA = fitlm(TfitRawA, reducedFormula);
reducedRawMdlB = fitlm(TfitRawB, reducedFormula);

fullStdMdlA = fitlm(TfitStdA, 'response ~ age + gender + TIV + curvature + thickness');
fullStdMdlB = fitlm(TfitStdB, 'response ~ age + gender + TIV + curvature + thickness');

% Observed effect measures
observedBetaA = get_coeff_value(fullStdMdlA.Coefficients, char(leftOut), 'Estimate');
observedBetaB = get_coeff_value(fullStdMdlB.Coefficients, char(leftOut), 'Estimate');
observedDiffBeta = observedBetaA - observedBetaB;

observedDeltaR2A = fullRawMdlA.Rsquared.Ordinary - reducedRawMdlA.Rsquared.Ordinary;
observedDeltaR2B = fullRawMdlB.Rsquared.Ordinary - reducedRawMdlB.Rsquared.Ordinary;
observedDiffR2 = observedDeltaR2A - observedDeltaR2B;

permDiffBeta = NaN(nPerm,1);
permDiffR2 = NaN(nPerm,1);
n = numel(respA);

for permIdx = 1:nPerm
    % paired permutation: for each subject randomly swap the two metric values
    swapMask = rand(n,1) > 0.5;
    permA = respA;
    permB = respB;
    permA(swapMask) = respB(swapMask);
    permB(swapMask) = respA(swapMask);

    permAStd = safe_standardize(permA);
    permBStd = safe_standardize(permB);

    % fit raw models for R2 comparison
    permRawMdlA = fitlm(table(permA, age, gender, TIV, curvature, thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
    permReducedRawMdlA = fitlm(table(permA, age, gender, TIV, curvature, thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), reducedFormula);

    permRawMdlB = fitlm(table(permB, age, gender, TIV, curvature, thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
    permReducedRawMdlB = fitlm(table(permB, age, gender, TIV, curvature, thickness, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), reducedFormula);

    % fit standardized models for beta comparison
    permStdMdlA = fitlm(table(permAStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');
    permStdMdlB = fitlm(table(permBStd, ageStd, genderStd, TIVStd, curvatureStd, thicknessStd, 'VariableNames', {'response','age','gender','TIV','curvature','thickness'}), 'response ~ age + gender + TIV + curvature + thickness');

    permBetaA = get_coeff_value(permStdMdlA.Coefficients, char(leftOut), 'Estimate');
    permBetaB = get_coeff_value(permStdMdlB.Coefficients, char(leftOut), 'Estimate');

    permDiffBeta(permIdx) = permBetaA - permBetaB;
    permDiffR2(permIdx) = (permRawMdlA.Rsquared.Ordinary - permReducedRawMdlA.Rsquared.Ordinary) - (permRawMdlB.Rsquared.Ordinary - permReducedRawMdlB.Rsquared.Ordinary);
end

end
