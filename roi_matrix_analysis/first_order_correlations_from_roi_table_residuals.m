function outFile = first_order_correlations_from_roi_table_residuals(inFile,outDir)

%% First-order ROI-wise correlations across subjects
% For each cortical ROI:
%   correlate ROI-average metrics across subjects
%
% Here we only use:
%   r1, ratio, icvf
%
% Output table columns:
%   roi, hemi, metric_1, metric_2, n_subjects, pearson_r, p_value

    mkdir(outDir);

metricVars = {'r1_residual','ratio_residual','icvf_residual'};
minSubjects = 5;

% -------------------------------------------------------------------------
% READ TABLE
% -------------------------------------------------------------------------
T = readtable(inFile);

requiredVars = {'subject','segid','roi','hemi','roi_class'};
for i = 1:numel(requiredVars)
    if ~ismember(requiredVars{i}, T.Properties.VariableNames)
        error('Missing required column: %s', requiredVars{i});
    end
end

for i = 1:numel(metricVars)
    if ~ismember(metricVars{i}, T.Properties.VariableNames)
        error('Missing metric column: %s', metricVars{i});
    end
end

% -------------------------------------------------------------------------
% KEEP CORTICAL ONLY
% -------------------------------------------------------------------------
T = T(strcmp(T.roi_class,'cortical'), :);

if isempty(T)
    error('No cortical rows found in input table.');
end

% -------------------------------------------------------------------------
% COMPUTE ROI-WISE FIRST-ORDER CORRELATIONS
% -------------------------------------------------------------------------
roiList = unique(T.roi, 'stable');
outRows = {};

for r = 1:numel(roiList)

    thisROI = roiList{r};
    Troi = T(strcmp(T.roi, thisROI), :);

    if isempty(Troi)
        continue;
    end

    segid = Troi.segid(1);
    hemi  = Troi.hemi{1};

    % only unique metric pairs, no self-correlations
    pairList = {
        'r1_residual',    'ratio_residual';
        'r1_residual',    'icvf_residual';
        'ratio_residual', 'icvf_residual'
        };

    for p = 1:size(pairList,1)

        var1 = pairList{p,1};
        var2 = pairList{p,2};

        x = Troi.(var1);
        y = Troi.(var2);

        keep = isfinite(x) & isfinite(y);
        n = sum(keep);

        if n < minSubjects
            rVal = NaN;
            pVal = NaN;
        else
            [R, P] = corr(x(keep), y(keep), 'Type','Pearson');
            rVal = R;
            pVal = P;
        end

        outRows(end+1,:) = { ... %#ok<AGROW>
            segid, thisROI, hemi, 'cortical', ...
            var1, var2, n, rVal, pVal};
    end
end

outTable = cell2table(outRows, 'VariableNames', { ...
    'segid','roi','hemi','roi_class', ...
    'metric_1','metric_2','n_subjects','pearson_r','p_value'});

% -------------------------------------------------------------------------
% SAVE
% -------------------------------------------------------------------------
outFile = fullfile(outDir, 'first_order_correlations_cortical_byROI_residual.csv');
writetable(outTable, outFile);

fprintf('Saved:\n%s\n', outFile);

end