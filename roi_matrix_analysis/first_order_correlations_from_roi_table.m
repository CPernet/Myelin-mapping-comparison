function outFile = first_order_correlations_from_roi_table(inFile,outDir)

%% First-order correlations from ROI table
% For each ROI:
% correlate metrics across subjects
%
% Output:
%   one row per ROI x metric-pair
%
% This is "first-order":
%   within one ROI, across subjects, how do metrics correlate?

    mkdir(outDir);

% metrics to include
metricVars = {'r1','r1_clean','ratio','icvf','od','isovf'};

% minimum number of subjects needed for a correlation
minSubjects = 5;

% ROI subsets to compute
doAllROIs      = true;
doCortical     = true;
doSubcortical  = true;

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
% RUN SUBSETS
% -------------------------------------------------------------------------
allOut = table();

if doAllROIs
    Tout = compute_first_order_subset(T, metricVars, minSubjects, 'all');
    allOut = [allOut; Tout]; %#ok<AGROW>
end

if doCortical
    Tc = T(strcmp(T.roi_class,'cortical'), :);
    Tout = compute_first_order_subset(Tc, metricVars, minSubjects, 'cortical');
    allOut = [allOut; Tout]; %#ok<AGROW>
end

if doSubcortical
    Ts = T(strcmp(T.roi_class,'subcortical'), :);
    Tout = compute_first_order_subset(Ts, metricVars, minSubjects, 'subcortical');
    allOut = [allOut; Tout]; %#ok<AGROW>
end

% -------------------------------------------------------------------------
% SAVE
% -------------------------------------------------------------------------
outFile = fullfile(outDir, 'first_order_correlations_byROI.csv');
writetable(allOut, outFile);

fprintf('Saved:\n%s\n', outFile);

end
%% ========================================================================
function outTable = compute_first_order_subset(T, metricVars, minSubjects, subsetName)

outRows = {};

if isempty(T)
    outTable = table();
    return;
end

roiList = unique(T.roi, 'stable');

for r = 1:numel(roiList)

    thisROI = roiList{r};
    Troi = T(strcmp(T.roi, thisROI), :);

    if isempty(Troi)
        continue;
    end

    segid = Troi.segid(1);
    hemi = Troi.hemi{1};
    roiClass = Troi.roi_class{1};

    for a = 1:numel(metricVars)
        for b = a:numel(metricVars)

            var1 = metricVars{a};
            var2 = metricVars{b};

            x = Troi.(var1);
            y = Troi.(var2);

            keep = isfinite(x) & isfinite(y);
            n = sum(keep);

            if n < minSubjects
                rVal = NaN;
                pVal = NaN;
            else
                [R, P] = corr(x(keep), y(keep), 'Type', 'Pearson', 'Rows', 'complete');
                rVal = R;
                pVal = P;
            end

            outRows(end+1,:) = { ... %#ok<AGROW>
                subsetName, segid, thisROI, hemi, roiClass, ...
                var1, var2, n, rVal, pVal};
        end
    end
end

outTable = cell2table(outRows, 'VariableNames', { ...
    'roi_subset','segid','roi','hemi','roi_class', ...
    'metric_1','metric_2','n_subjects','pearson_r','p_value'});
end