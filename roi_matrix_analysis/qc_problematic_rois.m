function qc_out = qc_problematic_rois(inFile,outDir,roiListToInspect,varargin)

if nargin < 3 || isempty(roiListToInspect)
    roiListToInspect = {'entorhinal','parahippocampal'};
end

p = inputParser;
p.addParameter('collapseHemispheres', true, @(x) islogical(x) || isnumeric(x));
p.addParameter('showFigures', false, @(x) islogical(x) || isnumeric(x));
p.parse(varargin{:});
collapseHemispheres = logical(p.Results.collapseHemispheres);
showFigures = logical(p.Results.showFigures);

origDefaultFigureVisible = get(0, 'DefaultFigureVisible');
figureVisCleanup = onCleanup(@() set(0, 'DefaultFigureVisible', origDefaultFigureVisible)); %#ok<NASGU>
if showFigures
    set(0, 'DefaultFigureVisible', 'on');
else
    set(0, 'DefaultFigureVisible', 'off');
end

qcDir = fullfile(outDir, 'QC_problematic_ROIs');
    mkdir(qcDir);

metricVars = {'r1','ratio','icvf'};
pairList = {
    'r1','ratio';
    'r1','icvf';
    'ratio','icvf'
    };

% -------------------------------------------------------------------------
% READ TABLE
% -------------------------------------------------------------------------
T = readtable(inFile);

requiredVars = {'subject','roi','hemi','roi_class','r1','ratio','icvf'};
for i = 1:numel(requiredVars)
    if ~ismember(requiredVars{i}, T.Properties.VariableNames)
        error('Missing required column: %s', requiredVars{i});
    end
end

% cortical only
T = T(strcmp(T.roi_class,'cortical'), :);

if isempty(T)
    error('No cortical rows found.');
end

% -------------------------------------------------------------------------
% Build ROI labels according to collapse mode
% -------------------------------------------------------------------------
T.base_roi = strip_hemi_from_roi_names(T.roi);
T.hemi_norm = normalize_hemi_label(T.hemi, T.roi);
T.qc_roi = strcat(T.hemi_norm, "_", string(T.base_roi));

if collapseHemispheres
    groupVars = {'subject','base_roi'};
    roiVarName = 'base_roi';
else
    groupVars = {'subject','qc_roi'};
    roiVarName = 'qc_roi';
end

Tb = groupsummary(T, groupVars, 'mean', metricVars);

for i = 1:numel(metricVars)
    oldName = ['mean_' metricVars{i}];
    if ismember(oldName, Tb.Properties.VariableNames)
        Tb.Properties.VariableNames{oldName} = metricVars{i};
    end
end

% -------------------------------------------------------------------------
% GLOBAL ROI QC SUMMARY
% -------------------------------------------------------------------------
allROIs = unique(Tb.(roiVarName), 'stable');
summaryRows = {};

for r = 1:numel(allROIs)
    thisROI = allROIs{r};
    Troi = Tb(strcmp(Tb.(roiVarName), thisROI), :);

    for m = 1:numel(metricVars)
        thisMetric = metricVars{m};
        x = Troi.(thisMetric);
        x = x(isfinite(x));

        n = numel(x);

        if isempty(x)
            mu = NaN;
            sd = NaN;
            cv = NaN;
            xMin = NaN;
            xMax = NaN;
            iqrVal = NaN;
        else
            mu = mean(x);
            sd = std(x);
            if abs(mu) < eps
                cv = NaN;
            else
                cv = sd / mu;
            end
            xMin = min(x);
            xMax = max(x);
            iqrVal = iqr(x);
        end

        summaryRows(end+1,:) = {thisROI, thisMetric, n, mu, sd, cv, xMin, xMax, iqrVal}; %#ok<AGROW>
    end
end

roiSummary = cell2table(summaryRows, 'VariableNames', ...
    {'roi','metric','n','mean','sd','cv','min','max','iqr'});

writetable(roiSummary, fullfile(qcDir,'roi_metric_summary.csv'));

% -------------------------------------------------------------------------
% PLOT ROI CV SUMMARY FOR ICVF
% -------------------------------------------------------------------------
plot_metric_roi_bar(roiSummary, 'icvf', 'cv', ...
    fullfile(qcDir,'roi_cv_icvf.png'), ...
    'ICVF coefficient of variation across ROIs');

plot_metric_roi_bar(roiSummary, 'icvf', 'sd', ...
    fullfile(qcDir,'roi_sd_icvf.png'), ...
    'ICVF standard deviation across ROIs');

% -------------------------------------------------------------------------
% INSPECT REQUESTED ROIS
% -------------------------------------------------------------------------
roiTargets = resolve_requested_rois(allROIs, roiListToInspect, collapseHemispheres);

qc_out = struct();
qc_out.qcDir = qcDir;
qc_out.roiSummary = roiSummary;
qc_out.collapseHemispheres = collapseHemispheres;
qc_out.roiTargets = roiTargets;

for r = 1:numel(roiTargets)

    thisROI = roiTargets{r};
    Troi = Tb(strcmp(Tb.(roiVarName), thisROI), :);

    if isempty(Troi)
        warning('ROI not found: %s', thisROI);
        continue;
    end

    roiSubDir = fullfile(qcDir, matlab.lang.makeValidName(thisROI));
    mkdir(roiSubDir);

    % save subject-level values
    subjTable = Troi(:, [{'subject',roiVarName}, metricVars]);
    writetable(subjTable, fullfile(roiSubDir, sprintf('%s_subject_values.csv', thisROI)));

    % histograms + boxplots
    for m = 1:numel(metricVars)
        thisMetric = metricVars{m};
        x = Troi.(thisMetric);

        f = figure('Color','w','Position',[100 100 1000 400]);

        subplot(1,2,1);
        histogram(x(isfinite(x)));
        xlabel(thisMetric);
        ylabel('Count');
        title(sprintf('%s: histogram of %s', thisROI, thisMetric), 'Interpreter','none');

        subplot(1,2,2);
        boxplot(x);
        ylabel(thisMetric);
        title(sprintf('%s: boxplot of %s', thisROI, thisMetric), 'Interpreter','none');

        saveas(f, fullfile(roiSubDir, sprintf('%s_%s_distribution.png', thisROI, thisMetric)));
        close(f);
    end

    % scatter plots + leave-one-out analysis
    looRows = {};
    corrRows = {};

    for p = 1:size(pairList,1)

        var1 = pairList{p,1};
        var2 = pairList{p,2};

        x = Troi.(var1);
        y = Troi.(var2);
        subj = Troi.subject;

        keep = isfinite(x) & isfinite(y);
        xk = x(keep);
        yk = y(keep);
        subjk = subj(keep);

        if numel(xk) >= 3
            [rFull, pFull] = corr(xk, yk, 'Type','Pearson');
        else
            rFull = NaN;
            pFull = NaN;
        end

        corrRows(end+1,:) = {thisROI, var1, var2, numel(xk), rFull, pFull}; %#ok<AGROW>

        % scatter with labels
        f = figure('Color','w','Position',[100 100 700 600]);
        scatter(xk, yk, 50, 'filled');
        xlabel(var1);
        ylabel(var2);
        title(sprintf('%s: %s vs %s (r = %.3f)', thisROI, var1, var2, rFull), ...
            'Interpreter','none');
        grid on;
        hold on;

        for s = 1:numel(xk)
            text(xk(s), yk(s), ['  ' char(subjk{s})], 'FontSize', 8, 'Interpreter','none');
        end

        saveas(f, fullfile(roiSubDir, sprintf('%s_scatter_%s_vs_%s.png', thisROI, var1, var2)));
        close(f);

        % leave-one-out influence
        n = numel(xk);
        looR = nan(n,1);
        looP = nan(n,1);
        deltaR = nan(n,1);

        for s = 1:n
            keep2 = true(n,1);
            keep2(s) = false;

            if sum(keep2) >= 3
                [rLoo, pLoo] = corr(xk(keep2), yk(keep2), 'Type','Pearson');
            else
                rLoo = NaN;
                pLoo = NaN;
            end

            looR(s) = rLoo;
            looP(s) = pLoo;
            deltaR(s) = abs(rLoo - rFull);

            looRows(end+1,:) = { ...
                thisROI, var1, var2, char(subjk{s}), rFull, rLoo, deltaR(s), pFull, pLoo}; %#ok<AGROW>
        end

        % plot subject influence
        f = figure('Color','w','Position',[100 100 900 500]);

        subplot(1,2,1);
        bar(looR);
        hold on;
        yline(rFull, '--');
        set(gca, 'XTick', 1:n, 'XTickLabel', subjk, 'XTickLabelRotation', 90);
        ylabel('Leave-one-out r');
        title(sprintf('%s: LOO r for %s vs %s', thisROI, var1, var2), 'Interpreter','none');

        subplot(1,2,2);
        bar(deltaR);
        set(gca, 'XTick', 1:n, 'XTickLabel', subjk, 'XTickLabelRotation', 90);
        ylabel('|r_{LOO} - r_{full}|');
        title(sprintf('%s: subject influence for %s vs %s', thisROI, var1, var2), 'Interpreter','none');

        saveas(f, fullfile(roiSubDir, sprintf('%s_LOO_%s_vs_%s.png', thisROI, var1, var2)));
        close(f);
    end

    corrTable = cell2table(corrRows, 'VariableNames', ...
        {'roi','metric_1','metric_2','n','pearson_r','p_value'});
    writetable(corrTable, fullfile(roiSubDir, sprintf('%s_pairwise_correlations.csv', thisROI)));

    looTable = cell2table(looRows, 'VariableNames', ...
        {'roi','metric_1','metric_2','left_out_subject','r_full','r_loo','delta_r','p_full','p_loo'});
    writetable(looTable, fullfile(roiSubDir, sprintf('%s_leave_one_out.csv', thisROI)));

    % outlier z-score flags per metric
    outlierRows = {};
    for m = 1:numel(metricVars)
        thisMetric = metricVars{m};
        x = Troi.(thisMetric);
        subj = Troi.subject;

        mu = mean(x, 'omitnan');
        sd = std(x, 'omitnan');

        if sd > 0
            z = (x - mu) ./ sd;
        else
            z = nan(size(x));
        end

        for s = 1:numel(x)
            outlierRows(end+1,:) = {thisROI, char(subj{s}), thisMetric, x(s), z(s), abs(z(s)) > 2.5}; %#ok<AGROW>
        end
    end

    outlierTable = cell2table(outlierRows, 'VariableNames', ...
        {'roi','subject','metric','value','zscore','flag_abs_z_gt_2p5'});
    writetable(outlierTable, fullfile(roiSubDir, sprintf('%s_subject_outlier_flags.csv', thisROI)));

    qc_out.(matlab.lang.makeValidName(thisROI)).subjectValues = subjTable;
    qc_out.(matlab.lang.makeValidName(thisROI)).corrTable = corrTable;
    qc_out.(matlab.lang.makeValidName(thisROI)).looTable = looTable;
    qc_out.(matlab.lang.makeValidName(thisROI)).outlierTable = outlierTable;
end

% -------------------------------------------------------------------------
% SUMMARY OF "MOST INFLUENTIAL" SUBJECTS
% -------------------------------------------------------------------------
make_global_influence_summary(qcDir, roiTargets);

fprintf('QC outputs saved to:\n%s\n', qcDir);

end

function roiTargets = resolve_requested_rois(allROIs, roiListToInspect, collapseHemispheres)

allROIs = cellstr(string(allROIs));
requested = cellstr(string(roiListToInspect));
roiTargets = {};

if collapseHemispheres
    for i = 1:numel(requested)
        thisReq = requested{i};
        idx = find(strcmpi(allROIs, thisReq), 1, 'first');
        if ~isempty(idx)
            roiTargets{end+1} = allROIs{idx}; %#ok<AGROW>
        else
            warning('Requested ROI not found in collapsed set: %s', thisReq);
        end
    end
    return;
end

for i = 1:numel(requested)
    thisReq = lower(string(requested{i}));

    if startsWith(thisReq, "lh_") || startsWith(thisReq, "rh_") || startsWith(thisReq, "mid_")
        idx = find(strcmpi(allROIs, char(thisReq)), 1, 'first');
        if ~isempty(idx)
            roiTargets{end+1} = allROIs{idx}; %#ok<AGROW>
        else
            warning('Requested hemisphere ROI not found: %s', thisReq);
        end
        continue;
    end

    matchMask = endsWith(lower(string(allROIs)), "_" + thisReq);
    matched = allROIs(matchMask);
    if isempty(matched)
        warning('Requested ROI base name not found in hemisphere-separated set: %s', thisReq);
    else
        roiTargets = [roiTargets; matched(:)']; %#ok<AGROW>
    end
end

if isempty(roiTargets)
    roiTargets = requested;
else
    roiTargets = unique(roiTargets, 'stable');
end

end

function baseROI = strip_hemi_from_roi_names(roiNames)

baseROI = roiNames;

if isstring(baseROI)
    baseROI = cellstr(baseROI);
end

baseROI = regexprep(baseROI, '^ctx-lh-', '');
baseROI = regexprep(baseROI, '^ctx-rh-', '');
baseROI = regexprep(baseROI, '^lh_', '');
baseROI = regexprep(baseROI, '^rh_', '');
baseROI = regexprep(baseROI, '^Left-', '');
baseROI = regexprep(baseROI, '^Right-', '');

end

function hemiNorm = normalize_hemi_label(hemiVals, roiVals)

hemiNorm = strings(numel(roiVals),1);

for i = 1:numel(roiVals)
    h = lower(string(hemiVals(i)));
    r = lower(string(roiVals(i)));

    if startsWith(h, "lh") || contains(h, "left") || startsWith(r, "ctx-lh-") || startsWith(r, "lh_") || startsWith(r, "left-")
        hemiNorm(i) = "lh";
    elseif startsWith(h, "rh") || contains(h, "right") || startsWith(r, "ctx-rh-") || startsWith(r, "rh_") || startsWith(r, "right-")
        hemiNorm(i) = "rh";
    else
        hemiNorm(i) = "mid";
    end
end

hemiNorm = cellstr(hemiNorm);

end

function plot_metric_roi_bar(roiSummary, metricName, valueName, outFile, figTitle)

idx = strcmp(roiSummary.metric, metricName);
T = roiSummary(idx,:);

[~,ord] = sort(T.(valueName), 'descend', 'MissingPlacement','last');
T = T(ord,:);

f = figure('Color','w','Position',[100 100 1000 500]);
bar(T.(valueName));
set(gca, ...
    'XTick', 1:height(T), ...
    'XTickLabel', T.roi, ...
    'XTickLabelRotation', 90, ...
    'TickLabelInterpreter','none');
ylabel(valueName);
title(figTitle, 'Interpreter','none');
grid on;

saveas(f, outFile);
close(f);

end

function make_global_influence_summary(qcDir, roiListToInspect)

allRows = {};

for r = 1:numel(roiListToInspect)
    thisROI = roiListToInspect{r};
    roiSubDir = fullfile(qcDir, matlab.lang.makeValidName(thisROI));
    inFile = fullfile(roiSubDir, sprintf('%s_leave_one_out.csv', thisROI));

    if ~exist(inFile, 'file')
        continue;
    end

    T = readtable(inFile);

    for i = 1:height(T)
        allRows(end+1,:) = { ...
            T.roi{i}, ...
            T.metric_1{i}, ...
            T.metric_2{i}, ...
            T.left_out_subject{i}, ...
            T.delta_r(i)}; %#ok<AGROW>
    end
end

if isempty(allRows)
    return;
end

Tall = cell2table(allRows, 'VariableNames', ...
    {'roi','metric_1','metric_2','subject','delta_r'});

writetable(Tall, fullfile(qcDir, 'global_leave_one_out_influence.csv'));

% largest influence rows
[~,ord] = sort(Tall.delta_r, 'descend', 'MissingPlacement','last');
Top = Tall(ord,:);
nKeep = min(30, height(Top));
Top = Top(1:nKeep,:);

writetable(Top, fullfile(qcDir, 'top30_most_influential_cases.csv'));

end