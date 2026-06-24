function out = run_precentral_subcortical_difference_analysis_flexible(summaryCsv, outDir, metricOrder, metricLabels, metricColors)
%RUN_PRECENTRAL_SUBCORTICAL_DIFFERENCE_ANALYSIS_FLEXIBLE
% Same as run_precentral_subcortical_difference_analysis, but supports
% arbitrary metric names in the summary table.

if nargin < 2 || isempty(outDir)
    outDir = fullfile(fileparts(summaryCsv), 'difference_analysis');
end

if ~isfile(summaryCsv)
    error('Summary CSV not found: %s', summaryCsv);
end

    mkdir(outDir);

T = readtable(summaryCsv);
requiredCols = {'subject','metric','region','median_value'};
for i = 1:numel(requiredCols)
    if ~ismember(requiredCols{i}, T.Properties.VariableNames)
        error('Summary table is missing required column: %s', requiredCols{i});
    end
end

if nargin < 3 || isempty(metricOrder)
    metricOrder = cellstr(unique(string(T.metric), 'stable'));
end
metricOrder = cellstr(string(metricOrder));

if nargin < 4 || isempty(metricLabels)
    metricLabels = metricOrder;
end
metricLabels = cellstr(string(metricLabels));

if nargin < 5 || isempty(metricColors)
    metricColors = lines(numel(metricOrder));
end

if numel(metricLabels) ~= numel(metricOrder)
    error('metricLabels must match metricOrder length.');
end
if size(metricColors,1) ~= numel(metricOrder)
    error('metricColors row count must match metricOrder length.');
end

regionStrings = string(T.region);
Tc = T(regionStrings == 'precentral', :);
Ts = T(regionStrings == 'subcortical', :);
if isempty(Tc) || isempty(Ts)
    error('Summary table must contain both precentral and subcortical rows.');
end

Tc = Tc(:, {'subject','metric','metric_label','median_value'});
Ts = Ts(:, {'subject','metric','metric_label','median_value'});
Tc.Properties.VariableNames{'median_value'} = 'cortical_median';
Ts.Properties.VariableNames{'median_value'} = 'subcortical_median';
Ts = removevars(Ts, 'metric_label');

subjectDiff = innerjoin(Tc, Ts, 'Keys', {'subject','metric'});
if isempty(subjectDiff)
    error('No subject-level cortical/subcortical pairs could be joined.');
end

subjectDiff.abs_diff = subjectDiff.subcortical_median - subjectDiff.cortical_median;
subjectDiff.rel_diff = subjectDiff.abs_diff ./ subjectDiff.cortical_median;
subjectDiff.rel_diff_pct = 100 * subjectDiff.rel_diff;
subjectDiff = sortrows(subjectDiff, {'metric','subject'});

subjectDiffCsv = fullfile(outDir, 'precentral_subcortical_subject_differences.csv');
writetable(subjectDiff, subjectDiffCsv);

summaryTbl = table();
summaryTbl.metric = string(metricOrder(:));
summaryTbl.metric_label = string(metricLabels(:));
summaryTbl.n_subjects = zeros(numel(metricOrder), 1);
summaryTbl.mean_cortical_median = nan(numel(metricOrder), 1);
summaryTbl.mean_subcortical_median = nan(numel(metricOrder), 1);
summaryTbl.mean_abs_diff = nan(numel(metricOrder), 1);
summaryTbl.median_abs_diff = nan(numel(metricOrder), 1);
summaryTbl.sd_abs_diff = nan(numel(metricOrder), 1);
summaryTbl.mean_rel_diff = nan(numel(metricOrder), 1);
summaryTbl.median_rel_diff = nan(numel(metricOrder), 1);
summaryTbl.sd_rel_diff = nan(numel(metricOrder), 1);
summaryTbl.mean_rel_diff_pct = nan(numel(metricOrder), 1);
summaryTbl.median_rel_diff_pct = nan(numel(metricOrder), 1);
summaryTbl.sd_rel_diff_pct = nan(numel(metricOrder), 1);

metricStrings = string(subjectDiff.metric);
for m = 1:numel(metricOrder)
    metricName = string(metricOrder{m});
    idx = metricStrings == metricName;
    if ~any(idx)
        continue
    end

    summaryTbl.n_subjects(m) = sum(idx);
    summaryTbl.mean_cortical_median(m) = mean(subjectDiff.cortical_median(idx), 'omitnan');
    summaryTbl.mean_subcortical_median(m) = mean(subjectDiff.subcortical_median(idx), 'omitnan');
    summaryTbl.mean_abs_diff(m) = mean(subjectDiff.abs_diff(idx), 'omitnan');
    summaryTbl.median_abs_diff(m) = median(subjectDiff.abs_diff(idx), 'omitnan');
    summaryTbl.sd_abs_diff(m) = std(subjectDiff.abs_diff(idx), 0, 'omitnan');
    summaryTbl.mean_rel_diff(m) = mean(subjectDiff.rel_diff(idx), 'omitnan');
    summaryTbl.median_rel_diff(m) = median(subjectDiff.rel_diff(idx), 'omitnan');
    summaryTbl.sd_rel_diff(m) = std(subjectDiff.rel_diff(idx), 0, 'omitnan');
    summaryTbl.mean_rel_diff_pct(m) = 100 * summaryTbl.mean_rel_diff(m);
    summaryTbl.median_rel_diff_pct(m) = 100 * summaryTbl.median_rel_diff(m);
    summaryTbl.sd_rel_diff_pct(m) = 100 * summaryTbl.sd_rel_diff(m);
end

summaryCsvOut = fullfile(outDir, 'precentral_subcortical_difference_summary.csv');
writetable(summaryTbl, summaryCsvOut);

plotFile = fullfile(outDir, 'precentral_subcortical_difference_distributions.png');
plot_difference_distributions(subjectDiff, plotFile, metricOrder, metricLabels, metricColors);

out = struct();
out.subjectDifferencesCsv = subjectDiffCsv;
out.summaryCsv = summaryCsvOut;
out.plotFile = plotFile;
out.subjectDifferences = subjectDiff;
out.summaryTable = summaryTbl;

fprintf('Saved subject-level differences:\n%s\n', subjectDiffCsv);
fprintf('Saved summary table:\n%s\n', summaryCsvOut);
fprintf('Saved plot:\n%s\n', plotFile);

end

function plot_difference_distributions(subjectDiff, plotFile, metricOrder, metricLabels, metricColors)
fig = figure('Color', 'w', 'Position', [100 100 1500 700]);
tiledlayout(2, 1, 'Padding', 'compact', 'TileSpacing', 'compact');

metricStrings = string(subjectDiff.metric);

nexttile;
plot_panel(subjectDiff.abs_diff, metricStrings, metricOrder, metricLabels, metricColors, 'Absolute difference', 'Subcortical - cortical');
yline(0, '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.0);

nexttile;
plot_panel(subjectDiff.rel_diff_pct, metricStrings, metricOrder, metricLabels, metricColors, 'Relative difference (%)', '100 x (Subcortical - cortical) / cortical');
yline(0, '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.0);

exportgraphics(fig, plotFile, 'Resolution', 300);
close(fig);
end

function plot_panel(values, metricStrings, metricOrder, metricLabels, metricColors, titleText, yLabelText)
hold on;

for m = 1:numel(metricOrder)
    metricName = string(metricOrder{m});
    idx = metricStrings == metricName & isfinite(values);
    if ~any(idx)
        continue
    end

    x = m * ones(sum(idx), 1);
    jitter = 0.08 * randn(sum(idx), 1);
    scatter(x + jitter, values(idx), 18, 'filled', ...
        'MarkerFaceColor', metricColors(m,:), ...
        'MarkerFaceAlpha', 0.35, ...
        'MarkerEdgeColor', metricColors(m,:) * 0.6, ...
        'MarkerEdgeAlpha', 0.25);

    if exist('boxchart', 'file') == 2
        boxchart(x, values(idx), ...
            'BoxFaceColor', metricColors(m,:), ...
            'BoxFaceAlpha', 0.25, ...
            'MarkerStyle', 'none', ...
            'LineWidth', 1.0);
    else
        boxplot(values(idx), x, 'Positions', m, 'Colors', metricColors(m,:), 'Symbol', '');
    end
end

title(titleText, 'FontWeight', 'bold');
xlabel('Metric');
ylabel(yLabelText);
set(gca, 'XTick', 1:numel(metricOrder), 'XTickLabel', metricLabels, 'FontName', 'Times New Roman');
grid on;
box on;
end