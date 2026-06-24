function out = run_same_roi_voxelwise_volume_analysis(cfg)

requiredFields = {'caseRoot','subjectInfoCsv','roiMapFile','atlasDir','observedMapsRoot','outputRoot','minVoxelContributorCount','caseSpecs'};
for i = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{i})
        error('Missing cfg field: %s', requiredFields{i});
    end
end

    mkdir(cfg.outputRoot);

roiMap = read_roi_map_file(cfg.roiMapFile);
subjectInfo = readtable(cfg.subjectInfoCsv, 'TextType', 'string');
if ~ismember('roi', subjectInfo.Properties.VariableNames) || ~ismember('roi_vol_mm3', subjectInfo.Properties.VariableNames)
    error('Subject info table must contain roi and roi_vol_mm3 columns: %s', cfg.subjectInfoCsv);
end

subjectInfo.roi = string(subjectInfo.roi);
subjectInfo = subjectInfo(isfinite(subjectInfo.roi_vol_mm3), :);

[atlasVol, atlasHdr] = read_nifti_with_spm(fullfile(cfg.atlasDir, 'maxlabel.nii'));
[countVol, ~] = read_nifti_with_spm(fullfile(cfg.atlasDir, 'maxlabel_count.nii'));
if ~isequal(size(atlasVol), size(countVol))
    error('Atlas label and count volumes are not the same size.');
end

out = struct();
out.outputRoot = cfg.outputRoot;
out.caseResults = struct();
caseData = struct('name', {}, 'Tsame', {}, 'roiOrder', {}, 'volumeSummary', {}, 'voxelwiseTable', {}, 'comparisonTable', {});

for c = 1:numel(cfg.caseSpecs)
    caseSpec = cfg.caseSpecs(c);
    if ~isfile(caseSpec.sameRoiCsv)
        warning('Skipping missing same-ROI table: %s', caseSpec.sameRoiCsv);
        continue;
    end

    Tsame = readtable(caseSpec.sameRoiCsv, 'TextType', 'string');
    if ~ismember('roi', Tsame.Properties.VariableNames)
        error('same-ROI table is missing roi column: %s', caseSpec.sameRoiCsv);
    end

    roiNames = string(Tsame.roi);
    roiOrder = unique(roiNames, 'stable');
    caseOutDir = fullfile(cfg.outputRoot, caseSpec.name);
    mkdir(caseOutDir);

    volumeSummary = summarize_roi_volumes(subjectInfo, roiOrder);
    voxelwiseTable = build_voxelwise_table(roiOrder, cfg, atlasVol, countVol, roiMap, Tsame, caseSpec);
    comparisonTable = build_comparison_table(Tsame, voxelwiseTable, volumeSummary, caseSpec);

    voxelwiseCsv = fullfile(caseOutDir, 'same_roi_voxelwise_cross_metric_correlations.csv');
    volumeCsv = fullfile(caseOutDir, 'same_roi_volume_summary.csv');
    comparisonCsv = fullfile(caseOutDir, 'same_roi_volume_vs_voxelwise_comparison.csv');
    r1RatioPlotFile = fullfile(caseOutDir, 'same_roi_r1_ratio_comparison.png');
    r1IcvfPlotFile = fullfile(caseOutDir, 'same_roi_r1_icvf_comparison.png');
    ratioIcvfPlotFile = fullfile(caseOutDir, 'same_roi_ratio_icvf_comparison.png');
    legendFile = fullfile(caseOutDir, 'same_roi_group_legend.png');
    warningFile = fullfile(caseOutDir, 'same_roi_no_data_rois.txt');

    writetable(voxelwiseTable, voxelwiseCsv);
    writetable(volumeSummary, volumeCsv);
    writetable(comparisonTable, comparisonCsv);
    plot_volume_correlation_scatter(comparisonTable, caseSpec.name, r1RatioPlotFile, 'r_r1_ratio');
    plot_volume_correlation_scatter(comparisonTable, caseSpec.name, r1IcvfPlotFile, 'r_r1_icvf');
    plot_volume_correlation_scatter(comparisonTable, caseSpec.name, ratioIcvfPlotFile, 'r_ratio_icvf');
    save_group_legend(legendFile);
    write_no_data_report(caseSpec.name, comparisonTable, warningFile);

    out.caseResults.(caseSpec.name) = struct( ...
        'voxelwiseCsv', voxelwiseCsv, ...
        'volumeCsv', volumeCsv, ...
        'comparisonCsv', comparisonCsv, ...
        'r1RatioPlotFile', r1RatioPlotFile, ...
        'r1IcvfPlotFile', r1IcvfPlotFile, ...
        'ratioIcvfPlotFile', ratioIcvfPlotFile, ...
        'legendFile', legendFile, ...
        'warningFile', warningFile);

    caseData(end+1) = struct( ...
        'name', caseSpec.name, ...
        'Tsame', Tsame, ...
        'roiOrder', roiOrder, ...
        'volumeSummary', volumeSummary, ...
        'voxelwiseTable', voxelwiseTable, ...
        'comparisonTable', comparisonTable); %#ok<AGROW>

    fprintf('Saved same-ROI voxelwise volume analysis (%s) to:\n%s\n', caseSpec.name, caseOutDir);
end

if ~isempty(caseData)
    allOutDir = fullfile(cfg.outputRoot, 'all_regions');
    mkdir(allOutDir);

    allTsame = vertcat(caseData.Tsame);
    allRoiOrder = unique(string(allTsame.roi), 'stable');
    allVolumeSummary = summarize_roi_volumes(subjectInfo, allRoiOrder);
    allVoxelwiseTable = build_voxelwise_table(allRoiOrder, cfg, atlasVol, countVol, roiMap, allTsame, struct('name', 'all_regions'));
    allComparisonTable = build_comparison_table(allTsame, allVoxelwiseTable, allVolumeSummary, struct('name', 'all_regions'));

    allVoxelwiseCsv = fullfile(allOutDir, 'same_roi_voxelwise_cross_metric_correlations.csv');
    allVolumeCsv = fullfile(allOutDir, 'same_roi_volume_summary.csv');
    allComparisonCsv = fullfile(allOutDir, 'same_roi_volume_vs_voxelwise_comparison.csv');
    allR1RatioPlotFile = fullfile(allOutDir, 'same_roi_r1_ratio_comparison.png');
    allR1IcvfPlotFile = fullfile(allOutDir, 'same_roi_r1_icvf_comparison.png');
    allRatioIcvfPlotFile = fullfile(allOutDir, 'same_roi_ratio_icvf_comparison.png');
    allLegendFile = fullfile(allOutDir, 'same_roi_group_legend.png');
    allWarningFile = fullfile(allOutDir, 'same_roi_no_data_rois.txt');

    writetable(allVoxelwiseTable, allVoxelwiseCsv);
    writetable(allVolumeSummary, allVolumeCsv);
    writetable(allComparisonTable, allComparisonCsv);
    plot_volume_correlation_scatter(allComparisonTable, 'all_regions', allR1RatioPlotFile, 'r_r1_ratio');
    plot_volume_correlation_scatter(allComparisonTable, 'all_regions', allR1IcvfPlotFile, 'r_r1_icvf');
    plot_volume_correlation_scatter(allComparisonTable, 'all_regions', allRatioIcvfPlotFile, 'r_ratio_icvf');
    save_group_legend(allLegendFile);
    write_no_data_report('all_regions', allComparisonTable, allWarningFile);

    out.caseResults.all_regions = struct( ...
        'voxelwiseCsv', allVoxelwiseCsv, ...
        'volumeCsv', allVolumeCsv, ...
        'comparisonCsv', allComparisonCsv, ...
        'r1RatioPlotFile', allR1RatioPlotFile, ...
        'r1IcvfPlotFile', allR1IcvfPlotFile, ...
        'ratioIcvfPlotFile', allRatioIcvfPlotFile, ...
        'legendFile', allLegendFile, ...
        'warningFile', allWarningFile);

    fprintf('Saved same-ROI voxelwise volume analysis (all_regions) to:\n%s\n', allOutDir);
end

end

%% ========================================================================
function volumeSummary = summarize_roi_volumes(subjectInfo, roiOrder)

subjectRois = normalize_subject_roi_names(subjectInfo.roi);
meanVol = nan(numel(roiOrder), 1);
nSubjects = nan(numel(roiOrder), 1);

for i = 1:numel(roiOrder)
    roiMask = subjectRois == string(roiOrder(i));
    vols = subjectInfo.roi_vol_mm3(roiMask);
    meanVol(i) = mean(vols, 'omitnan');
    nSubjects(i) = nnz(isfinite(vols));
end

volumeSummary = table(roiOrder, meanVol, nSubjects, 'VariableNames', {'roi','mean_roi_vol_mm3','n_subjects'});

end

%% ========================================================================
function write_no_data_report(caseName, comparisonTable, warningFile)

noDataMask = isnan(comparisonTable.r_r1_ratio_voxelwise) | isnan(comparisonTable.r_r1_icvf_voxelwise) | isnan(comparisonTable.r_ratio_icvf_voxelwise) | ...
    comparisonTable.n_r1_ratio_voxelwise == 0 | comparisonTable.n_r1_icvf_voxelwise == 0 | comparisonTable.n_ratio_icvf_voxelwise == 0;
noDataRois = string(comparisonTable.roi(noDataMask));

fid = fopen(warningFile, 'w');
if fid == -1
    warning('Could not open warning log for writing: %s', warningFile);
    return;
end

fprintf(fid, 'No-data ROI report for %s\n', caseName);
fprintf(fid, 'Generated: %s\n\n', datestr(now));

if isempty(noDataRois)
    fprintf(fid, 'No ROIs with missing voxelwise values were found.\n');
    fprintf('No ROIs with missing voxelwise values were found for %s.\n', caseName);
else
    fprintf(fid, 'ROIs with missing voxelwise values or zero contributing voxels:\n');
    fprintf('ROIs with missing voxelwise values or zero contributing voxels for %s:\n', caseName);
    for i = 1:numel(noDataRois)
        fprintf(fid, '- %s\n', noDataRois(i));
        fprintf('- %s\n', noDataRois(i));
    end
end

fclose(fid);

end

%% ========================================================================
function roiNames = normalize_subject_roi_names(roiNames)

roiNames = string(roiNames);
roiNames = strtrim(roiNames);
roiNames = replace(roiNames, "ctx-lh-", "lh_");
roiNames = replace(roiNames, "ctx-rh-", "rh_");
roiNames = replace(roiNames, "Left-", "lh_");
roiNames = replace(roiNames, "Right-", "rh_");

end

%% ========================================================================
function voxelwiseTable = build_voxelwise_table(roiOrder, cfg, atlasVol, countVol, roiMap, Tsame, caseSpec)

pairPairs = { ...
    'r_r1_ratio', 'R1_vs_Ratio'; ...
    'r_r1_icvf', 'R1_vs_ICVF'; ...
    'r_ratio_icvf', 'Ratio_vs_ICVF'};

voxelwiseTable = table(roiOrder, 'VariableNames', {'roi'});

for p = 1:size(pairPairs, 1)
    pairCol = pairPairs{p, 1};
    obsName = pairPairs{p, 2};
    rhoPath = fullfile(cfg.observedMapsRoot, obsName, 'observed', sprintf('%s_rho.nii', obsName));
    if ~isfile(rhoPath)
        error('Missing observed voxelwise map: %s', rhoPath);
    end

    [rhoVol, ~] = read_nifti_with_spm(rhoPath);
    if ~isequal(size(rhoVol), size(atlasVol))
        error('Voxelwise map and atlas size mismatch for %s.', obsName);
    end

    rVals = nan(numel(roiOrder), 1);
    nVals = nan(numel(roiOrder), 1);

    for r = 1:numel(roiOrder)
        segId = roi_name_to_segid(roiOrder(r), roiMap);
        if isnan(segId)
            continue;
        end

        roiMask = atlasVol == segId & countVol >= cfg.minVoxelContributorCount;
        nVals(r) = nnz(roiMask);
        if nVals(r) > 0
            rVals(r) = mean(rhoVol(roiMask), 'omitnan');
        end
    end

    voxelwiseTable.(pairCol) = rVals;
    voxelwiseTable.(['n_' extractAfter(pairCol, 2)]) = nVals;
end

% Preserve the same column style as the same-ROI tables, with voxel counts instead of subject counts.
voxelwiseTable = voxelwiseTable(:, {'roi','r_r1_ratio','n_r1_ratio','r_r1_icvf','n_r1_icvf','r_ratio_icvf','n_ratio_icvf'});

end

%% ========================================================================
function comparisonTable = build_comparison_table(Tsame, voxelwiseTable, volumeSummary, caseSpec)

roiOrder = string(Tsame.roi);
[tfVox, idxVox] = ismember(roiOrder, string(voxelwiseTable.roi));
[tfVol, idxVol] = ismember(roiOrder, string(volumeSummary.roi));

comparisonTable = table(roiOrder, 'VariableNames', {'roi'});
comparisonTable.case_name = repmat(string(caseSpec.name), height(comparisonTable), 1);

allFields = {'r_r1_ratio','n_r1_ratio','r_r1_icvf','n_r1_icvf','r_ratio_icvf','n_ratio_icvf'};
corrFields = {'r_r1_ratio','r_r1_icvf','r_ratio_icvf'};
for i = 1:numel(allFields)
    comparisonTable.([allFields{i} '_same_roi']) = Tsame.(allFields{i});
    comparisonTable.([allFields{i} '_voxelwise']) = nan(height(comparisonTable), 1);
end
for i = 1:numel(corrFields)
    comparisonTable.([corrFields{i} '_delta']) = nan(height(comparisonTable), 1);
end

comparisonTable.mean_roi_vol_mm3 = nan(height(comparisonTable), 1);
comparisonTable.n_subjects = nan(height(comparisonTable), 1);

for r = 1:height(comparisonTable)
    if tfVox(r)
        vRow = idxVox(r);
        for i = 1:numel(allFields)
            comparisonTable.([allFields{i} '_voxelwise'])(r) = voxelwiseTable.(allFields{i})(vRow);
        end
        for i = 1:numel(corrFields)
            comparisonTable.([corrFields{i} '_delta'])(r) = comparisonTable.([corrFields{i} '_voxelwise'])(r) - comparisonTable.([corrFields{i} '_same_roi'])(r);
        end
    end
    if tfVol(r)
        volRow = idxVol(r);
        comparisonTable.mean_roi_vol_mm3(r) = volumeSummary.mean_roi_vol_mm3(volRow);
        comparisonTable.n_subjects(r) = volumeSummary.n_subjects(volRow);
    end
end

comparisonTable = movevars(comparisonTable, 'case_name', 'Before', 'roi');
comparisonTable = movevars(comparisonTable, 'mean_roi_vol_mm3', 'After', 'case_name');
comparisonTable = movevars(comparisonTable, 'n_subjects', 'After', 'mean_roi_vol_mm3');

end

%% ========================================================================
function plot_volume_correlation_scatter(T, caseName, outFile, metricField)

metricField = string(metricField);
sameField = metricField + "_same_roi";
voxelField = metricField + "_voxelwise";
if ~ismember(sameField, string(T.Properties.VariableNames)) || ~ismember(voxelField, string(T.Properties.VariableNames))
    error('Missing expected fields for %s.', metricField);
end

roiNames = string(T.roi);
groupNames = arrayfun(@roi_group_from_label, roiNames, 'UniformOutput', true);

markerSizes = scale_marker_sizes(T.mean_roi_vol_mm3, 28, 150);

f = figure('Color', 'w', 'Position', [120 120 720 620]);
ax = axes(f);
hold(ax, 'on');

corticalMask = groupNames == "cortical";
subcorticalMask = groupNames == "subcortical";

if any(corticalMask)
    scatter(ax, T.(sameField)(corticalMask), T.(voxelField)(corticalMask), markerSizes(corticalMask), ...
        'filled', 'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', 'LineWidth', 0.35, ...
        'MarkerFaceAlpha', 0.8, 'DisplayName', 'cortical');
end
if any(subcorticalMask)
    scatter(ax, T.(sameField)(subcorticalMask), T.(voxelField)(subcorticalMask), markerSizes(subcorticalMask), ...
        'filled', 'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', 'LineWidth', 0.35, ...
        'MarkerFaceAlpha', 0.8, 'DisplayName', 'subcortical');
end

plot(ax, [0 1], [0 1], 'k--', 'LineWidth', 1.2);
xlim(ax, [0 1]);
ylim(ax, [0 1]);
axis(ax, 'square');
box(ax, 'on');
ax.LineWidth = 1;
ax.XColor = 'k';
ax.YColor = 'k';
grid(ax, 'on');

switch metricField
    case "r_r1_ratio"
        metricTitle = 'R1-Ratio';
    case "r_r1_icvf"
        metricTitle = 'R1-ICVF';
    case "r_ratio_icvf"
        metricTitle = 'Ratio-ICVF';
    otherwise
        metricTitle = char(metricField);
end
xlabel(ax, sprintf('%s ROIwise correlation', metricTitle));
ylabel(ax, sprintf('%s voxelwise correlation', metricTitle));
title(ax, sprintf('%s | %s', caseName, metricTitle), 'Interpreter', 'none');

exportgraphics(f, outFile, 'Resolution', 220);
close(f);

end

%% ========================================================================
function save_group_legend(outFile)

fig = figure('Color', 'w', 'Position', [200 200 420 120]);
ax = axes(fig, 'Visible', 'off'); %#ok<LAXES>
hold(ax, 'on');

handles(1) = scatter(ax, nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("cortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'cortical'); %#ok<AGROW>
handles(2) = scatter(ax, nan, nan, 90, 'filled', 'MarkerFaceColor', group_color("subcortical"), 'MarkerEdgeColor', 'k', 'DisplayName', 'subcortical'); %#ok<AGROW>

legend(ax, handles, {'cortical', 'subcortical'}, 'Location', 'southoutside', 'Interpreter', 'none');
exportgraphics(fig, outFile, 'Resolution', 220);
close(fig);

end

%% ========================================================================
function rgb = group_color(groupName)

switch lower(string(groupName))
    case "cortical"
        rgb = [1.00 0.00 0.00];
    case "subcortical"
        rgb = [1.00 0.90 0.00];
    otherwise
        rgb = [0.50 0.50 0.50];
end

end

%% ========================================================================
function markerSizes = scale_marker_sizes(volumes, minSize, maxSize)

volumes = double(volumes);
markerSizes = repmat((minSize + maxSize) / 2, size(volumes));
validMask = isfinite(volumes) & volumes > 0;
if ~any(validMask)
    return;
end

validVolumes = volumes(validMask);
if max(validVolumes) == min(validVolumes)
    markerSizes(validMask) = (minSize + maxSize) / 2;
    return;
end

scaled = (validVolumes - min(validVolumes)) ./ (max(validVolumes) - min(validVolumes));
markerSizes(validMask) = minSize + scaled * (maxSize - minSize);

end

%% ========================================================================
function groupName = roi_group_from_label(roiName)

roiName = lower(string(roiName));
roiBase = regexprep(roiName, '^(lh_|rh_)', '');

subcorticalPrefixes = [ ...
    "accumbens-area", "caudate", "putamen", "pallidum", "amygdala", ...
    "ventraldc", "hippocampus", "thalamus", "cerebellum", "brain-stem", ...
    "csf", "choroid"];

if startsWith(roiBase, subcorticalPrefixes)
    groupName = "subcortical";
else
    groupName = "cortical";
end

end

%% ========================================================================
function segId = roi_name_to_segid(roiName, roiMap)

segId = NaN;
roiName = string(roiName);
roiStructNames = string({roiMap.StructName});

if startsWith(roiName, 'lh_') || startsWith(roiName, 'rh_')
    hemi = extractBefore(roiName, '_');
    suffix = extractAfter(roiName, '_');
    hemiWord = 'Left';
    if hemi == 'rh'
        hemiWord = 'Right';
    end

    candidates = ["ctx-" + hemi + "-" + lower(suffix), hemiWord + "-" + suffix];
else
    candidates = roiName;
end

for c = 1:numel(candidates)
    idx = find(strcmpi(roiStructNames, candidates(c)), 1, 'first');
    if ~isempty(idx)
        segId = roiMap(idx).SegId;
        return;
    end
end

end

%% ========================================================================
function roiMap = read_roi_map_file(roiMapFile)

fid = fopen(roiMapFile, 'r');
if fid == -1
    error('Could not open ROI map file: %s', roiMapFile);
end

data = textscan(fid, '%f %f %f %f %s', 'CommentStyle', '#', 'Delimiter', ' ', 'MultipleDelimsAsOne', true);
fclose(fid);

roiMap = struct('Index', num2cell(data{1}), 'SegId', num2cell(data{2}), 'NVoxels', num2cell(data{3}), 'Volume_mm3', num2cell(data{4}), 'StructName', cellstr(data{5}));

end

%% ========================================================================
function [V, hdr] = read_nifti_with_spm(filePath)

hdr = spm_vol(filePath);
V = spm_read_vols(hdr);

end