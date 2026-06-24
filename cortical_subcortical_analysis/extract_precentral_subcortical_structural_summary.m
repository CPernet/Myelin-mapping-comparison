function out = extract_precentral_subcortical_structural_summary(cfg)
%EXTRACT_PRECENTRAL_SUBCORTICAL_STRUCTURAL_SUMMARY
% Extract precentral/subcortical voxel intensity summaries from copied +
% ACPC-coregistered raw T1w/T2w structural images.
%
% Uses the same output schema as extract_precentral_subcortical_metric_summary.

requiredFields = { ...
    'labelRootDir','labelPattern', ...
    'coregLogCsv', ...
    'outDir','roiMapFile'};
for i = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{i})
        error('Missing cfg field: %s', requiredFields{i});
    end
end

if ~isfield(cfg, 'subjectWhitelist') || isempty(cfg.subjectWhitelist)
    cfg.subjectWhitelist = strings(0,1);
end

if ~isfield(cfg, 'saveQCPlots') || isempty(cfg.saveQCPlots)
    cfg.saveQCPlots = true;
end
if ~isfield(cfg, 'qcSubjectIDs') || isempty(cfg.qcSubjectIDs)
    cfg.qcSubjectIDs = {};
end

if ~isfield(cfg, 'useC1ForCorticalROIs') || isempty(cfg.useC1ForCorticalROIs)
    cfg.useC1ForCorticalROIs = false;
end
if ~isfield(cfg, 'c1Threshold') || isempty(cfg.c1Threshold)
    cfg.c1Threshold = 0.4;
end
if ~isfield(cfg, 'erodeSubcorticalROIs') || isempty(cfg.erodeSubcorticalROIs)
    cfg.erodeSubcorticalROIs = false;
end
if ~isfield(cfg, 'numErosionLayers') || isempty(cfg.numErosionLayers)
    cfg.numErosionLayers = 1;
end
if cfg.useC1ForCorticalROIs
    if ~isfield(cfg, 'c1RootDir') || ~isfield(cfg, 'c1Pattern')
        error('When useC1ForCorticalROIs=true, cfg.c1RootDir and cfg.c1Pattern must be provided.');
    end
end

    mkdir(cfg.outDir);
summaryDir = fullfile(cfg.outDir, 'summary_tables');
qcDir = fullfile(cfg.outDir, 'qc_subject_distributions');
    mkdir(summaryDir);
if cfg.saveQCPlots && ~isfolder(qcDir)
    mkdir(qcDir);
end

if ~isfile(cfg.coregLogCsv)
    error('Coregistration log CSV not found: %s', cfg.coregLogCsv);
end

roiMap = read_roi_map(cfg.roiMapFile);
precentralSegIds = lookup_segids(roiMap, {'ctx-lh-precentral', 'ctx-rh-precentral'});
subcorticalSegIds = lookup_segids(roiMap, { ...
    'Left-Thalamus', 'Left-Putamen', 'Left-Pallidum', ...
    'Right-Thalamus', 'Right-Putamen', 'Right-Pallidum'});
if isempty(precentralSegIds)
    error('Could not find precentral labels in %s', cfg.roiMapFile);
end
if isempty(subcorticalSegIds)
    error('Could not find thalamus/pallidum/putamen labels in %s', cfg.roiMapFile);
end

Tcoreg = read_coreg_log_csv(cfg.coregLogCsv);
Tcoreg = canonicalize_coreg_log_columns(Tcoreg);

Tcoreg = Tcoreg(strcmpi(string(Tcoreg.status), "ok"), :);
if ~isempty(cfg.subjectWhitelist)
    Tcoreg = Tcoreg(ismember(string(Tcoreg.subject), string(cfg.subjectWhitelist)), :);
end

if isempty(Tcoreg)
    error('No eligible coregistered subjects after status/whitelist filtering.');
end

allRows = table();
qcSubjectsSaved = strings(0,1);

for s = 1:height(Tcoreg)
    subjectID = char(string(Tcoreg.subject(s)));
    fprintf('[struct-summary] %d/%d %s\n', s, height(Tcoreg), subjectID);

    labelFile = find_subject_file(cfg.labelRootDir, subjectID, cfg.labelPattern);
    if isempty(labelFile)
        warning('Missing label file for %s. Skipping subject.', subjectID);
        continue
    end

    t1File = char(string(Tcoreg.coreg_t1w(s)));
    t2File = char(string(Tcoreg.coreg_t2w(s)));
    if ~isfile(t1File) || ~isfile(t2File)
        warning('Missing coregistered structural file(s) for %s. Skipping.', subjectID);
        continue
    end

    [labelImg, ~] = read_nifti_with_spm(labelFile);
    [t1Img, ~] = read_nifti_with_spm(t1File);
    [t2Img, ~] = read_nifti_with_spm(t2File);

    labelImg = round(double(labelImg));
    t1Img = double(t1Img);
    t2Img = double(t2Img);

    if cfg.useC1ForCorticalROIs
        c1File = find_subject_file(cfg.c1RootDir, subjectID, cfg.c1Pattern);
        if isempty(c1File)
            warning('Missing c1 file for %s while thresholding is enabled. Skipping.', subjectID);
            continue
        end
        [c1Img, ~] = read_nifti_with_spm(c1File);
        c1Img = double(c1Img);
    else
        c1Img = [];
    end

    if ~isequal(size(labelImg), size(t1Img), size(t2Img))
        warning('Image size mismatch for %s. Skipping.', subjectID);
        continue
    end
    if cfg.useC1ForCorticalROIs && ~isequal(size(labelImg), size(c1Img))
        warning('c1 size mismatch for %s. Skipping.', subjectID);
        continue
    end

    regionDefs = struct( ...
        'name', {'precentral', 'subcortical'}, ...
        'segIds', {precentralSegIds, subcorticalSegIds}, ...
        'color', {[0.17 0.51 0.23], [0.35 0.51 0.71]}); %#ok<NASGU>

    metrics = struct( ...
        'name', {'t1w_rawcoreg', 't2w_rawcoreg'}, ...
        'label', {'T1w(raw->ACPC)', 'T2w(raw->ACPC)'}, ...
        'img', {t1Img, t2Img});

    qcMetricValues = struct();

    for m = 1:numel(metrics)
        metricName = metrics(m).name;
        metricLabel = metrics(m).label;
        metricImg = metrics(m).img;

        for r = 1:numel(regionDefs)
            regionName = regionDefs(r).name;
            regionMask = ismember(labelImg, regionDefs(r).segIds);

            if cfg.useC1ForCorticalROIs && strcmp(regionName, 'precentral')
                regionMask = regionMask & (c1Img >= cfg.c1Threshold);
            end

            if cfg.erodeSubcorticalROIs && strcmp(regionName, 'subcortical')
                for eLayer = 1:cfg.numErosionLayers
                    if ~any(regionMask(:))
                        break;
                    end
                    boundary = bwperim(regionMask);
                    regionMask = regionMask & ~boundary;
                end
            end

            values = metricImg(regionMask);
            values = values(isfinite(values));
            stats = metric_summary_stats(values);

            newRow = table( ...
                string(subjectID), ...
                string(metricName), ...
                string(metricLabel), ...
                string(regionName), ...
                numel(values), ...
                stats.meanValue, ...
                stats.medianValue, ...
                stats.stdValue, ...
                stats.varValue, ...
                'VariableNames', {'subject', 'metric', 'metric_label', 'region', 'n_voxels', 'mean_value', 'median_value', 'std_value', 'var_value'});
            allRows = [allRows; newRow]; %#ok<AGROW>

            qcMetricValues.(metricName).(regionName) = values(:); %#ok<STRNU>
        end
    end

    if cfg.saveQCPlots && should_save_qc_subject(subjectID, qcSubjectsSaved, cfg.qcSubjectIDs)
        qcFile = fullfile(qcDir, sprintf('%s_precentral_vs_subcortical_distributions_structural.png', subjectID));
        plot_subject_qc_distributions(qcMetricValues, qcFile);
        qcSubjectsSaved(end+1,1) = string(subjectID); %#ok<AGROW>
    end
end

if isempty(allRows)
    error('No structural subject-level summary rows were generated.');
end

suffix = '_structural';
if cfg.useC1ForCorticalROIs || cfg.erodeSubcorticalROIs
    suffix = '_structural_thresholded';
end
summaryCsv = fullfile(summaryDir, ['precentral_subcortical_metric_summary' suffix '.csv']);
writetable(allRows, summaryCsv);

out = struct();
out.summaryCsv = summaryCsv;
out.summaryDir = summaryDir;
out.qcDir = qcDir;
out.subjectTable = allRows;

fprintf('\nSaved structural summary:\n%s\n', summaryCsv);

end

function T = canonicalize_coreg_log_columns(T)
requiredCoregCols = {'subject','status','coreg_t1w','coreg_t2w'};
for i = 1:numel(requiredCoregCols)
    colName = requiredCoregCols{i};
    actualIdx = find_table_column_index(T, colName);
    if isempty(actualIdx)
        error('Coreg log missing required column: %s. Available columns: %s', ...
            colName, strjoin(string(T.Properties.VariableNames), ', '));
    end
    if ~strcmp(T.Properties.VariableNames{actualIdx}, colName)
        T.Properties.VariableNames{actualIdx} = colName;
    end
end
end

function T = read_coreg_log_csv(filePath)
text = fileread(filePath);
lines = splitlines(string(text));
lines = lines(strlength(strtrim(lines)) > 0);
if isempty(lines)
    error('Coreg log CSV is empty: %s', filePath);
end

headerParts = regexp(char(lines(1)), ',', 'split');
headerParts = cellfun(@strtrim, headerParts, 'UniformOutput', false);
nCols = numel(headerParts);

dataRows = max(numel(lines) - 1, 0);
data = cell(dataRows, nCols);
for r = 2:numel(lines)
    parts = regexp(char(lines(r)), ',', 'split');
    if numel(parts) < nCols
        parts(end+1:nCols) = {''};
    elseif numel(parts) > nCols
        parts = parts(1:nCols);
    end
    data(r-1, :) = parts;
end

varNames = matlab.lang.makeValidName(headerParts, 'ReplacementStyle', 'delete');
T = cell2table(data, 'VariableNames', varNames);
end

function actualIdx = find_table_column_index(T, wantedName)
actualIdx = [];
varNames = string(T.Properties.VariableNames);
matchIdx = find(lower(strtrim(varNames)) == lower(strtrim(string(wantedName))), 1, 'first');
if ~isempty(matchIdx)
    actualIdx = matchIdx;
end
end

function saveQC = should_save_qc_subject(subjectID, qcSubjectsSaved, qcSubjectIDs)
if ~isempty(qcSubjectIDs)
    saveQC = any(strcmp(string(subjectID), string(qcSubjectIDs)));
else
    saveQC = numel(qcSubjectsSaved) < 2;
end
end

function plot_subject_qc_distributions(qcMetricValues, outFile)
metrics = {'t1w_rawcoreg', 't2w_rawcoreg'};
metricLabels = {'T1w(raw->ACPC)', 'T2w(raw->ACPC)'};
colors = struct('precentral', [0.17 0.51 0.23], 'subcortical', [0.35 0.51 0.71]);

fig = figure('Color', 'w', 'Position', [100 100 1050 420]);
tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

for m = 1:numel(metrics)
    metricName = metrics{m};
    nexttile;

    precentralVals = qcMetricValues.(metricName).precentral;
    subcorticalVals = qcMetricValues.(metricName).subcortical;

    if isempty(precentralVals) || isempty(subcorticalVals)
        axis off;
        title(sprintf('%s (insufficient data)', metricLabels{m}));
        continue
    end

    hold on;
    histogram(precentralVals, 'Normalization', 'pdf', 'FaceColor', colors.precentral, 'FaceAlpha', 0.28, 'EdgeColor', 'none');
    histogram(subcorticalVals, 'Normalization', 'pdf', 'FaceColor', colors.subcortical, 'FaceAlpha', 0.28, 'EdgeColor', 'none');
    xline(median(precentralVals), '--', 'Color', colors.precentral, 'LineWidth', 1.2);
    xline(median(subcorticalVals), '--', 'Color', colors.subcortical, 'LineWidth', 1.2);
    title(metricLabels{m}, 'FontWeight', 'bold');
    xlabel('Voxel intensity');
    ylabel('Density');
    legend({'Precentral', 'Subcortical'}, 'Location', 'best');
    box on;
    set(gca, 'FontName', 'Times New Roman');
end

sgtitle('Structural voxel intensity distributions', 'FontWeight', 'bold');
exportgraphics(fig, outFile, 'Resolution', 300);
close(fig);
end

function roiMap = read_roi_map(filename)
fid = fopen(filename, 'r');
if fid == -1
    error('Could not open ROI map file: %s', filename);
end

segIDs = [];
names = {};
while ~feof(fid)
    line = strtrim(fgetl(fid));
    if isempty(line) || startsWith(line, '#')
        continue
    end

    parts = strsplit(line);
    if numel(parts) < 5
        continue
    end

    segID = str2double(parts{2});
    roiName = strjoin(parts(5:end), ' ');
    if ~isnan(segID)
        segIDs(end+1,1) = segID; %#ok<AGROW>
        names{end+1,1} = roiName; %#ok<AGROW>
    end
end
fclose(fid);

roiMap = table(segIDs, names, 'VariableNames', {'SegId', 'StructName'});
end

function segIds = lookup_segids(roiMap, roiNames)
roiNames = string(roiNames);
allNames = string(roiMap.StructName);
segIds = roiMap.SegId(ismember(allNames, roiNames));
end

function stats = metric_summary_stats(vals)
vals = vals(isfinite(vals));
stats = struct('meanValue', NaN, 'medianValue', NaN, 'stdValue', NaN, 'varValue', NaN);
if isempty(vals)
    return
end

stats.meanValue = mean(vals, 'omitnan');
stats.medianValue = median(vals, 'omitnan');
stats.stdValue = std(vals, 0, 'omitnan');
stats.varValue = var(vals, 0, 'omitnan');
end

function filePath = find_subject_file(rootDir, subjectID, pattern)
filePath = '';
if iscell(pattern)
    patterns = pattern;
elseif isstring(pattern)
    patterns = cellstr(pattern(:));
else
    patterns = {pattern};
end

for p = 1:numel(patterns)
    thisPattern = patterns{p};
    if isempty(thisPattern)
        continue
    end

    cand = dir(fullfile(rootDir, subjectID, '**', ['*' thisPattern]));
    if ~isempty(cand)
        filePath = fullfile(cand(1).folder, cand(1).name);
        return
    end

    cand = dir(fullfile(rootDir, '**', ['*' thisPattern]));
    for i = 1:numel(cand)
        fullPath = fullfile(cand(i).folder, cand(i).name);
        if contains(fullPath, subjectID)
            filePath = fullPath;
            return
        end
    end
end
end

function [V, hdr] = read_nifti_with_spm(filename)
if endsWith(filename, '.gz')
    tmpDir = tempname;
    mkdir(tmpDir);
    tmp = gunzip(filename, tmpDir);
    filename = tmp{1};
    c = onCleanup(@() cleanup_temp_dir(tmpDir)); %#ok<NASGU>
end
hdr = spm_vol(filename);
V = spm_read_vols(hdr);
end

function cleanup_temp_dir(tmpDir)
if exist(tmpDir, 'dir')
    rmdir(tmpDir, 's');
end
end