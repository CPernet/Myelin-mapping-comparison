function out = extract_precentral_subcortical_metric_summary(cfg)
%EXTRACT_PRECENTRAL_SUBCORTICAL_METRIC_SUMMARY
% Extract summary statistics for cortical precentral and combined
% subcortical (thalamus/pallidum/putamen) voxel intensities per subject.
%
% The function writes a compact CSV with mean/median/std/variance/voxel count
% per subject, metric, and region, without caching full voxel arrays.
% Supports optional cortical c1-thresholding and subcortical erosion.

requiredFields = { ...
    'labelRootDir','labelPattern', ...
    'r1RootDir','r1Pattern', ...
    'ratioRootDir','ratioPattern', ...
    'noddiRootDir','noddiICVFPattern', ...
    'outDir','roiMapFile'};

for i = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{i})
        error('Missing cfg field: %s', requiredFields{i});
    end
end

if ~isfield(cfg, 'saveQCPlots') || isempty(cfg.saveQCPlots)
    cfg.saveQCPlots = true;
end

if ~isfield(cfg, 'qcSubjectIDs') || isempty(cfg.qcSubjectIDs)
    cfg.qcSubjectIDs = {};
end

    % Threshold/erosion defaults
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

labelFiles = dir(fullfile(cfg.labelRootDir, 'sub-*', 'anat', ['*' cfg.labelPattern]));
if isempty(labelFiles)
    error('No label files found under %s', cfg.labelRootDir);
end

metrics = struct( ...
    'name', {'r1', 'ratio', 'icvf'}, ...
    'label', {'R1', 'Ratio', 'ICVF'}, ...
    'rootField', {'r1RootDir', 'ratioRootDir', 'noddiRootDir'}, ...
    'patternField', {'r1Pattern', 'ratioPattern', 'noddiICVFPattern'});

allRows = table();
qcSubjectsSaved = strings(0,1);

fprintf('Found %d label files\n', numel(labelFiles));

for s = 1:numel(labelFiles)
    labelFile = fullfile(labelFiles(s).folder, labelFiles(s).name);
    [subjectAnat, ~] = fileparts(labelFiles(s).folder);
    [~, subjectID] = fileparts(subjectAnat);

    fprintf('\nProcessing subject %d/%d: %s\n', s, numel(labelFiles), subjectID);

    r1File = find_subject_file(cfg.r1RootDir, subjectID, cfg.r1Pattern);
    ratioFile = find_subject_file(cfg.ratioRootDir, subjectID, cfg.ratioPattern);
    icvfFile = find_subject_file(cfg.noddiRootDir, subjectID, cfg.noddiICVFPattern);

    if isempty(r1File) || isempty(ratioFile) || isempty(icvfFile)
        warning('Missing one or more metric files for %s. Skipping subject.', subjectID);
        continue
    end

    [labelImg, labelHdr] = read_nifti_with_spm(labelFile);
    [r1Img, ~] = read_nifti_with_spm(r1File);
    [ratioImg, ~] = read_nifti_with_spm(ratioFile);
    [icvfImg, ~] = read_nifti_with_spm(icvfFile);

    labelImg = round(double(labelImg));
    r1Img = double(r1Img);
    ratioImg = double(ratioImg);
    icvfImg = double(icvfImg);

    % Load c1 if thresholding of cortical ROIs requested
    if cfg.useC1ForCorticalROIs
        c1File = find_subject_file(cfg.c1RootDir, subjectID, cfg.c1Pattern);
        if isempty(c1File)
            warning('Missing c1 file for %s. Skipping subject (threshold requested).', subjectID);
            continue
        end
        [c1Img, ~] = read_nifti_with_spm(c1File);
        c1Img = double(c1Img);
    else
        c1Img = [];
    end

    if ~isequal(size(labelImg), size(r1Img), size(ratioImg), size(icvfImg))
        warning('Image size mismatch for %s. Skipping subject.', subjectID);
        continue
    end

    regionDefs = struct( ...
        'name', {'precentral', 'subcortical'}, ...
        'segIds', {precentralSegIds, subcorticalSegIds}, ...
        'color', {[0.17 0.51 0.23], [0.35 0.51 0.71]});

    qcMetricValues = struct();

    for m = 1:numel(metrics)
        metricName = metrics(m).name;
        metricLabel = metrics(m).label;
        switch metricName
            case 'r1'
                metricImg = r1Img;
            case 'ratio'
                metricImg = ratioImg;
            case 'icvf'
                metricImg = icvfImg;
            otherwise
                error('Unsupported metric: %s', metricName);
        end

        for r = 1:numel(regionDefs)
            regionName = regionDefs(r).name;
            regionMask = ismember(labelImg, regionDefs(r).segIds);

                % Apply cortical thresholding if requested (for precentral)
                if cfg.useC1ForCorticalROIs && strcmp(regionName, 'precentral')
                    regionMask = regionMask & (c1Img >= cfg.c1Threshold);
                end

                % Apply subcortical erosion if requested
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
        qcFile = fullfile(qcDir, sprintf('%s_precentral_vs_subcortical_distributions.png', subjectID));
        plot_subject_qc_distributions(subjectID, qcMetricValues, regionDefs, qcFile);
        qcSubjectsSaved(end+1,1) = string(subjectID); %#ok<AGROW>
    end
end

if isempty(allRows)
    error('No subject-level summary rows were generated.');
end

% choose filename suffix when thresholding/erosion requested
suffix = '';
if cfg.useC1ForCorticalROIs || cfg.erodeSubcorticalROIs
    suffix = '_thresholded';
end

summaryCsv = fullfile(summaryDir, ['precentral_subcortical_metric_summary' suffix '.csv']);
writetable(allRows, summaryCsv);

out = struct();
out.summaryCsv = summaryCsv;
out.summaryDir = summaryDir;
out.qcDir = qcDir;
out.subjectTable = allRows;

fprintf('\nSaved subject-level summary:\n%s\n', summaryCsv);

end

function saveQC = should_save_qc_subject(subjectID, qcSubjectsSaved, qcSubjectIDs)
if ~isempty(qcSubjectIDs)
    saveQC = any(strcmp(string(subjectID), string(qcSubjectIDs)));
else
    saveQC = numel(qcSubjectsSaved) < 2;
end
end

function plot_subject_qc_distributions(subjectID, qcMetricValues, regionDefs, outFile)
metrics = {'r1', 'ratio', 'icvf'};
metricLabels = {'R1', 'Ratio', 'ICVF'};
colors = struct('precentral', [0.17 0.51 0.23], 'subcortical', [0.35 0.51 0.71]);

fig = figure('Color', 'w', 'Position', [100 100 1500 420]);
tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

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

sgtitle(sprintf('%s voxel intensity distributions', subjectID), 'FontWeight', 'bold');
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