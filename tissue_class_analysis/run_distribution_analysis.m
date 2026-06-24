function out = run_distribution_analysis(projectFolder, varargin)
%RUN_DISTRIBUTION_ANALYSIS
% Standalone distribution diagnostics module for tissue and ROI analyses.
%
% Outputs figures under:
%   <projectFolder>/Figures/distribution_analysis/
% with analysis-specific subfolders.

if nargin < 1 || isempty(projectFolder)
    projectFolder = '/indirect/student/kallefalk/MSc_project';
end

p = inputParser;
addParameter(p, 'roiAnalysisRoot', fullfile(projectFolder, 'Dissemination', 'roi_value_analysis_v4'), @(x) ischar(x) || isstring(x));
addParameter(p, 'figuresRoot', fullfile(projectFolder, 'Figures', 'distribution_analysis'), @(x) ischar(x) || isstring(x));
addParameter(p, 'bidsDerivFolder', '/indirect/bidsderiv/BrainDrugs-Depression/', @(x) ischar(x) || isstring(x));
addParameter(p, 'maxVoxelSamplesPerField', 150000, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'maxSamplesPerSubjectField', 4000, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(p, 'rngSeed', 1, @(x) isnumeric(x) && isscalar(x));
parse(p, varargin{:});

cfg = p.Results;
analysisCases = {'c1gt0p40'};

rng(cfg.rngSeed);
    mkdir(cfg.figuresRoot);

out = struct();
out.figuresRoot = cfg.figuresRoot;
out.analysisCases = analysisCases;
out.generated = struct();

% 1) ROI-table based scatter diagnostics (fast)
for iCase = 1:numel(analysisCases)
    analysisCase = analysisCases{iCase};
    caseRoot = fullfile(cfg.roiAnalysisRoot, analysisCase);

    if ~exist(caseRoot, 'dir')
        warning('Skipping distribution diagnostics for missing ROI case folder: %s', caseRoot);
        continue;
    end

    roiTableFile = fullfile(caseRoot, 'all_subjects_roi_values.csv');
    if ~isfile(roiTableFile)
        warning('Skipping distribution diagnostics for %s (ROI table missing): %s', analysisCase, roiTableFile);
        continue;
    end

    out.generated.(analysisCase) = struct();
    out.generated.(analysisCase).roiSummaryScatter = plot_roi_summary_scatter(roiTableFile, cfg.figuresRoot, analysisCase);
    out.generated.(analysisCase).scatterDiagnostics = plot_high_mid_low_scatter(caseRoot, roiTableFile, cfg.figuresRoot, analysisCase);
    out.generated.(analysisCase).roiDistributions = plot_roi_distributions(roiTableFile, cfg.figuresRoot, analysisCase);
end

% 2) Tissue voxel-value distributions (direct NIfTI sampling only; slower)
out.generated.tissue = plot_tissue_distributions(cfg.figuresRoot, cfg.maxVoxelSamplesPerField, cfg.maxSamplesPerSubjectField, cfg.bidsDerivFolder);

fprintf('[distribution] Output root: %s\n', cfg.figuresRoot);

end


function outInfo = plot_tissue_distributions(figuresRoot, maxVoxelSamplesPerField, maxSamplesPerSubjectField, bidsDerivFolder)

tissueOutDir = fullfile(figuresRoot, 'tissue_voxel_distributions');
    mkdir(tissueOutDir);

outInfo = struct();
outInfo.outputDir = tissueOutDir;
outInfo.mode = 'nifti_only';

metrics = {'R1map', 'Ratio', 'ICVF', 'OD', 'ISOVF'};

fieldDefs = struct( ...
    'tissue', {'gm','wm','csf'}, ...
    'label', {'gm','wm','csf'});

subjects = dir(fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline', 'sub-*'));
if isempty(subjects)
    warning('No subjects found for tissue NIfTI sampling under: %s', bidsDerivFolder);
    outInfo.status = 'skipped_no_subjects';
    return;
end

for m = 1:numel(metrics)
    metricName = metrics{m};
    metricDir = fullfile(tissueOutDir, lower(metricName));
    mkdir(metricDir);

    pooledValsByField = cell(numel(fieldDefs), 1);
    for t = 1:numel(fieldDefs)
        pooledValsByField{t} = [];
    end

    for s = 1:numel(subjects)
        sub = subjects(s).name;
        subDir = fullfile(metricDir, sub);
        mkdir(subDir);

        valsByField = collect_tissue_values_from_nifti(metricName, fieldDefs, bidsDerivFolder, sub, maxVoxelSamplesPerField, maxSamplesPerSubjectField);

        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 450]);
        tlo = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>

        nTiles = 0;
        for t = 1:numel(fieldDefs)
            vals = valsByField{t};
            if isempty(vals)
                continue;
            end

            nTiles = nTiles + 1;
            nexttile;
            histogram(vals, 80, 'Normalization', 'pdf', 'FaceAlpha', 0.6, 'EdgeColor', 'none');
            title(sprintf('%s | %s', sub, upper(fieldDefs(t).label)), 'Interpreter', 'none');
            xlabel(metricName, 'Interpreter', 'none');
            ylabel('Density');
            grid on;

            csvFile = fullfile(subDir, sprintf('%s_%s_voxels.csv', lower(metricName), fieldDefs(t).label));
            T_out = table(vals(:), 'VariableNames', {lower(metricName)});
            writetable(T_out, csvFile);

            pooledValsByField{t} = [pooledValsByField{t}; vals(:)]; %#ok<AGROW>
        end

        if nTiles == 0
            close(fig);
            continue;
        end

        sgtitle(sprintf('Tissue voxel distributions | %s | %s | threshold > 0.4', sub, metricName), 'Interpreter', 'none');
        outFile = fullfile(subDir, sprintf('%s_tissue_voxel_distributions.png', lower(metricName)));
        exportgraphics(fig, outFile, 'Resolution', 200);
        close(fig);
    end

    figAll = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 450]);
    tloAll = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>
    nTilesAll = 0;

    for t = 1:numel(fieldDefs)
        vals = pooledValsByField{t};
        if isempty(vals)
            continue;
        end

        nTilesAll = nTilesAll + 1;
        nexttile;
        histogram(vals, 80, 'Normalization', 'pdf', 'FaceAlpha', 0.6, 'EdgeColor', 'none');
        title(sprintf('ALL SUBJECTS | %s', upper(fieldDefs(t).label)), 'Interpreter', 'none');
        xlabel(metricName, 'Interpreter', 'none');
        ylabel('Density');
        grid on;

        pooledCsvFile = fullfile(metricDir, sprintf('%s_%s_voxels_all_subjects.csv', lower(metricName), fieldDefs(t).label));
        T_all = table(vals(:), 'VariableNames', {lower(metricName)});
        writetable(T_all, pooledCsvFile);
    end

    if nTilesAll > 0
        sgtitle(sprintf('Tissue voxel distributions | ALL SUBJECTS | %s | threshold > 0.4', metricName), 'Interpreter', 'none');
        outFileAll = fullfile(metricDir, sprintf('%s_tissue_voxel_distributions_all_subjects.png', lower(metricName)));
        exportgraphics(figAll, outFileAll, 'Resolution', 220);
    end
    close(figAll);
end

outInfo.status = 'ok';

end


function valsByField = collect_tissue_values_from_nifti(metricName, fieldDefs, bidsDerivFolder, subjectName, maxVoxelSamplesPerField, maxSamplesPerSubjectField)

valsByField = cell(numel(fieldDefs), 1);
for i = 1:numel(valsByField)
    valsByField{i} = [];
end

spmRoot = fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline');
r1Root = fullfile(bidsDerivFolder, 'pipeline-mp2rage_2_T1map');
ratioRoot = fullfile(bidsDerivFolder, 'pipeline-T1T2pipeline');
noddiRoot = fullfile(bidsDerivFolder, 'pipeline-QSIRecon_version-1.1.1_NODDI', 'derivatives', 'qsirecon-NODDI');

sub = subjectName;

anatSpm = fullfile(spmRoot, sub, 'anat');
anatR1 = fullfile(r1Root, sub, 'anat');
anatRatio = fullfile(ratioRoot, sub, 'anat');
dwiNoddi = fullfile(noddiRoot, sub, 'dwi');

gmPath = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-GM_probseg.nii', sub));
wmPath = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-WM_probseg.nii', sub));
csfPath = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-CSF_probseg.nii', sub));

switch lower(metricName)
    case 'r1map'
        mapPath = fullfile(anatR1, sprintf('%s_space-ACPC_desc-B1corrected_R1map.nii', sub));
    case 'ratio'
        mapPath = fullfile(anatRatio, sprintf('%s_space-ACPC_desc-despiked_Ratiomap.nii', sub));
    otherwise
        metricFileName = metric_filename(metricName);
        if isempty(metricFileName)
            return;
        end
        mapPath = fullfile(dwiNoddi, sprintf('%s_%s', sub, metricFileName));
end

if ~isfile(gmPath) || ~isfile(wmPath) || ~isfile(csfPath) || ~isfile(mapPath)
    return;
end

gm = local_read_nifti(gmPath);
wm = local_read_nifti(wmPath);
csf = local_read_nifti(csfPath);
map = local_read_nifti(mapPath);

for f = 1:numel(fieldDefs)
    if numel(valsByField{f}) >= maxVoxelSamplesPerField
        continue;
    end

    switch lower(fieldDefs(f).tissue)
        case 'gm'
            seg = gm;
        case 'wm'
            seg = wm;
        case 'csf'
            seg = csf;
        otherwise
            continue;
    end

    vals = extract_vals_from_arrays(map, seg, 0.4);
    if isempty(vals)
        continue;
    end

    if numel(vals) > maxSamplesPerSubjectField
        vals = vals(randperm(numel(vals), maxSamplesPerSubjectField));
    end

    valsByField{f} = [valsByField{f}; vals(:)]; %#ok<AGROW>
    if numel(valsByField{f}) > maxVoxelSamplesPerField
        valsByField{f} = valsByField{f}(1:maxVoxelSamplesPerField);
    end
end

end


function vals = extract_vals_from_arrays(map, seg, lowThr)

if isempty(map) || isempty(seg)
    vals = [];
    return;
end

mask = seg > lowThr;

vals = map(mask);
vals = vals(isfinite(vals));
vals = vals(vals ~= 0);

end


function data = local_read_nifti(filePath)

if endsWith(filePath, '.gz')
    tmp = gunzip(filePath);
    unzipped = tmp{1};
    c = onCleanup(@() delete_if_exists(unzipped));
    V = spm_vol(unzipped);
    data = spm_read_vols(V);
    clear c
else
    V = spm_vol(filePath);
    data = spm_read_vols(V);
end

end


function delete_if_exists(filePath)
if exist(filePath, 'file')
    delete(filePath);
end
end


function name = metric_filename(metricName)

switch lower(metricName)
    case 'icvf'
        name = 'acq-mb_space-ACPC_model-noddi_param-icvf_desc-upsampled1mm_dwimap.nii.gz';
    case 'od'
        name = 'acq-mb_space-ACPC_model-noddi_param-od_desc-upsampled1mm_dwimap.nii.gz';
    case 'isovf'
        name = 'acq-mb_space-ACPC_model-noddi_param-isovf_desc-upsampled1mm_dwimap.nii.gz';
    otherwise
        name = '';
end

end





function outInfo = plot_roi_summary_scatter(roiTableFile, figuresRoot, analysisCase) %#ok<DEFNU>

outDir = fullfile(figuresRoot, 'roi_summary_scatter', analysisCase);
    mkdir(outDir);

T = readtable(roiTableFile);
summaryStats = {'mean', 'median', 'eig'};
metricPairs = {'r1', 'ratio'; 'r1', 'icvf'; 'ratio', 'icvf'};

outInfo = struct('outputDir', outDir, 'status', 'ok');

subsetMasks = roi_summary_scatter_subsets(T);
subsetNames = fieldnames(subsetMasks);

for p = 1:size(metricPairs, 1)
    xMetric = metricPairs{p,1};
    yMetric = metricPairs{p,2};

    for iSubset = 1:numel(subsetNames)
        subsetName = subsetNames{iSubset};
        subsetMask = subsetMasks.(subsetName);
        if ~any(subsetMask)
            continue;
        end

        Tsub = T(subsetMask, :);
        subsetOutDir = fullfile(outDir, subsetName);
        mkdir(subsetOutDir);

        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 450]);
        tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

        for iStat = 1:numel(summaryStats)
            statName = summaryStats{iStat};
            xCol = metric_stat_column(xMetric, statName);
            yCol = metric_stat_column(yMetric, statName);

            nexttile;
            if ~ismember(xCol, Tsub.Properties.VariableNames) || ~ismember(yCol, Tsub.Properties.VariableNames)
                title(sprintf('%s vs %s (%s): missing columns', xMetric, yMetric, statName), 'Interpreter', 'none');
                axis off;
                continue;
            end

            x = Tsub.(xCol);
            y = Tsub.(yCol);
            roiNames = string(Tsub.roi);
            good = isfinite(x) & isfinite(y);
            x = x(good);
            y = y(good);
            roiNames = roiNames(good);
            if isempty(x)
                title(sprintf('%s vs %s (%s): empty', xMetric, yMetric, statName), 'Interpreter', 'none');
                axis off;
                continue;
            end

            uRoi = unique(roiNames, 'stable');
            cmap = lines(max(numel(uRoi), 1));

            hold on;
            hRoi = gobjects(numel(uRoi), 1);
            for iRoi = 1:numel(uRoi)
                roiMask = roiNames == uRoi(iRoi);
                hRoi(iRoi) = scatter(x(roiMask), y(roiMask), 12, 'filled', ...
                    'MarkerFaceColor', cmap(iRoi,:), 'MarkerEdgeColor', 'none', ...
                    'MarkerFaceAlpha', 0.55, 'DisplayName', char(uRoi(iRoi)));
            end
            if numel(x) >= 3
                P = polyfit(x, y, 1);
                xx = linspace(min(x), max(x), 100);
                yy = polyval(P, xx);
                plot(xx, yy, 'r-', 'LineWidth', 1.5);
            end
            if numel(uRoi) <= 12
                legend(hRoi, 'Interpreter', 'none', 'Location', 'eastoutside');
            end
            hold off;
            grid on;
            xlabel(xCol, 'Interpreter', 'none');
            ylabel(yCol, 'Interpreter', 'none');
            title(sprintf('%s vs %s (%s) | n=%d', xMetric, yMetric, statName, numel(x)), 'Interpreter', 'none');
        end

        sgtitle(sprintf('ROI summary-stat scatter | %s vs %s | %s | %s', xMetric, yMetric, subsetName, analysisCase), 'Interpreter', 'none');
        exportgraphics(fig, fullfile(subsetOutDir, sprintf('%s_vs_%s_summary_scatter_%s.png', xMetric, yMetric, subsetName)), 'Resolution', 220);
        close(fig);
    end
end

end


function subsetMasks = roi_summary_scatter_subsets(T)

nRows = height(T);
subsetMasks = struct();
subsetMasks.all = true(nRows, 1);

if ~ismember('segid', T.Properties.VariableNames)
    return;
end

segid = T.segid;
if ~isnumeric(segid)
    try
        segid = double(segid);
    catch
        return;
    end
end

subcorticalGMIds = [10 11 12 13 17 18 26 28 49 50 51 52 53 54 58 60];
whiteMatterIds = [2 41 77 78 192 251 252 253 254 255];
cerebellarIds = [7 8 46 47];
csfIds = [4 5 14 15 24 31 43 44 63 72];

subsetMasks.corticalGM = segid >= 1000 & segid < 3000;
subsetMasks.subcorticalGM = ismember(segid, subcorticalGMIds);
subsetMasks.whiteMatter = ismember(segid, whiteMatterIds);
subsetMasks.cerebellar = ismember(segid, cerebellarIds);
subsetMasks.csf = ismember(segid, csfIds);

end


function col = metric_stat_column(metricName, statName)

switch lower(statName)
    case 'mean'
        col = metricName;
    case 'median'
        col = sprintf('%s_median', metricName);
    case 'eig'
        col = sprintf('%s_eig', metricName);
    otherwise
        col = metricName;
end

end


function outInfo = plot_roi_distributions(roiTableFile, figuresRoot, analysisCase)

outDir = fullfile(figuresRoot, 'roi_value_distributions', analysisCase);
    mkdir(outDir);

T = readtable(roiTableFile);
metrics = {'r1', 'ratio', 'icvf'};

[applyC1Threshold, c1Threshold] = parse_c1_threshold_from_analysis_case(analysisCase);

bidsDerivFolder = '/indirect/bidsderiv/BrainDrugs-Depression/';
r1Root = fullfile(bidsDerivFolder, 'pipeline-mp2rage_2_T1map');
ratioRoot = fullfile(bidsDerivFolder, 'pipeline-T1T2pipeline');
qsiPrepRoot = fullfile(bidsDerivFolder, 'pipeline-QSIPrep_version-1.1.1');
noddiRoot = fullfile(bidsDerivFolder, 'pipeline-QSIRecon_version-1.1.1_NODDI', 'derivatives', 'qsirecon-NODDI');
spmRoot = fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline');

allSubjects = unique(string(T.subject), 'stable');
if isempty(allSubjects)
    warning('No subjects found in ROI table: %s', roiTableFile);
    outInfo = struct('outputDir', outDir, 'status', 'skipped_no_subjects');
    return;
end

maxSubjectsPerMetric = 5;

isCortical = false(height(T),1);
if ismember('roi_class', T.Properties.VariableNames)
    isCortical = strcmpi(string(T.roi_class), "cortical");
end

subjectsProcessedSummary = {};

for m = 1:numel(metrics)
    metricName = metrics{m};
    if ~ismember(metricName, T.Properties.VariableNames)
        continue;
    end

    metricOutDir = fullfile(outDir, sprintf('cortical_voxel_%s', metricName));
    mkdir(metricOutDir);

    nSubjectsProcessed = 0;
    for iSub = 1:numel(allSubjects)
        if nSubjectsProcessed >= maxSubjectsPerMetric
            break;
        end

        sub = char(allSubjects(iSub));
        anatQsi = fullfile(qsiPrepRoot, sub, 'anat');
        anatR1 = fullfile(r1Root, sub, 'anat');
        anatRatio = fullfile(ratioRoot, sub, 'anat');
        dwiNoddi = fullfile(noddiRoot, sub, 'dwi');
        anatSpm = fullfile(spmRoot, sub, 'anat');

        labelPathAparc = fullfile(anatQsi, sprintf('%s_space-ACPC_desc-aparc_aseg.nii.gz', sub));
        labelPathAseg = fullfile(anatQsi, sprintf('%s_space-ACPC_desc-aseg_dseg.nii.gz', sub));

        if isfile(labelPathAparc)
            labelPath = labelPathAparc;
        elseif isfile(labelPathAseg)
            labelPath = labelPathAseg;
        else
            continue;
        end

        switch lower(metricName)
            case 'r1'
                mapPath = fullfile(anatR1, sprintf('%s_space-ACPC_desc-B1corrected_R1map.nii', sub));
            case 'ratio'
                mapPath = fullfile(anatRatio, sprintf('%s_space-ACPC_desc-despiked_Ratiomap.nii', sub));
            case 'icvf'
                mapPath = fullfile(dwiNoddi, sprintf('%s_acq-mb_space-ACPC_model-noddi_param-icvf_desc-upsampled1mm_dwimap.nii.gz', sub));
            otherwise
                continue;
        end

        if ~isfile(mapPath)
            continue;
        end

        map = local_read_nifti(mapPath);
        labels = local_read_nifti(labelPath);
        if isempty(map) || isempty(labels)
            continue;
        end

        c1Img = [];
        if applyC1Threshold
            c1Path = fullfile(anatSpm, sprintf('%s_space-ACPC_desc-preproc_label-GM_probseg.nii', sub));
            if ~isfile(c1Path)
                warning('Skipping %s for %s: missing c1 map for thresholded ROI distributions (%s).', sub, analysisCase, c1Path);
                continue;
            end
            c1Img = local_read_nifti(c1Path);
            if isempty(c1Img) || ~isequal(size(c1Img), size(labels))
                warning('Skipping %s for %s: c1 map missing/size mismatch.', sub, analysisCase);
                continue;
            end
        end

        subjectMask = strcmp(string(T.subject), string(sub));
        roiMask = subjectMask & isCortical;
        Tsub = T(roiMask, :);
        if isempty(Tsub)
            continue;
        end

        [~, uniqIdx] = unique(Tsub.segid, 'stable');
        Tsub = Tsub(uniqIdx, :);

        nSubjectsProcessed = nSubjectsProcessed + 1;
        subDir = fullfile(metricOutDir, sub);
        mkdir(subDir);

        roiSummary = table('Size', [0 7], ...
            'VariableTypes', {'string','double','double','double','double','double','double'}, ...
            'VariableNames', {'roi','segid','n_voxels','mean','std','q05','q95'});

        pooledRoiVals = [];

        for r = 1:height(Tsub)
            segid = Tsub.segid(r);
            roiName = string(Tsub.roi(r));

            roiVoxelMask = labels == segid;
            if applyC1Threshold
                roiVoxelMask = roiVoxelMask & (c1Img > c1Threshold);
            end
            vals = map(roiVoxelMask);
            vals = vals(isfinite(vals) & vals ~= 0);

            if isempty(vals)
                continue;
            end

            pooledRoiVals = [pooledRoiVals; vals(:)]; %#ok<AGROW>

            fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1000 500]);
            histogram(vals, 80, 'Normalization', 'pdf', 'FaceAlpha', 0.7, 'EdgeColor', 'none');
            xlabel(sprintf('%s voxel values', metricName), 'Interpreter', 'none');
            ylabel('Density');
            title(sprintf('%s | %s | segid %d', sub, char(roiName), segid), 'Interpreter', 'none');
            grid on;

            safeRoi = regexprep(char(roiName), '[^A-Za-z0-9_\-]', '_');
            pngFile = fullfile(subDir, sprintf('%s_%s_segid%d_hist.png', metricName, safeRoi, segid));
            exportgraphics(fig, pngFile, 'Resolution', 220);
            close(fig);

            csvFile = fullfile(subDir, sprintf('%s_%s_segid%d_voxels.csv', metricName, safeRoi, segid));
            T_out = table(vals, 'VariableNames', {metricName});
            writetable(T_out, csvFile);

            q = quantile(vals, [0.05 0.95]);
            roiSummary(end+1, :) = {roiName, segid, numel(vals), mean(vals), std(vals), q(1), q(2)}; %#ok<AGROW>
        end

        if ~isempty(pooledRoiVals)
            figAllRois = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1000 500]);
            histogram(pooledRoiVals, 80, 'Normalization', 'pdf', 'FaceAlpha', 0.7, 'EdgeColor', 'none');
            xlabel(sprintf('%s voxel values', metricName), 'Interpreter', 'none');
            ylabel('Density');
            if applyC1Threshold
                title(sprintf('%s | all cortical ROIs pooled | %s | c1>%.2f', sub, metricName, c1Threshold), 'Interpreter', 'none');
            else
                title(sprintf('%s | all cortical ROIs pooled | %s', sub, metricName), 'Interpreter', 'none');
            end
            grid on;

            pooledAllFile = fullfile(subDir, sprintf('%s_all_cortical_rois_hist.png', metricName));
            exportgraphics(figAllRois, pooledAllFile, 'Resolution', 220);
            close(figAllRois);

            pooledAllCsv = fullfile(subDir, sprintf('%s_all_cortical_rois_voxels.csv', metricName));
            T_allRois = table(pooledRoiVals(:), 'VariableNames', {metricName});
            writetable(T_allRois, pooledAllCsv);
        end

        if ~isempty(roiSummary)
            writetable(roiSummary, fullfile(subDir, sprintf('%s_roi_distribution_summary.csv', metricName)));
            subjectsProcessedSummary(end+1, :) = {string(sub), string(metricName), height(roiSummary)}; %#ok<AGROW>
            fprintf('[ROI voxel dist] %s | %s: %d cortical ROIs saved\n', sub, metricName, height(roiSummary));
        end
    end
end

if ~isempty(subjectsProcessedSummary)
    Tproc = cell2table(subjectsProcessedSummary, 'VariableNames', {'subject','metric','n_rois_saved'});
    writetable(Tproc, fullfile(outDir, 'subjects_processed_summary.csv'));
end

outInfo = struct();
outInfo.outputDir = outDir;
outInfo.roiTableFile = roiTableFile;
outInfo.mode = 'subject_wise_per_cortical_roi_voxels';

end


function [applyThreshold, thresholdValue] = parse_c1_threshold_from_analysis_case(analysisCase)

applyThreshold = false;
thresholdValue = NaN;

caseStr = char(string(analysisCase));
tokens = regexp(caseStr, 'c1gt(\d+)p(\d+)', 'tokens', 'once');
if isempty(tokens)
    return;
end

applyThreshold = true;
thresholdValue = str2double(sprintf('%s.%s', tokens{1}, tokens{2}));

if ~isfinite(thresholdValue)
    applyThreshold = false;
    thresholdValue = NaN;
end

end


function outInfo = plot_high_mid_low_scatter(~, roiTableFile, figuresRoot, analysisCase)

outDir = fullfile(figuresRoot, 'roi_scatter_high_mid_low', analysisCase);
    mkdir(outDir);

Troi = readtable(roiTableFile);

isCortical = true(height(Troi), 1);
if ismember('roi_class', Troi.Properties.VariableNames)
    isCortical = strcmpi(string(Troi.roi_class), "cortical");
end
Troi = Troi(isCortical, :);

pairs = {
    'r1', 'ratio';
    'r1', 'icvf';
    'ratio', 'icvf'};
summaryStats = {'mean', 'median', 'eig'};

selectedRowsAll = table();

for s = 1:numel(summaryStats)
    statName = summaryStats{s};
    for p = 1:size(pairs, 1)
        xMetric = pairs{p,1};
        yMetric = pairs{p,2};
        xVar = metric_stat_column(xMetric, statName);
        yVar = metric_stat_column(yMetric, statName);

        if ~ismember(xVar, Troi.Properties.VariableNames) || ~ismember(yVar, Troi.Properties.VariableNames)
            continue;
        end

        uniqueRois = unique(string(Troi.roi), 'stable');
        rowsCorr = table();
        for r = 1:numel(uniqueRois)
            roiName = uniqueRois(r);
            roiMask = strcmp(string(Troi.roi), roiName);
            xVals = Troi.(xVar)(roiMask);
            yVals = Troi.(yVar)(roiMask);
            good = isfinite(xVals) & isfinite(yVals);
            xVals = xVals(good);
            yVals = yVals(good);
            if numel(xVals) < 3
                continue;
            end

            segidVals = Troi.segid(roiMask);
            segidVals = segidVals(isfinite(segidVals));
            if isempty(segidVals)
                segid = NaN;
            else
                segid = segidVals(1);
            end

            [rPearson, pVal] = corr(xVals, yVals, 'Type', 'Pearson', 'Rows', 'complete');
            rowsCorr = [rowsCorr; table(roiName, segid, string(xMetric), string(yMetric), string(statName), numel(xVals), rPearson, pVal, ...
                'VariableNames', {'roi','segid','metric_1','metric_2','summary_stat','n_subjects','pearson_r','p_value'})]; %#ok<AGROW>
        end

        rowsCorr = rowsCorr(isfinite(rowsCorr.pearson_r), :);
        if height(rowsCorr) < 3
            continue;
        end

        rowsCorr = sortrows(rowsCorr, 'pearson_r', 'ascend');
        idxLow = 1;
        idxMid = round((height(rowsCorr) + 1) / 2);
        idxHigh = height(rowsCorr);
        idxPick = unique([idxLow, idxMid, idxHigh]);

        Tsel = rowsCorr(idxPick, :);
        Tsel.rank = strings(height(Tsel),1);
        [~, relLow] = min(Tsel.pearson_r);
        [~, relHigh] = max(Tsel.pearson_r);
        Tsel.rank(relLow) = "low";
        Tsel.rank(relHigh) = "high";
        for k = 1:height(Tsel)
            if strlength(Tsel.rank(k)) == 0
                Tsel.rank(k) = "mid";
            end
        end
        Tsel.metric_x = repmat(string(xMetric), height(Tsel), 1);
        Tsel.metric_y = repmat(string(yMetric), height(Tsel), 1);
        Tsel.value_x_column = repmat(string(xVar), height(Tsel), 1);
        Tsel.value_y_column = repmat(string(yVar), height(Tsel), 1);
        selectedRowsAll = [selectedRowsAll; Tsel]; %#ok<AGROW>

        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1500 450]);
        tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

        panelOrder = {'low', 'mid', 'high'};
        for pp = 1:numel(panelOrder)
            nexttile;
            rr = panelOrder{pp};
            rowMask = strcmpi(string(Tsel.rank), rr);
            if ~any(rowMask)
                title(sprintf('%s (%s vs %s, %s): not available', upper(rr), xMetric, yMetric, statName), 'Interpreter', 'none');
                axis off;
                continue;
            end

            row = Tsel(find(rowMask, 1), :); %#ok<FNDSB>
            roiName = string(row.roi(1));

            dataMask = strcmp(string(Troi.roi), roiName) & isfinite(Troi.(xVar)) & isfinite(Troi.(yVar));
            x = Troi.(xVar)(dataMask);
            y = Troi.(yVar)(dataMask);

            if isempty(x)
                title(sprintf('%s (%s): empty ROI values', upper(rr), roiName), 'Interpreter', 'none');
                axis off;
                continue;
            end

            scatter(x, y, 20, 'filled', 'MarkerFaceAlpha', 0.55);
            hold on;
            if numel(x) >= 3
                P = polyfit(x, y, 1);
                xx = linspace(min(x), max(x), 100);
                yy = polyval(P, xx);
                plot(xx, yy, 'r-', 'LineWidth', 1.6);
            end
            hold off;

            xlabel(xVar, 'Interpreter', 'none');
            ylabel(yVar, 'Interpreter', 'none');
            title(sprintf('%s | %s\nr=%.3f, n=%d', upper(rr), char(roiName), row.pearson_r, numel(x)), 'Interpreter', 'none');
            grid on;
        end

        sgtitle(sprintf('High/Mid/Low ROI scatter diagnostics (%s vs %s, %s, %s)', xMetric, yMetric, statName, analysisCase), 'Interpreter', 'none');
        outFile = fullfile(outDir, sprintf('scatter_high_mid_low_%s_vs_%s_%s_%s.png', xMetric, yMetric, statName, analysisCase));
        exportgraphics(fig, outFile, 'Resolution', 220);
        close(fig);
    end
end

if ~isempty(selectedRowsAll)
    writetable(selectedRowsAll, fullfile(outDir, sprintf('selected_high_mid_low_rois_%s.csv', analysisCase)));
end

outInfo = struct();
outInfo.outputDir = outDir;
outInfo.byRoiFile = '';
outInfo.status = 'ok';

end