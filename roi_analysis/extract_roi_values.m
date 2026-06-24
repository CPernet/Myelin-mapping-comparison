function outFileAll = extract_roi_values(cfg)
%EXTRACT_ROI_VALUES_FROM_CFG
% Extract average ROI values from aparc_aseg labels.
% Also adds cortical FastSurfer metrics:
%   thickness, surface area, FS gray volume, mean curvature
% Adds subject-level eTIV from FastSurfer aseg.stats
% And computes ROI-wise cleaned R1 residuals across subjects:
%   r1 ~ thickness + mean_curvature + surface_area + fs_volume
%
% PVE Handling:
%   - Cortical ROIs: masked by c1 > threshold (when cfg.useC1ForCorticalROIs=true)
%   - Subcortical ROIs: morphological erosion of boundaries (when cfg.erodeSubcorticalROIs=true)
%       Erosion reduces boundary voxels prone to partial volume contamination.
%       Number of erosion layers controlled by cfg.numErosionLayers (default: 1).
%
% Input:
%   cfg : configuration struct
%
% Output:
%   outFileAll : path to combined table across all subjects
%   Author: Kalle Falk NRU 2026

if ~isfield(cfg, 'analysisTag') || isempty(cfg.analysisTag)
    cfg.analysisTag = 'analysis';
end

analysisRoot = fullfile(cfg.outDir, cfg.analysisTag);
subjectOutDir = fullfile(analysisRoot, 'subjects');

    mkdir(analysisRoot);

    mkdir(subjectOutDir);

roiTable = read_roi_map(cfg.roiMapFile);
labelFiles = dir(fullfile(cfg.labelRootDir, 'sub-*', 'anat', ['*' cfg.labelPattern]));

if isempty(labelFiles)
    error('No label files found.');
end

fprintf('Found %d label files\n', numel(labelFiles));

allRows = table();

% For QC: track first successfully processed subject's thresholded labels
firstSubjProcessed = false;
qcSaved = false;
firstSubjQC = struct();

for s = 1:numel(labelFiles)

    labelFile = fullfile(labelFiles(s).folder, labelFiles(s).name);

    [subjectAnat, ~] = fileparts(labelFiles(s).folder);
    [~, subjectID]   = fileparts(subjectAnat);

    fprintf('\nProcessing subject %d/%d: %s\n', s, numel(labelFiles), subjectID);

    c1File    = find_subject_file(cfg.c1RootDir,    subjectID, cfg.c1Pattern);
    r1File    = find_subject_file(cfg.r1RootDir,    subjectID, cfg.r1Pattern);
    ratioFile = find_subject_file(cfg.ratioRootDir, subjectID, cfg.ratioPattern);
    icvfFile  = find_subject_file(cfg.noddiRootDir, subjectID, cfg.noddiICVFPattern);
    odFile    = find_subject_file(cfg.noddiRootDir, subjectID, cfg.noddiODPattern);
    isovfFile = find_subject_file(cfg.noddiRootDir, subjectID, cfg.noddiISOPattern);

    % FastSurfer stats files
    lhStatsFile   = fullfile(cfg.fsRootDir, subjectID, 'stats', 'lh.aparc.DKTatlas.mapped.stats');
    rhStatsFile   = fullfile(cfg.fsRootDir, subjectID, 'stats', 'rh.aparc.DKTatlas.mapped.stats');
    asegStatsFile = fullfile(cfg.fsRootDir, subjectID, 'stats', 'aseg.stats');

    if isempty(r1File) || isempty(ratioFile) || isempty(icvfFile) || isempty(odFile) || isempty(isovfFile)
        warning('Missing one or more metric files for %s. Skipping subject.', subjectID);
        continue
    end

    if cfg.useC1ForCorticalROIs && isempty(c1File)
        warning('Missing c1 file for %s. Skipping subject.', subjectID);
        continue
    end

    if ~exist(lhStatsFile,'file') || ~exist(rhStatsFile,'file')
        warning('Missing FastSurfer cortical stats files for %s. Cortical geometry fields will be NaN.', subjectID);
        corticalStatsMap = containers.Map('KeyType','char','ValueType','any');
    else
        corticalStatsMap = load_cortical_stats_map(lhStatsFile, rhStatsFile);
    end

    if ~exist(asegStatsFile,'file')
        warning('Missing aseg.stats for %s. eTIV will be NaN.', subjectID);
        eTIV = NaN;
    else
        eTIV = read_eTIV_from_aseg_stats(asegStatsFile);
    end

    [labelImg, labelHdr] = read_nifti_with_spm(labelFile);
    [r1Img,    ~]        = read_nifti_with_spm(r1File);
    [ratioImg, ~]        = read_nifti_with_spm(ratioFile);
    [icvfImg,  ~]        = read_nifti_with_spm(icvfFile);
    [odImg,    ~]        = read_nifti_with_spm(odFile);
    [isovfImg, ~]        = read_nifti_with_spm(isovfFile);

    labelImg = round(double(labelImg));
    r1Img    = double(r1Img);
    ratioImg = double(ratioImg);
    icvfImg  = double(icvfImg);
    odImg    = double(odImg);
    isovfImg = double(isovfImg);

    if cfg.useC1ForCorticalROIs
        [c1Img, ~] = read_nifti_with_spm(c1File);
        c1Img = double(c1Img);
    else
        c1Img = [];
    end

    % voxel volume from SPM affine
    voxelVolMm3 = abs(det(labelHdr.mat(1:3,1:3)));

    % ---------------------------------------------------------------------
    % Basic size check
    % ---------------------------------------------------------------------
    if ~isequal(size(labelImg), size(r1Img), size(ratioImg), size(icvfImg), size(odImg), size(isovfImg))
        warning('Image size mismatch for %s. Skipping subject.', subjectID);
        continue
    end

    if cfg.useC1ForCorticalROIs && ~isequal(size(labelImg), size(c1Img))
        warning('c1 size mismatch for %s. Skipping subject.', subjectID);
        continue
    end

    % Initialize QC output for first successfully processed subject
    if ~firstSubjProcessed
        firstSubjProcessed = true;
        firstSubjQC.subjID = subjectID;
        firstSubjQC.originalLabelFile = labelFile;
        firstSubjQC.labelHdr = labelHdr;
        firstSubjQC.thresholdedLabelVol = zeros(size(labelImg), 'double');
    end

    % ---------------------------------------------------------------------
    % Loop over ROIs
    % ---------------------------------------------------------------------
    subjRows = table();

    for r = 1:height(roiTable)

        segID   = roiTable.SegId(r);
        roiName = roiTable.StructName{r};

        roiMask = (labelImg == segID);

        if cfg.useC1ForCorticalROIs && segID >= 1000 && segID < 3000
            roiMask = roiMask & (c1Img > cfg.c1Threshold);
        elseif cfg.erodeSubcorticalROIs && (segID < 1000 || segID >= 3000)
            % For subcortical ROIs in threshold case: remove outer boundary voxels (PVE)
            % Find and remove surface voxels only (not structural erosion)
            for eLayer = 1:cfg.numErosionLayers
                boundary = bwperim(roiMask);
                roiMask = roiMask & ~boundary;
            end
        end

        % For QC: accumulate thresholded mask for first subject
        if firstSubjProcessed && strcmp(subjectID, firstSubjQC.subjID)
            firstSubjQC.thresholdedLabelVol(roiMask) = segID;
        end

        nVox = sum(roiMask(:));

        if nVox == 0
            continue
        end

        roiVolMm3 = nVox * voxelVolMm3;

        r1Vals    = r1Img(roiMask);
        ratioVals = ratioImg(roiMask);
        icvfVals  = icvfImg(roiMask);
        odVals    = odImg(roiMask);
        isovfVals = isovfImg(roiMask);

        r1Vals    = r1Vals(isfinite(r1Vals));
        ratioVals = ratioVals(isfinite(ratioVals));
        icvfVals  = icvfVals(isfinite(icvfVals));
        odVals    = odVals(isfinite(odVals));
        isovfVals = isovfVals(isfinite(isovfVals));

        [meanR1, medR1, eigR1] = metric_summary_stats(r1Vals);
        [meanRatio, medRatio, eigRatio] = metric_summary_stats(ratioVals);
        [meanICVF, medICVF, eigICVF] = metric_summary_stats(icvfVals);
        [meanOD, medOD, eigOD] = metric_summary_stats(odVals);
        [meanISOVF, medISOVF, eigISOVF] = metric_summary_stats(isovfVals);

        hemi     = get_hemi_from_name(roiName);
        roiClass = get_roi_class(segID, roiName);

        % Cortical-only FastSurfer metrics
        if strcmp(roiClass, 'cortical')
            [thickness, surfaceArea, fsVolume, meanCurvature] = ...
                get_cortical_stats(roiName, corticalStatsMap);
        else
            thickness     = NaN;
            surfaceArea   = NaN;
            fsVolume      = NaN;
            meanCurvature = NaN;
        end

        newRow = table( ...
            {subjectID}, ...
            segID, ...
            {roiName}, ...
            {hemi}, ...
            {roiClass}, ...
            nVox, ...
            roiVolMm3, ...
            meanR1, ...
            medR1, ...
            eigR1, ...
            meanRatio, ...
            medRatio, ...
            eigRatio, ...
            meanICVF, ...
            medICVF, ...
            eigICVF, ...
            meanOD, ...
            medOD, ...
            eigOD, ...
            meanISOVF, ...
            medISOVF, ...
            eigISOVF, ...
            thickness, ...
            surfaceArea, ...
            fsVolume, ...
            meanCurvature, ...
            eTIV, ...
            NaN, ...
            'VariableNames', ...
            {'subject','segid','roi','hemi','roi_class','n_voxels','roi_vol_mm3', ...
             'r1','r1_median','r1_eig', ...
             'ratio','ratio_median','ratio_eig', ...
             'icvf','icvf_median','icvf_eig', ...
             'od','od_median','od_eig', ...
             'isovf','isovf_median','isovf_eig', ...
             'thickness','surface_area','fs_volume','mean_curvature','eTIV','r1_clean'});

        subjRows = [subjRows; newRow]; %#ok<AGROW>
    end

    % ---------------------------------------------------------------------
    % ADD WHOLE NEOCORTEX SUMMARY ROW
    % ---------------------------------------------------------------------
    cortexMask = (labelImg >= 1000 & labelImg < 3000);

    if cfg.useC1ForCorticalROIs
        cortexMask = cortexMask & (c1Img > cfg.c1Threshold);
    end

    nVox = sum(cortexMask(:));

    if nVox > 0
        roiVolMm3 = nVox * voxelVolMm3;

        r1Vals    = r1Img(cortexMask);
        ratioVals = ratioImg(cortexMask);
        icvfVals  = icvfImg(cortexMask);
        odVals    = odImg(cortexMask);
        isovfVals = isovfImg(cortexMask);

        r1Vals    = r1Vals(isfinite(r1Vals));
        ratioVals = ratioVals(isfinite(ratioVals));
        icvfVals  = icvfVals(isfinite(icvfVals));
        odVals    = odVals(isfinite(odVals));
        isovfVals = isovfVals(isfinite(isovfVals));

        [meanR1, medR1, eigR1] = metric_summary_stats(r1Vals);
        [meanRatio, medRatio, eigRatio] = metric_summary_stats(ratioVals);
        [meanICVF, medICVF, eigICVF] = metric_summary_stats(icvfVals);
        [meanOD, medOD, eigOD] = metric_summary_stats(odVals);
        [meanISOVF, medISOVF, eigISOVF] = metric_summary_stats(isovfVals);

        newRow = table( ...
            {subjectID}, ...
            -9999, ...
            {'ctx-neocortex'}, ...
            {'bilateral'}, ...
            {'cortical_summary'}, ...
            nVox, ...
            roiVolMm3, ...
            meanR1, ...
            medR1, ...
            eigR1, ...
            meanRatio, ...
            medRatio, ...
            eigRatio, ...
            meanICVF, ...
            medICVF, ...
            eigICVF, ...
            meanOD, ...
            medOD, ...
            eigOD, ...
            meanISOVF, ...
            medISOVF, ...
            eigISOVF, ...
            NaN, ...
            NaN, ...
            NaN, ...
            NaN, ...
            eTIV, ...
            NaN, ...
            'VariableNames', ...
            {'subject','segid','roi','hemi','roi_class','n_voxels','roi_vol_mm3', ...
             'r1','r1_median','r1_eig', ...
             'ratio','ratio_median','ratio_eig', ...
             'icvf','icvf_median','icvf_eig', ...
             'od','od_median','od_eig', ...
             'isovf','isovf_median','isovf_eig', ...
             'thickness','surface_area','fs_volume','mean_curvature','eTIV','r1_clean'});

        subjRows = [subjRows; newRow]; %#ok<AGROW>
    end
    
    % subject-level file name reflects threshold use
    outFileSubj = fullfile(subjectOutDir, sprintf('%s_roi_values.csv', subjectID));

    writetable(subjRows, outFileSubj);
    allRows = [allRows; subjRows]; %#ok<AGROW>

    % -------------------------------------------------------------------------
    % Save QC thresholded label file for first subject (once only)
    % -------------------------------------------------------------------------
    if firstSubjProcessed && ~qcSaved
        write_qc_thresholded_labels(firstSubjQC, analysisRoot, firstSubjQC.originalLabelFile);
        qcSaved = true;
    end

end


% -------------------------------------------------------------------------
% COMPUTE CLEANED R1
% ROI-wise across subjects for cortical ROIs only
% -------------------------------------------------------------------------
if cfg.computeCleanR1 && ~isempty(allRows)

    corticalMask = strcmp(allRows.roi_class, 'cortical');
    corticalROIs = unique(allRows.roi(corticalMask));

    for i = 1:numel(corticalROIs)

        thisROI = corticalROIs{i};
        idx = strcmp(allRows.roi, thisROI) & strcmp(allRows.roi_class, 'cortical');

        Troi = allRows(idx, :);

        keep = isfinite(Troi.r1) & ...
               isfinite(Troi.thickness) & ...
               isfinite(Troi.mean_curvature) & ...
               isfinite(Troi.surface_area) & ...
               isfinite(Troi.fs_volume);

        if sum(keep) < 5
            continue
        end

        Tfit = Troi(keep, :);

        try
            mdl = fitlm(Tfit, 'r1 ~ thickness + mean_curvature + surface_area + fs_volume');
            resid = mdl.Residuals.Raw;

            tmp = nan(height(Troi),1);
            tmp(keep) = resid;

            allRows.r1_clean(idx) = tmp;
        catch
            warning('Failed GLM for ROI %s', thisROI);
        end
    end
end

% -------------------------------------------------------------------------
% SAVE COMBINED TABLE
% -------------------------------------------------------------------------
outFileAll = fullfile(analysisRoot, 'all_subjects_roi_values.csv');

writetable(allRows, outFileAll);

fprintf('\nDone.\n');
fprintf('Saved combined table:\n%s\n', outFileAll);

end


%% ========================================================================
function roiTable = read_roi_map(filename)

fid = fopen(filename, 'r');
if fid == -1
    error('Could not open ROI map file: %s', filename);
end

segIDs = [];
names  = {};

while ~feof(fid)
    line = strtrim(fgetl(fid));

    if isempty(line) || startsWith(line, '#')
        continue
    end

    parts = strsplit(line);

    if numel(parts) < 5
        continue
    end

    segID   = str2double(parts{2});
    roiName = strjoin(parts(5:end), ' ');

    if ~isnan(segID)
        segIDs(end+1,1) = segID; %#ok<AGROW>
        names{end+1,1}  = roiName; %#ok<AGROW>
    end
end

fclose(fid);

roiTable = table(segIDs, names, 'VariableNames', {'SegId','StructName'});
end


%% ========================================================================
function [meanVal, medianVal, eigVal] = metric_summary_stats(vals)

vals = vals(isfinite(vals));
if isempty(vals)
    meanVal = NaN;
    medianVal = NaN;
    eigVal = NaN;
    return;
end

meanVal = mean(vals, 'omitnan');
medianVal = median(vals, 'omitnan');
eigVal = sqrt(sum(vals(:).^2) / numel(vals));

end


%% ========================================================================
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


%% ========================================================================
function hemi = get_hemi_from_name(roiName)

if contains(roiName, 'Left') || contains(roiName, 'ctx-lh-') || contains(roiName, 'lh-')
    hemi = 'lh';
elseif contains(roiName, 'Right') || contains(roiName, 'ctx-rh-') || contains(roiName, 'rh-')
    hemi = 'rh';
else
    hemi = 'midline';
end
end


%% ========================================================================
function roiClass = get_roi_class(segID, roiName)

if segID >= 1000 && segID < 3000
    roiClass = 'cortical';
elseif contains(roiName, 'White-Matter')
    roiClass = 'white_matter';
elseif contains(roiName, 'Ventricle') || strcmpi(roiName, 'CSF')
    roiClass = 'csf_ventricle';
else
    roiClass = 'subcortical';
end
end


%% ========================================================================
function [V, hdr] = read_nifti_with_spm(filename)
% Reads nii or nii.gz via SPM so scaling is respected

if endsWith(filename, '.gz')
    tmpDir = tempname;
    mkdir(tmpDir);
    gunzip(filename, tmpDir);

    d = dir(fullfile(tmpDir, '*.nii'));
    if isempty(d)
        error('Could not gunzip NIfTI file: %s', filename);
    end

    niiFile = fullfile(d(1).folder, d(1).name);
    hdr = spm_vol(niiFile);
    V   = spm_read_vols(hdr);

    rmdir(tmpDir, 's');
else
    hdr = spm_vol(filename);
    V   = spm_read_vols(hdr);
end
end


%% ========================================================================
function corticalStatsMap = load_cortical_stats_map(lhStatsFile, rhStatsFile)

corticalStatsMap = containers.Map('KeyType','char','ValueType','any');

parse_one(lhStatsFile, 'lh');
parse_one(rhStatsFile, 'rh');

    function parse_one(statsFile, hemi)
        fid = fopen(statsFile, 'r');
        if fid == -1
            error('Could not open stats file: %s', statsFile);
        end

        while ~feof(fid)
            line = strtrim(fgetl(fid));

            if isempty(line) || startsWith(line, '#')
                continue
            end

            parts = strsplit(line);

            % StructName NumVert SurfArea GrayVol ThickAvg ThickStd MeanCurv ...
            if numel(parts) < 7
                continue
            end

            fsName   = parts{1};
            surfArea = str2double(parts{3});
            grayVol  = str2double(parts{4});
            thickAvg = str2double(parts{5});
            meanCurv = str2double(parts{7});

            if strcmp(hemi, 'lh')
                roiName = ['ctx-lh-' fsName];
            else
                roiName = ['ctx-rh-' fsName];
            end

            corticalStatsMap(roiName) = struct( ...
                'Thickness', thickAvg, ...
                'SurfaceArea', surfArea, ...
                'FSVolume', grayVol, ...
                'MeanCurvature', meanCurv);
        end

        fclose(fid);
    end
end


%% ========================================================================
function [thickness, area, fsVolume, meanCurvature] = get_cortical_stats(roiName, corticalStatsMap)

if isKey(corticalStatsMap, roiName)
    S = corticalStatsMap(roiName);
    thickness     = S.Thickness;
    area          = S.SurfaceArea;
    fsVolume      = S.FSVolume;
    meanCurvature = S.MeanCurvature;
else
    thickness     = NaN;
    area          = NaN;
    fsVolume      = NaN;
    meanCurvature = NaN;
end
end


%% ========================================================================
function eTIV = read_eTIV_from_aseg_stats(statsFile)

eTIV = NaN;

fid = fopen(statsFile, 'r');
if fid == -1
    warning('Could not open aseg stats file: %s', statsFile);
    return
end

while ~feof(fid)
    line = fgetl(fid);

    if ischar(line) && contains(line, 'Measure EstimatedTotalIntraCranialVol, eTIV, Estimated Total Intracranial Volume,')
        parts = strsplit(line, ',');
        if numel(parts) >= 3
            eTIV = str2double(strtrim(parts{4}));
        end
        break
    end
end

fclose(fid);

end


%% ========================================================================
function write_qc_thresholded_labels(firstSubjQC, analysisRoot, originalLabelFile)
% For the first successfully processed subject, write QC label files:
%   1) Original aparc+aseg (copied for reference)
%   2) Thresholded/eroded version showing effect of processing
%
% - Voxels that were retained after thresholding/erosion keep their SegID
% - Other voxels are set to 0
% - SegID values enable direct visualization in Freeview with standard LUT

    subjID = firstSubjQC.subjID;
    labelHdr = firstSubjQC.labelHdr;
    thresholdedVol = firstSubjQC.thresholdedLabelVol;

    % Create QC output directory
    qcDir = fullfile(analysisRoot, 'qc');
    mkdir(qcDir);

    % Copy original aparc+aseg for comparison
    [~, origName, origExt] = fileparts(originalLabelFile);
    if strcmp(origExt, '.gz')
        [~, innerName, innerExt] = fileparts(origName);
        origName = [innerName innerExt];
        origExt = '.nii.gz';
    end
    origOutPath = fullfile(qcDir, [origName origExt]);
    copyfile(originalLabelFile, origOutPath);
    fprintf('Saved QC original label map:     %s\n', origOutPath);

    % Output path: aparc+aseg with thresholding/erosion applied
    threshOutPath = fullfile(qcDir, sprintf('%s_space-ACPC_desc-aparc_aseg_thresholded.nii', subjID));

    % Set up header for thresholded output
    threshHdr = labelHdr;
    threshHdr.fname = threshOutPath;
    threshHdr.dt = [spm_type('int32') 0];
    threshHdr.pinfo = [1; 0; 0];

    % Write as int32 so FreeSurfer LUT works correctly
    spm_write_vol(threshHdr, int32(thresholdedVol));
    fprintf('Saved QC thresholded label map:  %s\n', threshOutPath);

end