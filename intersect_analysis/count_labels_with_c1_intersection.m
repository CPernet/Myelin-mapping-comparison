function resultsTable = count_labels_with_c1_intersection(labelRootDir, labelPattern, c1RootDir, c1Pattern, outDir, roiMapFile)
% count_labels_with_c1_intersection
%
% For each subject, reads:
%   1) a label image (e.g. aparc+aseg moved to native space)
%   2) a matching SPM c1 gray-matter probability map
%
% Then counts, for each label value:
%   - total number of voxels
%   - number of voxels with c1 in [0, 0.4)
%   - number of voxels with c1 in [0.4, 1]
%
% INPUTS
%   labelRootDir : root folder containing label NIfTI files
%   labelPattern : filename pattern for label maps
%                  e.g. 'desc-aparc_aseg.nii.gz'
%                  or  'space-native_desc-aparc_aseg.nii.gz'
%
%   c1RootDir    : root folder containing SPM c1 maps
%   c1Pattern    : filename pattern for c1 maps
%                  e.g. 'c1*.nii'
%                  or '_T1w.nii'
%
%   outDir       : directory where CSV and MAT output will be saved
%   roiMapFile   : text file containing SegId -> StructName mapping
%
% OUTPUT
%   resultsTable : MATLAB table with one row per subject x label

%   Also writes, for the first successfully processed subject:
%   - a label file intersected with c1 in [0, 0.4)
%   - a label file intersected with c1 in [0.4, 1]
%
% EXAMPLE
%   resultsTable = count_labels_with_c1_intersection( ...
%       '/path/to/labels', ...
%       'space-native_desc-aparc_aseg.nii.gz', ...
%       '/path/to/spm', ...
%       'c1*.nii', ...
%       '/path/to/output', ...
%       '/path/to/roi_mapping.txt');
%
    arguments
        labelRootDir (1,:) char
        labelPattern (1,:) char
        c1RootDir    (1,:) char
        c1Pattern    (1,:) char
        outDir       (1,:) char
        roiMapFile   (1,:) char
    end

    if ~isfolder(labelRootDir)
        error('Label root directory does not exist: %s', labelRootDir);
    end

    if ~isfolder(c1RootDir)
        error('c1 root directory does not exist: %s', c1RootDir);
    end

    if ~isfile(roiMapFile)
        error('ROI mapping file does not exist: %s', roiMapFile);
    end

    mkdir(outDir);

    % ---------------------------------------------------------------------
    % Load ROI mapping: SegId -> StructName
    % ---------------------------------------------------------------------
    roiMap = load_roi_map(roiMapFile);

    % ---------------------------------------------------------------------
    % Find files
    % ---------------------------------------------------------------------
    labelFiles = dir(fullfile(labelRootDir, '**', ['*' labelPattern]));
    c1Files    = dir(fullfile(c1RootDir,    '**', ['*' c1Pattern]));

    if isempty(labelFiles)
        error('No label files found with pattern: %s', labelPattern);
    end

    if isempty(c1Files)
        error('No c1 files found with pattern: %s', c1Pattern);
    end

    fprintf('Found %d label files\n', numel(labelFiles));
    fprintf('Found %d c1 files\n', numel(c1Files));

    % Build lookup map for c1 files by subject/session key
    c1Map = containers.Map;
    for i = 1:numel(c1Files)
        c1Path = fullfile(c1Files(i).folder, c1Files(i).name);
        [subjID, sesID] = extract_bids_ids(c1Path);
        key = make_key(subjID, sesID);

        % if multiple matches exist, last one wins
        c1Map(key) = c1Path;
    end

    % ---------------------------------------------------------------------
    % Process subjects
    % ---------------------------------------------------------------------
    allRows = {};
    skipped = {};

    % Store first successfully processed subject for writing example outputs
    firstSubjectSaved = false;
    firstSubjectData = struct();

    for i = 1:numel(labelFiles)

        labelPath = fullfile(labelFiles(i).folder, labelFiles(i).name);
        [subjID, sesID] = extract_bids_ids(labelPath);
        key = make_key(subjID, sesID);

        fprintf('\nProcessing [%d/%d]\n', i, numel(labelFiles));
        fprintf('  Label: %s\n', labelPath);

        if isempty(subjID)
            warning('Could not extract subject ID from: %s. Skipping.', labelPath);
            skipped{end+1,1} = labelPath; %#ok<AGROW>
            continue;
        end

        if ~isKey(c1Map, key)
            warning('No matching c1 file found for %s. Skipping.', key);
            skipped{end+1,1} = labelPath; %#ok<AGROW>
            continue;
        end

        c1Path = c1Map(key);
        fprintf('  c1:    %s\n', c1Path);

        % -----------------------------------------------------------------
        % Read images with SPM (applies NIfTI scaling)
        % -----------------------------------------------------------------
        try
            [labelPathSPM, cleanupLabel] = prepare_nifti_for_spm(labelPath);
            [c1PathSPM,    cleanupC1]    = prepare_nifti_for_spm(c1Path);

            labelHdr = spm_vol(labelPathSPM);
            c1Hdr    = spm_vol(c1PathSPM);

            labelVol = spm_read_vols(labelHdr);
            c1Vol    = spm_read_vols(c1Hdr);
        catch ME
            warning('Failed reading files for %s: %s', key, ME.message);
            skipped{end+1,1} = labelPath; %#ok<AGROW>
            continue;
        end

        % Convert to workable numeric types
        labelVol = round(double(labelVol));
        c1Vol    = double(c1Vol);

        % -----------------------------------------------------------------
        % Check dimensions
        % -----------------------------------------------------------------
        if ~isequal(size(labelVol), size(c1Vol))
            warning(['Dimension mismatch for %s.\n' ...
                     'Label size: %s\nc1 size: %s\nSkipping subject.'], ...
                     key, mat2str(size(labelVol)), mat2str(size(c1Vol)));
            skipped{end+1,1} = labelPath; %#ok<AGROW>
            continue;
        end

        % Optional header sanity check
        try
            Tlab = labelHdr.mat;
            Tc1  = c1Hdr.mat;
            if max(abs(Tlab(:) - Tc1(:))) > 1e-3
                warning(['Header transform differs for %s. Sizes match, but voxelwise ' ...
                         'intersection may still be invalid. Proceeding anyway.'], key);
            end
        catch
            % no action
        end

        % -----------------------------------------------------------------
        % Prepare masks
        % -----------------------------------------------------------------
        validC1 = ~isnan(c1Vol) & isfinite(c1Vol);
        c1_low  = validC1 & c1Vol >= 0   & c1Vol < 0.4;
        c1_high = validC1 & c1Vol >= 0.4 & c1Vol <= 1.01;

        % Unique integer labels
        labels = unique(labelVol(:));
        labels = labels(~isnan(labels) & isfinite(labels));

        % In aparc+aseg, 0 is unlabeled/background; usually not useful
        labels = labels(labels ~= 0);

        fprintf('  Found %d non-zero labels\n', numel(labels));

        % Save first valid subject data for writing intersected label maps
        if ~firstSubjectSaved
            firstSubjectData.subjID = subjID;
            firstSubjectData.sesID = sesID;
            firstSubjectData.labelPath = labelPath;
            firstSubjectData.labelHdr = labelHdr;
            firstSubjectData.labelVol = labelVol;
            firstSubjectData.c1_low = c1_low;
            firstSubjectData.c1_high = c1_high;
            firstSubjectSaved = true;
        end

        % -----------------------------------------------------------------
        % Count per label
        % -----------------------------------------------------------------
        for j = 1:numel(labels)
            L = labels(j);

            labelMask = (labelVol == L);

            totalCount   = nnz(labelMask);
            lowCount     = nnz(labelMask & c1_low);
            highCount    = nnz(labelMask & c1_high);
            outsideCount = totalCount - lowCount - highCount;

            if totalCount > 0
                fracLow     = lowCount / totalCount;
                fracHigh    = highCount / totalCount;
                fracOutside = outsideCount / totalCount;
            else
                fracLow = NaN;
                fracHigh = NaN;
                fracOutside = NaN;
            end

            roiName = get_roi_name_from_label(L, roiMap);

            allRows(end+1, :) = { ... %#ok<AGROW>
                subjID, ...
                sesID, ...
                labelPath, ...
                c1Path, ...
                L, ...
                roiName, ...
                totalCount, ...
                lowCount, ...
                highCount, ...
                outsideCount, ...
                fracLow, ...
                fracHigh, ...
                fracOutside ...
                };
        end
    end

    % ---------------------------------------------------------------------
    % Build output table
    % ---------------------------------------------------------------------
    if isempty(allRows)
        warning('No valid subject pairs were processed.');
        resultsTable = table();
        return;
    end

    resultsTable = cell2table(allRows, ...
        'VariableNames', { ...
        'subject_id', ...
        'session_id', ...
        'label_file', ...
        'c1_file', ...
        'label_value', ...
        'roi_name', ...
        'n_vox_total', ...
        'n_vox_c1_0_to_0p4', ...
        'n_vox_c1_0p4_to_1', ...
        'n_vox_outside_c1_range', ...
        'frac_c1_0_to_0p4', ...
        'frac_c1_0p4_to_1', ...
        'frac_outside_c1_range'});

    % ---------------------------------------------------------------------
    % Save outputs
    % ---------------------------------------------------------------------
    csvOut = fullfile(outDir, 'label_c1_intersection_counts.csv');
    matOut = fullfile(outDir, 'label_c1_intersection_counts.mat');

    writetable(resultsTable, csvOut);
    save(matOut, 'resultsTable', 'skipped');

    fprintf('\nDone.\n');
    fprintf('Saved CSV: %s\n', csvOut);
    fprintf('Saved MAT: %s\n', matOut);

    if ~isempty(skipped)
        skippedFile = fullfile(outDir, 'skipped_files.txt');
        fid = fopen(skippedFile, 'w');
        for k = 1:numel(skipped)
            fprintf(fid, '%s\n', skipped{k});
        end
        fclose(fid);
        fprintf('Saved skipped file list: %s\n', skippedFile);
    end

    % ---------------------------------------------------------------------
    % Write intersected label maps for first successfully processed subject
    % ---------------------------------------------------------------------
    if firstSubjectSaved
        write_first_subject_intersection_maps(firstSubjectData, outDir);
    end
end


function [subjID, sesID] = extract_bids_ids(filePath)
% Extract BIDS subject and session IDs from a path.
% Priority:
%   1) directory names
%   2) filename only as fallback

    subjID = '';
    sesID  = '';

    parts = strsplit(filePath, filesep);

    % Prefer folder-derived IDs
    for i = 1:numel(parts)-1   % exclude filename
        if isempty(subjID) && startsWith(parts{i}, 'sub-')
            subjID = parts{i};
        end
        if isempty(sesID) && startsWith(parts{i}, 'ses-')
            sesID = parts{i};
        end
    end

    % Fallback to filename only if still missing
    if isempty(subjID) || isempty(sesID)
        [~, name, ext] = fileparts(filePath);
        if strcmp(ext, '.gz')
            [~, name, ~] = fileparts(name);
        end

        if isempty(subjID)
            tokSub = regexp(name, '(sub-[A-Za-z0-9]+)', 'tokens', 'once');
            if ~isempty(tokSub)
                subjID = tokSub{1};
            end
        end

        if isempty(sesID)
            tokSes = regexp(name, '(ses-[A-Za-z0-9]+)', 'tokens', 'once');
            if ~isempty(tokSes)
                sesID = tokSes{1};
            end
        end
    end
end

function key = make_key(subjID, sesID)
    if isempty(subjID)
        key = '';
        return;
    end

    if isempty(sesID)
        key = subjID;
    else
        key = [subjID '__' sesID];
    end
end

function roiMap = load_roi_map(roiMapFile)
% Load mapping from a FreeSurfer stats-style table:
%   Index SegId NVoxels Volume_mm3 StructName ...
%
% Uses:
%   SegId      -> key
%   StructName -> value

    roiMap = containers.Map('KeyType', 'double', 'ValueType', 'char');

    fid = fopen(roiMapFile, 'r');
    if fid == -1
        error('Could not open ROI mapping file: %s', roiMapFile);
    end

    cleanupObj = onCleanup(@() fclose(fid)); %#ok<NASGU>

    while ~feof(fid)
        line = strtrim(fgetl(fid));

        if isempty(line) || startsWith(line, '#')
            continue;
        end

        parts = strsplit(line);

        if numel(parts) < 5
            continue;
        end

        segId = str2double(parts{2});
        structName = parts{5};

        if ~isnan(segId)
            roiMap(segId) = structName;
        end
    end
end

function roiName = get_roi_name_from_label(labelValue, roiMap)
    if isKey(roiMap, labelValue)
        roiName = roiMap(labelValue);
    else
        roiName = sprintf('UnknownLabel_%d', labelValue);
    end
end

function [spmPath, cleanupObj] = prepare_nifti_for_spm(inputPath)
% Return a path that SPM can read.
% If input is .nii.gz, unzip to a unique temporary folder and return .nii.

    cleanupObj = [];
    spmPath = inputPath;

    if endsWith(inputPath, '.nii.gz')
        tmpDir = tempname;
        mkdir(tmpDir);
        tmpFiles = gunzip(inputPath, tmpDir);
        spmPath = tmpFiles{1};
        cleanupObj = onCleanup(@() cleanup_temp_dir(tmpDir));
    end
end

function cleanup_temp_dir(tmpDir)
    if isfolder(tmpDir)
        rmdir(tmpDir, 's');
    end
end

function write_first_subject_intersection_maps(firstSubjectData, outDir)
% For the first successfully processed subject, write:
%   1) label map intersected with c1 in [0, 0.4)
%   2) label map intersected with c1 in [0.4, 1]
%
% Labels retain original SegId values, all other voxels set to 0.

    subjID   = firstSubjectData.subjID;
    sesID    = firstSubjectData.sesID;
    labelHdr = firstSubjectData.labelHdr;
    labelVol = firstSubjectData.labelVol;
    c1_low   = firstSubjectData.c1_low;
    c1_high  = firstSubjectData.c1_high;

    if isempty(sesID)
        baseName = subjID;
    else
        baseName = [subjID '_' sesID];
    end

    lowVol  = zeros(size(labelVol), 'double');
    highVol = zeros(size(labelVol), 'double');

    lowVol(c1_low)   = labelVol(c1_low);
    highVol(c1_high) = labelVol(c1_high);

    lowOut  = fullfile(outDir, [baseName '_desc-aparc_aseg_intersect_c1_0_to_0p4.nii']);
    highOut = fullfile(outDir, [baseName '_desc-aparc_aseg_intersect_c1_0p4_to_1.nii']);

    lowHdr = labelHdr;
    highHdr = labelHdr;

    lowHdr.fname = lowOut;
    highHdr.fname = highOut;

    % Write as integer labels so Freeview LUT works as expected
    lowHdr.dt   = [spm_type('int32') 0];
    highHdr.dt  = [spm_type('int32') 0];
    lowHdr.pinfo = [1; 0; 0];
    highHdr.pinfo = [1; 0; 0];

    spm_write_vol(lowHdr, int32(lowVol));
    spm_write_vol(highHdr, int32(highVol));

    fprintf('Saved first-subject low c1 intersection map:  %s\n', lowOut);
    fprintf('Saved first-subject high c1 intersection map: %s\n', highOut);
end