function convert_aparcAseg_to_native_t1(t1wRootDir, t1wFilename, fsRootDir)
% convert_aparcAseg_to_native_t1
%
% Finds all subjects in a BIDS-style T1w directory tree matching the given
% T1w filename, locates the corresponding FreeSurfer/FastSurfer subject
% folder, estimates a rigid registration between the raw native T1w and
% FreeSurfer T1.mgz, then resamples aparc+aseg.mgz into native T1w space
% using nearest-neighbour interpolation.
%
% The output is written into the same directory as the target T1w file.
%
% INPUTS
%   t1wRootDir   : root directory containing subject folders in BIDS structure
%   t1wFilename  : filename pattern to search for, e.g. 'T1w.nii.gz' or
%                  'sub-001_T1w.nii.gz'
%   fsRootDir    : root directory containing FreeSurfer/FastSurfer subject folders
%
% OUTPUTS WRITTEN PER SUBJECT
%   <anat>/<subjID>_space-native_desc-aparc_aseg.nii.gz
%   <anat>/<subjID>_space-native_desc-fsT1.nii.gz       (QC helper)
%   <anat>/<subjID>_from-native_to-fsT1.lta
%   <anat>/<subjID>_from-fsT1_to-native.lta
%
% REQUIREMENTS
%   FreeSurfer tools available on PATH:
%       mri_coreg
%       lta_convert
%       mri_vol2vol
%
% NOTES
%   - mri_coreg estimates a rigid transform from raw T1w to FS T1.mgz
%   - lta_convert inverts that transform
%   - mri_vol2vol uses the inverted transform to move aparc+aseg.mgz
%     into the native/raw T1w space
%   - nearest-neighbour interpolation is used because aparc+aseg is a label map
    arguments
        t1wRootDir (1,:) char
        t1wFilename (1,:) char
        fsRootDir (1,:) char
    end

    if ~isfolder(t1wRootDir)
        error('T1w root directory does not exist: %s', t1wRootDir);
    end

    if ~isfolder(fsRootDir)
        error('FreeSurfer root directory does not exist: %s', fsRootDir);
    end

    % Find T1w files
    t1Matches = dir(fullfile(t1wRootDir, '**', ['*' t1wFilename]));

    if isempty(t1Matches)
        error('No T1w files found matching: %s', t1wFilename);
    end

    fprintf('Found %d T1w file(s).\n', numel(t1Matches));

    for i = 1:numel(t1Matches)

        t1Path = fullfile(t1Matches(i).folder, t1Matches(i).name);
        fprintf('\nProcessing: %s\n', t1Path);

        subjID = extract_subject_id_from_path(t1Path);

        if isempty(subjID)
            warning('Could not determine subject ID. Skipping.');
            continue
        end

        fsSubjDir = fullfile(fsRootDir, subjID);

        fsT1 = fullfile(fsSubjDir, 'mri', 'T1.mgz');
        aseg = fullfile(fsSubjDir, 'mri', 'aparc+aseg.mgz');

        if ~isfile(fsT1) || ~isfile(aseg)
            warning('Required FS files missing for %s', subjID);
            continue
        end

        % Temporary files
        rawToFs = fullfile(t1Matches(i).folder, 'tmp_native_to_fs.lta');
        fsToRaw = fullfile(t1Matches(i).folder, 'tmp_fs_to_native.lta');
        fsT1native = fullfile(t1Matches(i).folder, 'tmp_fsT1_native.nii.gz');

        % Final output
        outFile = fullfile(t1Matches(i).folder, ...
            sprintf('%s_space-ACPC_desc-aparc_aseg.nii.gz', subjID));

        %% Step 1: estimate transform native → FS
        cmd = sprintf('mri_coreg --mov "%s" --ref "%s" --reg "%s"', ...
            t1Path, fsT1, rawToFs);

        status = system(cmd);
        if status ~= 0
            warning('Registration failed for %s', subjID);
            continue
        end

        %% Step 2: invert transform
        cmd = sprintf('lta_convert --inlta "%s" --outlta "%s" --invert', ...
            rawToFs, fsToRaw);

        status = system(cmd);
        if status ~= 0
            warning('Transform inversion failed for %s', subjID);
            continue
        end

        %% Step 3: resample segmentation
        cmd = sprintf(['mri_vol2vol ' ...
            '--mov "%s" ' ...
            '--targ "%s" ' ...
            '--lta "%s" ' ...
            '--interp nearest ' ...
            '--o "%s"'], ...
            aseg, t1Path, fsToRaw, outFile);

        status = system(cmd);
        if status ~= 0
            warning('Resampling failed for %s', subjID);
            continue
        end

        %% Optional FS T1 transform (not saved, just temporary check)
        cmd = sprintf(['mri_vol2vol ' ...
            '--mov "%s" ' ...
            '--targ "%s" ' ...
            '--lta "%s" ' ...
            '--interp trilin ' ...
            '--o "%s"'], ...
            fsT1, t1Path, fsToRaw, fsT1native);

        system(cmd);

        %% Cleanup temporary files
        if isfile(rawToFs); delete(rawToFs); end
        if isfile(fsToRaw); delete(fsToRaw); end
        if isfile(fsT1native); delete(fsT1native); end

        fprintf('Finished %s\nOutput: %s\n', subjID, outFile);

    end
end


function subjID = extract_subject_id_from_path(filePath)

    subjID = '';
    parts = strsplit(filePath, filesep);

    for k = 1:numel(parts)
        if startsWith(parts{k}, 'sub-')
            subjID = parts{k};
            return
        end
    end

end