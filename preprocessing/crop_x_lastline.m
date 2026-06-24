function outpath = crop_x_lastline(infile)
    % Crop last voxel line in x-direction (dim 1).
    % Accepts .nii or .nii.gz
    % If input is .gz, it is temporarily unzipped and the temporary
    % unzipped original is deleted at the end.
    %
    % Output is always an uncompressed NIfTI:
    %   <originalname>_resized.nii

    infile = unwrap_path(infile);

    tempUnzipped = '';
    cleanupObj = onCleanup(@() local_cleanup(tempUnzipped));

    % Handle .nii.gz input
    if endsWith(infile, '.nii.gz')
        tmp = gunzip(infile);
        tempUnzipped = tmp{1};   % path to temporary unzipped .nii
        workfile = tempUnzipped;
    elseif endsWith(infile, '.nii')
        workfile = infile;
    else
        error('Input must be .nii or .nii.gz: %s', infile);
    end

    % Load image
    V = spm_vol(workfile);
    Y = spm_read_vols(V);

    % Crop last line in first dimension
    if size(Y,1) < 2
        error('Cannot crop x dimension: first dimension is < 2 for %s', workfile);
    end
    Yc = Y(1:end-1,:,:);

    % Build output filename
    outpath = add_suffix_nii(workfile, '_resized');

    % Update header
    Vout = V;
    Vout.fname = outpath;
    Vout.dim   = size(Yc);

    % No affine change needed because we remove the LAST x slice
    % and keep voxel (1,1,1) fixed in world coordinates.

    % Write output
    spm_write_vol(Vout, Yc);
end

function out = add_suffix_nii(inpath, suffix)
    % Ensures output ends with .nii
    [p,n,e] = fileparts(inpath);
    if strcmp(e, '.gz')
        [p2,n2,e2] = fileparts(fullfile(p,n)); %#ok<ASGLU>
        if ~strcmp(e2, '.nii')
            error('Expected .nii.gz input, got: %s', inpath);
        end
        out = fullfile(p2, [n2 suffix e2]);
    else
        out = fullfile(p, [n suffix e]);
    end
end

function local_cleanup(tempUnzipped)
    if ~isempty(tempUnzipped) && exist(tempUnzipped, 'file')
        delete(tempUnzipped);
    end
end

function p = unwrap_path(x)
    if iscell(x), x = x{1}; end
    if isstring(x), x = char(x); end
    p = x;
end