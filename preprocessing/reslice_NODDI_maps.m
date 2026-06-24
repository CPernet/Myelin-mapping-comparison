function reslice_NODDI_maps(subs2keepAfterproc,path2QSIrecondir,path2QSIprepdir)


% function
% [ICVF_NODDI_upsampled_paths,ISOVF_NODDI_upsampled_paths,OD_NODDI_upsampled_paths]
% = reslice_images()
% Preallocate
ICVF_NODDI_upsampled_paths = cell(numel(subs2keepAfterproc),1);
ISOVF_NODDI_upsampled_paths = cell(numel(subs2keepAfterproc),1);
OD_NODDI_upsampled_paths = cell(numel(subs2keepAfterproc),1);

spm('defaults','fmri');
spm_jobman('initcfg');

for s = 1:numel(subs2keepAfterproc)

    subID = subs2keepAfterproc{s};

    path2subjectnoddiBIDS_folder = fullfile(path2QSIrecondir, subID);
    path2subjectt1wACPC_file = fullfile(path2QSIprepdir,subID,'anat',sprintf('%s_space-ACPC_desc-preproc_T1w.nii.gz',subID));

    if ~exist(path2subjectnoddiBIDS_folder, 'dir')
        continue
    end

    if ~exist(path2subjectt1wACPC_file, 'file')
        warning('Missing T1w AC-PC reference for %s, skipping.', subID);
        continue
    end

    dwiDir = fullfile(path2subjectnoddiBIDS_folder, 'dwi');

    % default filenames 
    ICVF_NODDIsubjectpath = fullfile(dwiDir, ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-icvf_dwimap.nii.gz', subID));
    ISOVF_NODDIsubjectpath = fullfile(dwiDir, ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-isovf_dwimap.nii.gz', subID));
    OD_NODDIsubjectpath = fullfile(dwiDir, ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-od_dwimap.nii.gz', subID));

    % special case
    if strcmp(subID, "sub-59136")
        ICVF_NODDIsubjectpath = fullfile(dwiDir, ...
            sprintf('%s_acq-mb_dir-AP_space-ACPC_model-noddi_param-icvf_dwimap.nii.gz', subID));
        ISOVF_NODDIsubjectpath = fullfile(dwiDir, ...
            sprintf('%s_acq-mb_dir-AP_space-ACPC_model-noddi_param-isovf_dwimap.nii.gz', subID));
        OD_NODDIsubjectpath = fullfile(dwiDir, ...
            sprintf('%s_acq-mb_dir-AP_space-ACPC_model-noddi_param-od_dwimap.nii.gz', subID));
    end

    % desired output names 
    ICVF_NODDIsubjectpath_new = fullfile(dwiDir, ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-icvf_desc-upsampled1mm_dwimap.nii.gz', subID));
    ISOVF_NODDIsubjectpath_new = fullfile(dwiDir, ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-isovf_desc-upsampled1mm_dwimap.nii.gz', subID));
    OD_NODDIsubjectpath_new = fullfile(dwiDir, ...
        sprintf('%s_acq-mb_space-ACPC_model-noddi_param-od_desc-upsampled1mm_dwimap.nii.gz', subID));

    % remove dir-AP in output name for the special subject if you want exact provenance
    if strcmp(subID, "sub-59136")
        ICVF_NODDIsubjectpath_new = fullfile(dwiDir, ...
            sprintf('%s_acq-mb_space-ACPC_model-noddi_param-icvf_desc-upsampled1mm_dwimap.nii.gz', subID));
        ISOVF_NODDIsubjectpath_new = fullfile(dwiDir, ...
            sprintf('%s_acq-mb_space-ACPC_model-noddi_param-isovf_desc-upsampled1mm_dwimap.nii.gz', subID));
        OD_NODDIsubjectpath_new = fullfile(dwiDir, ...
            sprintf('%s_acq-mb_space-ACPC_model-noddi_param-od_desc-upsampled1mm_dwimap.nii.gz', subID));
    end

    % reslice all three maps 
    try
        ICVF_NODDI_upsampled_paths{s} = reslice_to_reference( ...
            path2subjectt1wACPC_file, ICVF_NODDIsubjectpath, ICVF_NODDIsubjectpath_new);

        ISOVF_NODDI_upsampled_paths{s} = reslice_to_reference( ...
            path2subjectt1wACPC_file, ISOVF_NODDIsubjectpath, ISOVF_NODDIsubjectpath_new);

        OD_NODDI_upsampled_paths{s} = reslice_to_reference( ...
            path2subjectt1wACPC_file, OD_NODDIsubjectpath, OD_NODDIsubjectpath_new);

        fprintf('Finished reslicing NODDI maps for %s\n', subID);

    catch ME
        warning('Failed for %s: %s', subID, ME.message);
    end
end 
end

function outGzPath = reslice_to_reference(refPath, srcPathGz, outGzPath)
% Reslice srcPathGz to the voxel grid of refPath using SPM trilinear interpolation.
% Input source can be .nii.gz; output is written as .nii.gz with desired name.

    % -------- unzip source if needed --------
    tmpFilesToDelete = {};

    if endsWith(srcPathGz, '.gz')
        tmp = gunzip(srcPathGz);
        srcPath = tmp{1};
        tmpFilesToDelete{end+1} = srcPath;
    else
        srcPath = srcPathGz;
    end

    if endsWith(refPath, '.gz')
        tmp = gunzip(refPath);
        refNii = tmp{1};
        tmpFilesToDelete{end+1} = refNii;
    else
        refNii = refPath;
    end

    if ~exist(srcPath, 'file')
        error('Source file not found: %s', srcPath);
    end
    if ~exist(refNii, 'file')
        error('Reference file not found: %s', refNii);
    end

    % -------- reslice source to reference grid --------
    P = char(refNii, srcPath);

    flags = struct();
    flags.interp = 1;      % trilinear
    flags.wrap   = [0 0 0];
    flags.mask   = 0;
    flags.which  = 1;      % reslice only source, not reference
    flags.mean   = 0;

    spm_reslice(P, flags);

    % SPM writes r<source>.nii in same folder as source
    [srcDir, srcBase, srcExt] = fileparts(srcPath);
    rSrc = fullfile(srcDir, ['r' srcBase srcExt]);

    if ~exist(rSrc, 'file')
        error('Expected resliced file not found: %s', rSrc);
    end

    % -------- move + gzip to desired output name --------
    outNiiPath = erase(outGzPath, '.gz');

    if exist(outNiiPath, 'file')
        delete(outNiiPath);
    end
    if exist(outGzPath, 'file')
        delete(outGzPath);
    end

    movefile(rSrc, outNiiPath, 'f');
    gzip(outNiiPath);
    delete(outNiiPath);

    % -------- cleanup temporary unzips --------
    for k = 1:numel(tmpFilesToDelete)
        if exist(tmpFilesToDelete{k}, 'file')
            delete(tmpFilesToDelete{k});
        end
    end
end

