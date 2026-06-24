function cfg = set_cfg_NormalizeAparcAseg(path2QSIprepdir,bidsDerivFolder,outDir)
cfg = struct();
cfg.labelRootDir = path2QSIprepdir;
cfg.labelPattern = 'space-ACPC_desc-aparc_aseg.nii.gz';
cfg.defRootDir   = fullfile( ...
    bidsDerivFolder, ...
    'pipeline-bids_anat_process_onACPCt1w', ...
    'derivatives', ...
    'SPM12_pipeline');
cfg.defPattern   = 'y_*.nii';
cfg.c1RootDir    = cfg.defRootDir;
cfg.c1Pattern    = 'label-GM_probseg.nii';
cfg.applyC1Mask = true;        % ON/OFF switch
cfg.c1Threshold = 0.4; 
cfg.outDir       = outDir;
cfg.voxelSize          = [1 1 1];
end