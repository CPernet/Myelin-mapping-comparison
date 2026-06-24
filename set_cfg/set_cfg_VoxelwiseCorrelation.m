function [cfg, cfgPerm] = set_cfg_VoxelwiseCorrelation(bidsDerivFolder,path2R1mapdir,path2T1T2dir,path2QSIrecondir,outDir)

cfg = struct();

cfg.defRootDir   = fullfile( ...
    bidsDerivFolder, ...
    'pipeline-bids_anat_process_onACPCt1w', ...
    'derivatives', ...
    'SPM12_pipeline');
cfg.defPattern   = 'y_*.nii';

cfg.c1RootDir    = cfg.defRootDir;
cfg.c1Pattern    = 'label-GM_probseg.nii';

cfg.r1RootDir    = path2R1mapdir;
cfg.r1Pattern    = '_space-ACPC_desc-B1corrected_R1map.nii';

cfg.ratioRootDir = path2T1T2dir;
cfg.ratioPattern = '_space-ACPC_desc-despiked_Ratiomap.nii';

cfg.icvfRootDir  = path2QSIrecondir;
cfg.icvfPattern  = 'param-icvf_desc-upsampled1mm_dwimap.nii.gz';

cfg.odRootDir    =  path2QSIrecondir;
cfg.odPattern    = 'param-od_desc-upsampled1mm_dwimap.nii.gz';

cfg.outDir       = outDir;

cfg.c1Threshold  = 0.4;
cfg.voxelSize          = [1 1 1];

cfg.doNormalize = true;
cfg.normInfoFile = fullfile(cfg.outDir, 'normInfo.mat');

cfgPerm = struct();
cfgPerm.outDir = outDir;
cfgPerm.normRootDir = fullfile(outDir,'normalized_mni');
cfgPerm.nPerm = 1000;



end