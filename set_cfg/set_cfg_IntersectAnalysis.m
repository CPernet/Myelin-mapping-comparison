function cfg = set_cfg_IntersectAnalysis(path2QSIprepdir, projectFolder, bidsDerivFolder)

cfg = struct();
cfg.outDir = fullfile(projectFolder, 'Dissemination', 'intersectanalysis');
cfg.labelRootDir = path2QSIprepdir;
cfg.labelPattern = 'desc-aparc_aseg.nii.gz';
cfg.c1RootDir = fullfile( ...
    bidsDerivFolder, ...
    'pipeline-bids_anat_process_onACPCt1w', ...
    'derivatives', ...
    'SPM12_pipeline');
cfg.c1Pattern = 'label-GM*probseg.nii';
cfg.roiMapFile = fullfile(projectFolder, 'Code', 'src', 'roi_map.txt');

end