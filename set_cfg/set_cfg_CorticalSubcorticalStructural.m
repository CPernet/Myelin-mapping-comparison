function cfg = set_cfg_CorticalSubcorticalStructural(path2QSIprepdir, bidsDerivFolder, corticalSubcorticalRoot, roimap, coregLogCsv, subjectWhitelist)

if nargin < 6 || isempty(subjectWhitelist)
    subjectWhitelist = strings(0,1);
end

cfg = struct();
cfg.analysisRoot = fullfile(corticalSubcorticalRoot, 'raw_structural_acpc');
cfg.labelRootDir = path2QSIprepdir;
cfg.labelPattern = 'space-ACPC_desc-aparc_aseg.nii.gz';
cfg.coregLogCsv = coregLogCsv;
cfg.outDir = fullfile(cfg.analysisRoot, 'thresholded');
cfg.roiMapFile = roimap;
cfg.subjectWhitelist = string(subjectWhitelist(:));
cfg.saveQCPlots = true;
cfg.qcSubjectIDs = {};
cfg.useC1ForCorticalROIs = true;
cfg.c1RootDir = fullfile( ...
    bidsDerivFolder, ...
    'pipeline-bids_anat_process_onACPCt1w', ...
    'derivatives', ...
    'SPM12_pipeline');
cfg.c1Pattern = 'label-GM*probseg.nii';
cfg.c1Threshold = 0.4;
cfg.erodeSubcorticalROIs = true;
cfg.numErosionLayers = 1;

end