
function cfgCorticalSubcortical = set_cfg_CorticalSubcortical(path2QSIprepdir,path2R1mapdir,path2T1T2dir,path2QSIrecondir,corticalSubcorticalRoot,roimap,bidsDerivFolder)

cfgCorticalSubcortical = struct();
cfgCorticalSubcortical.labelRootDir = path2QSIprepdir;
cfgCorticalSubcortical.labelPattern = 'space-ACPC_desc-aparc_aseg.nii.gz';
cfgCorticalSubcortical.r1RootDir = path2R1mapdir;
cfgCorticalSubcortical.r1Pattern = '_space-ACPC_desc-B1corrected_R1map.nii';
cfgCorticalSubcortical.ratioRootDir = path2T1T2dir;
cfgCorticalSubcortical.ratioPattern = '_space-ACPC_desc-despiked_Ratiomap.nii';
cfgCorticalSubcortical.noddiRootDir = path2QSIrecondir;
cfgCorticalSubcortical.noddiICVFPattern = 'param-icvf_desc-upsampled1mm_dwimap.nii.gz';
cfgCorticalSubcortical.roiMapFile = roimap;
cfgCorticalSubcortical.saveQCPlots = true;
cfgCorticalSubcortical.qcSubjectIDs = {};
cfgCorticalSubcortical.useC1ForCorticalROIs = true;
cfgCorticalSubcortical.c1RootDir = fullfile(bidsDerivFolder, 'pipeline-bids_anat_process_onACPCt1w', 'derivatives', 'SPM12_pipeline');
cfgCorticalSubcortical.c1Pattern = 'label-GM*probseg.nii';
cfgCorticalSubcortical.c1Threshold = 0.4;
cfgCorticalSubcortical.erodeSubcorticalROIs = true;
cfgCorticalSubcortical.numErosionLayers = 1;
cfgCorticalSubcortical.outDir = fullfile(corticalSubcorticalRoot, 'thresholded');




end