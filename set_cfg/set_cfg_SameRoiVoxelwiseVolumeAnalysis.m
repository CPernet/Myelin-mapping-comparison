function cfg = set_cfg_SameRoiVoxelwiseVolumeAnalysis(projectFolder, roiCfg)

cfg = struct();
cfg.caseRoot = roiCfg.caseRoot;
cfg.subjectInfoCsv = roiCfg.roiTableWithSubjectInfo;
cfg.roiMapFile = fullfile(projectFolder, 'Code', 'src', 'roi_map.txt');
cfg.atlasDir = fullfile(projectFolder, 'data', 'derivatives', 'voxelwise_mni_correlations_masks', 'group_atlas');
%cfg.observedMapsRoot = fullfile(projectFolder, 'data', 'derivatives', 'voxelwise_mni_permutation', 'observed_maps');
cfg.observedMapsRoot = fullfile(projectFolder, 'data_2', 'derivatives', 'voxelwise_mni_correlations', 'observed_maps');
cfg.minVoxelContributorCount = 30;
cfg.outputRoot = fullfile(roiCfg.caseRoot, 'same_roi_voxelwise_volume_analysis_new_run');
cfg.caseSpecs = [ ...
    struct('name', 'cortical', 'sameRoiCsv', fullfile(roiCfg.caseRoot, 'covariance', 'raw', 'same_roi_summary', 'same_roi_cross_metric_correlations.csv'), 'prefix', 'same_roi'), ...
    struct('name', 'subcortical', 'sameRoiCsv', fullfile(roiCfg.caseRoot, 'covariance_subcortical', 'raw', 'same_roi_summary', 'same_roi_cross_metric_correlations.csv'), 'prefix', 'same_roi_subcortical') ];

end