function cfg = set_cfg_VoxelwiseIqrAnalysis(projectFolder, roiCfg, outDirVoxelwisecorrelation, outDirMNImasks)
% SET_CFG_VOXELWISEIQRANALYSIS
% Build cfg for run_voxelwise_iqr_dynamic_range_analysis.
%
% Inputs:
%   projectFolder            - root project folder
%   roiCfg                   - output of set_cfg_ROIThresholdedWorkflow
%   outDirVoxelwisecorrelation - voxelwise correlation output root
%                                (contains observed_maps/ subfolder)
%   outDirMNImasks           - output of set_cfg_NormalizeAparcAseg
%                                (contains group_atlas/maxlabel.nii)

cfg = struct();

% Where to write outputs (3D IQR NIfTIs, CSV, figures)
cfg.outputRoot = fullfile(roiCfg.caseRoot, 'voxelwise_iqr_dynamic_range');

% Root containing per-subject MNI-space metric maps (normalized_mni/)
cfg.mniMapRoot = fullfile(outDirVoxelwisecorrelation, 'normalized_mni');

% Parcellation label map produced by build_group_aparc_aseg_overlap_standardspace_spm
cfg.mniLabelMap = fullfile(outDirMNImasks, 'group_atlas', 'maxlabel.nii');

% Same-ROI cross-metric correlation table (cortical case)
cfg.sameRoiComparisonCsv = fullfile(roiCfg.caseRoot, 'covariance', 'raw', ...
    'same_roi_summary', 'same_roi_cross_metric_correlations.csv');

% Full per-subject ROI extraction table
cfg.roiTableCsv = roiCfg.roiTablepath;

% Metric file patterns (matched inside cfg.mniMapRoot recursively)
cfg.metricNames    = {'R1', 'Ratio', 'ICVF'};
cfg.metricPatterns = { ...
    '_space-ACPC_desc-B1corrected_R1map_MNI.nii', ...
    '_space-ACPC_desc-despiked_Ratiomap_MNI.nii', ...
    'param-icvf_desc-upsampled1mm_dwimap_MNI.nii' };

end
