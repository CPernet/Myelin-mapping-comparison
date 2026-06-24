function cfg = set_cfg_ROIThresholdedWorkflow(projectFolder, bidsDerivFolder, path2R1mapdir, path2T1T2dir, path2QSIprepdir, path2QSIrecondir, path2FSdir, roiAnalysisRoot)

cfg = struct();
cfg.analysisTag = 'c1gt0p40';
cfg.roiAnalysisRoot = roiAnalysisRoot;
cfg.caseRoot = fullfile(roiAnalysisRoot, cfg.analysisTag);
cfg.runROIQC = true;
cfg.roiQCCollapseHemispheres = false;
cfg.metricOrderRoiOrdering = 'sagittalFixed';
cfg.c1Threshold = 0.4;
cfg.extractionCfg = set_cfg_ROIvalueextraction( ...
	projectFolder, bidsDerivFolder, path2R1mapdir, path2T1T2dir, ...
	path2QSIprepdir, path2QSIrecondir, path2FSdir, roiAnalysisRoot, ...
	true, cfg.c1Threshold, cfg.analysisTag);
cfg.roiTablepath = fullfile(cfg.caseRoot, 'all_subjects_roi_values.csv');
cfg.roiTablepathResiduals = fullfile(cfg.caseRoot, 'all_subjects_roi_values_with_residuals.csv');
cfg.roiTableWithSubjectInfo = fullfile(cfg.caseRoot, 'subject_info', 'all_subjects_roi_values_with_subjectinfo.csv');

end