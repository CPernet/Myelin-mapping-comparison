function cfg = set_cfg_SameRoiDistributionHeterogeneityAnalysis(projectFolder, roiCfg)

cfg = struct();
cfg.analysisTag = 'same_roi_distribution_heterogeneity_analysis';
cfg.outputRoot = fullfile(roiCfg.caseRoot, cfg.analysisTag);
cfg.sameRoiComparisonCsv = fullfile(roiCfg.caseRoot, 'same_roi_voxelwise_volume_analysis', 'all_regions', 'same_roi_volume_vs_voxelwise_comparison.csv');
cfg.roiTableCsv = roiCfg.roiTablepath;
cfg.summaryTableCsv = fullfile(cfg.outputRoot, 'same_roi_distribution_heterogeneity_summary.csv');
cfg.extractionCfg = roiCfg.extractionCfg;
cfg.c1Threshold = roiCfg.c1Threshold;
cfg.useErodedSubcorticalAsegGM = logical(roiCfg.extractionCfg.erodeSubcorticalROIs);
cfg.metricNames = {'R1map','Ratio','ICVF'};
cfg.plotOnly = true;
cfg.plotFull = false;
cfg.plotReduced = true;
cfg.useParallel = true;
cfg.projectFolder = projectFolder;
cfg.roiMapFile = fullfile(projectFolder, 'Code', 'src', 'roi_map.txt');
cfg.reducedNBin = 3;
cfg.reducedClassAware = false;  % true = nBin per class; false = nBin overall (dots still coloured by class)
cfg.roiClass = 'all';   % 'all' | 'cortical' | 'subcortical'


end