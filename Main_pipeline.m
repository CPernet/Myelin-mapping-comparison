%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% In this project, I compare R1maps (T1 recovery time), to T1w/T2w ratio maps   %%% 
%%% and NODDI parameters maps derived from DWI, focusing on grey matter           %%%
%%% Kalle Falk 2026                                                               %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%      Initialization     %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% --------------------------------------------------------------------------------%
% 1) Take care of installs, paths, and file handling                               %
%---------------------------------------------------------------------------------%

currentFolder = pwd;
[Ffilt,T1andT2pairs , t1wACPCfiles, mp2ragemag1files, subjectsKeep] = intialize_analysis(currentFolder);
load(fullfile(fileparts(currentFolder),'workspacefiles','dirpaths.mat'))

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%     Imaging Workflow    %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ---------------------------------------------------------------------------------%
% 2) make the tissue segmentation, ratio maps and R1maps all in subject space       %
% ----------------------------------------------------------------------------------%
[subs2keepAfterproc] = compute_subjects_maps(subjectsKeep,t1wACPCfiles,T1andT2pairs,mp2ragemag1files,bidsRawFolder,path2T1T2dir,path2R1mapdir);
if isstring(subs2keepAfterproc)
    subs2keepAfterproc = cellstr(subs2keepAfterproc(:));
end

%% ---------------------------------------------------------------------------------%
% 3) Use existing FS data, use QC, fix some subjects if needed                      %
%-----------------------------------------------------------------------------------%
check_FS_data(subs2keepAfterproc,path2rawFSdir,path2FSdir)

%% ---------------------------------------------------------------------------------%
% 4) Upsample NODDI-maps to match T1w AC-PC-aligned voxelgrid                         %
% ----------------------------------------------------------------------------------%

% Images are upsampled to [193, 224, 193] dimensions and a voxelsize of 1 mm isotropic.
% Each Noddimap is resliced to the voxel grid of the reference t1w-ACPC image 
% using SPM trilinear interpolation.
reslice_NODDI_maps(subs2keepAfterproc,path2QSIrecondir,path2QSIprepdir)

% QC of resclicing perform quality check of upsampling method for our noddi maps
subID = 'sub-58240';
qc_coreg_write_noddi_one_subject(subID) %coreg upsampled image to t1w-acpc and see effect visually and through transformation matrix change.
qc_histogram_noddi(subID) % compare histogram of noddimaps pre and post resclicing

%% ---------------------------------------------------------------------------------%
% 5) move aparc+aseg.mgz files to same voxelgrid as T1w-ACPC image                  %
% ----------------------------------------------------------------------------------%

% Estimates a rigid registration between the T1w AC-PC-aligned and
% FreeSurfer T1.mgz, then resamples aparc+aseg.mgz into native T1w space
% using nearest-neighbour interpolation.
convert_aparcAseg_to_native_t1(path2QSIprepdir,'_space-ACPC_desc-preproc_T1w.nii.gz',path2FSdir)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%     Image Analysis  1   %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% ---------------------------------------------------------------------------------%
% 6) Perform analysis of tissue class thresholding thresholding                     %
% ----------------------------------------------------------------------------------%

% 1st we check how tissue maps should be thresholded.
% Most analyses use FS parcels and report NODDI average values.
% FS parcels are however deterministic by default and some voxels can
% include white matter and CSF, and thus low probability to be grey
% matter. We therefore use the SPM c1map removing subcortical areas and 
% cerebellum and look at how R1, ratio and ICVF change by theresholding
% from 0.1 to 0.9. The derivative flattening will indicate when such values
% are stable, and therefore provide guidance on how to analyse images in
% general
 

tissueAnalysisRoot = fullfile(projectFolder, 'Dissemination', 'tissue_class_analysis_june13_newrun');
BIDSNODDIfile = fullfile(projectFolder, 'Dissemination', 'BDD_NODDI_DBprojectKalle.xlsx');
maxSubjectsToRun = inf; % set e.g. 10 to only process the first 10 subjects; inf for all
useErodedSubcorticalAsegGM = true; % true = thresholded subcortical GM uses eroded aseg labels instead of GM-probability thresholding
 
run_tissue_class_analysis(projectFolder, bidsDerivFolder, path2QSIprepdir, path2R1mapdir, path2T1T2dir, path2QSIrecondir, path2FSdir, BIDSNODDIfile, tissueAnalysisRoot, ...
     'analysisTag', 'c1gt0p40', ...
     'operatingThreshold', 0.40, ...
     'thresholdGrid', 0.10:0.10:0.90, ...
     'metricNames', {'R1map','Ratio','ICVF','OD','ISOVF'}, ...
     'useErodedSubcorticalAsegGM', useErodedSubcorticalAsegGM, ...
     'maxSubjectsToRun', maxSubjectsToRun, ...
     'maxSubjectsForHist',5); %set 3 normally but it is slow so now I set it to 0

% Run R plotting for tissue-class analysis (use tissueAnalysisRoot as both input and output)

tissueAnalysisTables = fullfile(tissueAnalysisRoot,'c1gt0p40','metric_tables');
tissueAnalysisFigureOutput = fullfile(tissueAnalysisRoot,'c1gt0p40','R_figures_final');
rScriptsDir = fullfile(projectFolder, 'Code', 'src', 'R-scripts');
plotTissueScript = fullfile(rScriptsDir, 'plot_tissue_class_analysis_from_tables_rowscaled_groups.R');
cmd = sprintf('Rscript "%s" "%s" "%s"', plotTissueScript, tissueAnalysisTables, tissueAnalysisFigureOutput);
[status, output] = system(cmd);

fprintf('Tissue-class plots saved under: %s\n', tissueAnalysisFigureOutput);


% Bin-based analysis and visualization. 
% Linearised sequantial colormap made using https://github.com/CPernet/brain_colours, 
% to achieve perceptually uniform sequential colormaps 
subjectId = 'sub-58246';
outDir = fullfile(projectFolder, 'Dissemination', 'overlay_analysis_viridis_BC');
outDontKnowWhat3 = run_c1_bin_overlay_analysis_subject_linerized_cmap(projectFolder, bidsDerivFolder, path2R1mapdir, subjectId, outDir);

% Knowing that we need 0.4 threshold, we can check how those parameters are correlated
% and if thresholding makes a difference -- this means when using R1,
% ratio, and ICVF in grey matter, we are talking about the same thing if
% well correlated correlations for all metrics for c1>0, for all c1>=0.4, for all FS parcels, for all FS
% parcels intersected with c1>0.4 (note c1 is without subcortical and cerebellum)


%% ---------------------------------------------------------------------------------%
%  7) Intersect analysis                                                           %
% ----------------------------------------------------------------------------------%

% Using the FS-labels and GM-propsegs thresholded at 0.4, (found step above)
% Here intersect c1 and apark+aseg. A table is
% output with number of voxels for each label pre- and post intersect.
% also mask are output of the intersected labels for visual inspection.
% This indicates how many voxels are removed for each parcel

cfgIntersect = set_cfg_IntersectAnalysis(path2QSIprepdir, projectFolder, bidsDerivFolder);
resultsTable = count_labels_with_c1_intersection( ...
    cfgIntersect.labelRootDir, cfgIntersect.labelPattern, ...
    cfgIntersect.c1RootDir, cfgIntersect.c1Pattern, ...
    cfgIntersect.outDir, cfgIntersect.roiMapFile);

% The previously mentioned table is processed to genereate GM label specific average
% label size for the intersect analysis, tabel is saved as
% 'gm_roi_summary_mean_variance.csv'
postprocess_gm_roi_tables(fullfile(cfgIntersect.outDir, 'label_c1_intersection_counts.csv'), cfgIntersect.outDir)

%% ---------------------------------------------------------------------------------%
% 8) Voxelwise correlation analysis with permutation-based significance testing     %
%-----------------------------------------------------------------------------------%

% we look at the correlation voxel wise for each metric, 
% we warp maps into MNI-space using previously acquried SPM deformation fields.
% In standard space we iterate for every voxels to compute the correations
outDirVoxelwisecorrelation = fullfile(projectFolder, 'data', 'derivatives', 'voxelwise_mni_correlations');
[cfg, cfgPerm] = set_cfg_VoxelwiseCorrelation(bidsDerivFolder,path2R1mapdir,...
    path2T1T2dir,path2QSIrecondir,outDirVoxelwisecorrelation);

% Permutation test using max-statistic approach:
% Generate 1000 null distributions by subject-label permutation,
% extract max(|r|) from each null map, and threshold at 95th percentile.
out_voxelwise_perm = voxelwise_mni_metric_permutation_correlations(cfgPerm);

% Spatially normalize cortical labels for identifying region of clusters with high correlation
outDirMNImasks = fullfile(projectFolder, 'data', 'derivatives', 'voxelwise_mni_correlations_masks');
cfg = set_cfg_NormalizeAparcAseg(path2QSIprepdir,bidsDerivFolder,outDirMNImasks);
out = build_group_aparc_aseg_overlap_standardspace_spm(cfg);

cfgQC = set_cfg_MNImaskQC(projectFolder, outDirMNImasks);
outQC = make_group_label_overlap_qc_figures(cfgQC);


%% --------------------------------------------------------------------------------------%
% 9) Cortical vs subcortical region difference and implications on metric difference    %
%----------------------------------------------------------------------------------------%
% Knowing that correlations in GM break down subcortically, we check how
% those metrics are different in cortical vs subcortical regions.
% PVE mitigation is performed based on threshold mechanisms learned in
% earlier analysis (0.4 >= c1 for cortical GM, erosion of outer layer for
% subcortical GM).

corticalSubcorticalRoot = fullfile(projectFolder, 'Dissemination', 'cortical_subcortical_difference');
roimap = fullfile(projectFolder, 'Code', 'src', 'roi_map.txt');

% extract region values
cfgCorticalSubcortical = set_cfg_CorticalSubcortical(path2QSIprepdir,path2R1mapdir,path2T1T2dir,path2QSIrecondir,corticalSubcorticalRoot,roimap,bidsDerivFolder);
outCorticalSubcorticalThr = extract_precentral_subcortical_metric_summary(cfgCorticalSubcortical);

% run difference analysis
corticalSubcorticalAnalysisDir = fullfile(corticalSubcorticalRoot, 'difference_analysis_thresholded');
run_precentral_subcortical_difference_analysis(outCorticalSubcorticalThr.summaryCsv, corticalSubcorticalAnalysisDir);

% Generate plots for the thresholded difference analysis
run_plotting_gm_difference(projectFolder,corticalSubcorticalAnalysisDir)


% Coregister orginal anatomical T1w and T2w to ACPC space
structuralCoregRoot = '/bidsderiv/BrainDrugs-Depression/pipeline-T1w_T2w_ACPC';
outStructCoreg = coregister_raw_t1w_t2w_to_acpc_for_subjects( ...
    outCorticalSubcorticalThr.summaryCsv, bidsRawFolder, path2QSIprepdir, structuralCoregRoot);
whitelistSubjects = unique(string(outCorticalSubcorticalThr.subjectTable.subject));

% Extract region values for coregistered raw images
cfgStructThr = set_cfg_CorticalSubcorticalStructural( ...
    path2QSIprepdir, bidsDerivFolder, corticalSubcorticalRoot, roimap, ...
    outStructCoreg.processingLogCsv, whitelistSubjects);
outStructThr = extract_precentral_subcortical_structural_summary(cfgStructThr);

% Run difference analysis 
structDiffOutDirThr = fullfile(cfgStructThr.analysisRoot, 'difference_analysis_thresholded');
run_precentral_subcortical_difference_analysis_flexible( ...
    outStructThr.summaryCsv, structDiffOutDirThr, ...
    {'t1w_rawcoreg','t2w_rawcoreg'}, {'T1w(raw->ACPC)','T2w(raw->ACPC)'}, ...
    [0.12 0.47 0.71; 0.85 0.33 0.10]);



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%     Image Analysis  2   %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% ----------------------------------------------------------------------------------%
% 10) ROI-level Distribution diagnostics (tissue + ROI + high/mid/low scatter)       %
%------------------------------------------------------------------------------------%
roiAnalysisRoot = fullfile(projectFolder,'Dissemination','roi_value_analysis_29may_updatedicvf');
run_distribution_analysis(projectFolder, ...
     'roiAnalysisRoot', roiAnalysisRoot, ...
     'figuresRoot', fullfile(projectFolder, 'Figures', 'distribution_analysis_latest'));


%% ---------------------------------------------------------------------------------%
% 11) ROI-wise correlation analysis of the neocrotex                                % 
% ----------------------------------------------------------------------------------%

BIDSNODDIfile = fullfile(projectFolder,'Dissemination','BDD_NODDI_DBprojectKalle.xlsx');
roiCfg = set_cfg_ROIThresholdedWorkflow(projectFolder,bidsDerivFolder,path2R1mapdir,path2T1T2dir,path2QSIprepdir,path2QSIrecondir,path2FSdir,roiAnalysisRoot);
metricOrderRoiOrdering = roiCfg.metricOrderRoiOrdering;

% extract ROI summary statistics acorss maps and subjects
extract_roi_values(roiCfg.extractionCfg);

% run the correlation anaysis
roiCaseThresholded = run_roi_correlation_analysis_case(roiCfg.roiTablepath, roiCfg.caseRoot, BIDSNODDIfile, roiCfg.runROIQC, metricOrderRoiOrdering, roiCfg.roiQCCollapseHemispheres);


%% ---------------------------------------------------------------------------------%
% 12) Permutation analysis of raw vs residual correlation structure                 %
% ----------------------------------------------------------------------------------%

run_correlation_permutation_analysis_case(roiCfg.caseRoot, ...
    'nPermutations', 5000, ...
    'rngSeed', 1, ...
    'metricLabels', {'R1','Ratio','ICVF'});

%% ----------------------------------------------------------------------------------%
% 13) Compare saved covariance matrices                                              %
% -----------------------------------------------------------------------------------%

% Reuse the already-saved matrix CSVs; do not rebuild extraction/covariance.
% Matrix size is auto-resolved to the largest shared tag (e.g., 186x186).
metricCfg = struct('ordering', 'metric', 'metricLabels', {{'R1','Ratio','ICVF'}});

[thresholdedRawMetric, thresholdedResidualMetric, tagMR] = resolve_shared_matrix_pair(fullfile(roiCfg.caseRoot, 'covariance', 'raw'), fullfile(roiCfg.caseRoot, 'covariance', 'residuals'), 'metricOrder');

compare_saved_matrix_csvs(thresholdedRawMetric, thresholdedResidualMetric, fullfile(roiCfg.caseRoot, 'matrix_comparisons', 'metricOrder', 'thresholded_raw_vs_residual'), 'thresholded_raw_vs_residual', metricCfg);

% Compare raw vs residual cross-metric distributions (e.g., R1-Ratio), for thresholded case
thresholdedTotalBlockOutDir = fullfile(roiCfg.caseRoot, 'matrix_comparisons', 'metricOrder', 'cross_metric_distributions', 'thresholded_total_block_correlation');
run_total_block_correlation_analysis_case(roiCfg.caseRoot, thresholdedTotalBlockOutDir);

thresholdedSubcorticalTotalBlockOutDir = fullfile(roiCfg.caseRoot, 'matrix_comparisons', 'metricOrder', 'cross_metric_distributions', 'thresholded_total_block_correlation_subcortical');
run_total_block_correlation_analysis_case_subcortical(roiCfg.caseRoot, thresholdedSubcorticalTotalBlockOutDir);
    
%save(fullfile(fileparts(path2codefolder),'workspacefiles/correlationRoiworkspace.mat'))

%% ---------------------------------------------------------------------------------%%
% 14) Leave-one-covariate-out residualization analysis                              %
%-----------------------------------------------------------------------------------%%

nLOOPermutations = 1000; 
looPermutationSeed = 1;

% do cortical
looOutThresholded = run_roi_correlation_analysis_case_LOO(roiCfg.roiTablepath, roiCfg.caseRoot, BIDSNODDIfile, roiCfg.runROIQC, metricOrderRoiOrdering, roiCfg.roiQCCollapseHemispheres);
run_roi_covariate_resampling_analysis_case_LOO(looOutThresholded, nLOOPermutations, looPermutationSeed);

% do subcortical
looOutThresholdedSubcortical = run_roi_correlation_analysis_case_LOO_subcortical(roiCfg.roiTablepath, roiCfg.caseRoot, BIDSNODDIfile, roiCfg.runROIQC, metricOrderRoiOrdering, roiCfg.roiQCCollapseHemispheres);
run_roi_covariate_resampling_analysis_case_LOO_subcortical(looOutThresholdedSubcortical, nLOOPermutations, looPermutationSeed);

%plot LOO violins
looPlotScript = fullfile(projectFolder, 'Code', 'src', 'R-scripts', 'visualize_roi_covariate_loo_analysis_v3.R');
looPlotOutDir = fullfile(looOutThresholded.subjectInfoDir, 'loo_plots_v3');
cmd = sprintf('LOO_SUMMARY_CSV="%s" LOO_PLOT_DIR="%s" Rscript "%s"', looOutThresholded.roiCovariateLooSummaryFile, looPlotOutDir, looPlotScript);
[status, output] = system(cmd);


looPlotScript = fullfile(projectFolder, 'Code', 'src', 'R-scripts', 'visualize_roi_covariate_loo_analysis_v4.R');
looSubjectInfoDir = '/indirect/student/kallefalk/MSc_project/Dissemination/roi_value_analysis_29may_latest/c1gt0p40/subject_info/';
looPlotOutDir = fullfile(looSubjectInfoDir, 'loo_plots_v4');
cmd = sprintf('LOO_SUMMARY_CSV="%s" LOO_PLOT_DIR="%s" Rscript "%s"',...
    fullfile(looSubjectInfoDir,'roi_covariate_loo_summary.csv'),...
    looPlotOutDir, looPlotScript);
[status, output] = system(cmd);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%     Image Analysis  3   %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


sameRoiVoxelwiseCfg = set_cfg_SameRoiVoxelwiseVolumeAnalysis(projectFolder, roiCfg);
run_same_roi_voxelwise_volume_analysis(sameRoiVoxelwiseCfg);

sameRoiHeterogeneityCfg = set_cfg_SameRoiDistributionHeterogeneityAnalysis(projectFolder, roiCfg);
run_same_roi_distribution_heterogeneity_analysis(sameRoiHeterogeneityCfg);





