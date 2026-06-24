function run_plotting_gm_difference(projectFolder,corticalSubcorticalAnalysisDir)


rScriptsDir = fullfile(projectFolder, 'Code', 'src', 'R-scripts');
plotPrecentralScript = fullfile(rScriptsDir, 'plot_precentral_subcortical_differences.R');
subjectDiffCsvThr = fullfile(corticalSubcorticalAnalysisDir, 'precentral_subcortical_subject_differences.csv');
outDirPlotsThr = corticalSubcorticalAnalysisDir;
cmd = sprintf('Rscript "%s" "%s" "%s"', plotPrecentralScript, subjectDiffCsvThr, outDirPlotsThr);
[status, output] = system(cmd);
fprintf('Saved precentral/subcortical thresholded plots to: %s\n', outDirPlotsThr);
