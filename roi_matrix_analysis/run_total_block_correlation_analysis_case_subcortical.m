function out = run_total_block_correlation_analysis_case_subcortical(caseRoot, outDir, metricLabels)
%RUN_TOTAL_BLOCK_CORRELATION_ANALYSIS_CASE_SUBCORTICAL
% Subcortical wrapper for the total block correlation analysis. This uses
% the subcortical covariance outputs in covariance_subcortical while keeping
% the same six-block similarity layout and raw/residual comparison.

if nargin < 1 || isempty(caseRoot)
    error('caseRoot is required.');
end

if nargin < 2 || isempty(outDir)
    outDir = fullfile(caseRoot, 'covariance_subcortical', 'total_block_similarity');
end

if nargin < 3 || isempty(metricLabels)
    metricLabels = {'R1','Ratio','ICVF'};
end

out = run_total_block_correlation_analysis_case(caseRoot, outDir, metricLabels, 'covariance_subcortical');

end