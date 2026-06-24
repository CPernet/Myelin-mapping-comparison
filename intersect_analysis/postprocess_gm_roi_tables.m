function postprocess_gm_roi_tables(inputCsv, outDir)
% postprocess_gm_roi_tables
%
% Reads the output table from count_labels_with_c1_intersection and creates:
%   1) GM-only per-subject table
%   2) ROI-level summary table (mean + variance across subjects)
%   3) Subject-level aggregate table for neocortical GM
%   4) Subject-level aggregate table for subcortical GM
%   5) Aggregate summary table (mean + variance across subjects)
%
% INPUTS
%   inputCsv : path to label_c1_intersection_counts.csv
%   outDir   : folder to save outputs
%
% NOTES
%   GM ROIs are defined here as:
%     - cortical ROIs with names starting 'ctx-lh-' or 'ctx-rh-'
%     - selected subcortical GM ROIs
%
%   Excluded:
%     WM, ventricles, cerebellar WM, choroid plexus, brain stem, CSF, etc.

    arguments
        inputCsv (1,:) char
        outDir   (1,:) char
    end

    if ~isfile(inputCsv)
        error('Input CSV not found: %s', inputCsv);
    end

    mkdir(outDir);

    T = readtable(inputCsv);

    % ------------------------------------------------------------
    % Define GM ROI classes
    % ------------------------------------------------------------
    roiNames = string(T.roi_name);

    isCorticalGM = startsWith(roiNames, "ctx-lh-") | startsWith(roiNames, "ctx-rh-");

    subcorticalGMList = string({ ...
        'Left-Thalamus', ...
        'Left-Caudate', ...
        'Left-Putamen', ...
        'Left-Pallidum', ...
        'Left-Hippocampus', ...
        'Left-Amygdala', ...
        'Left-Accumbens-area', ...
        'Left-VentralDC', ...
        'Right-Thalamus', ...
        'Right-Caudate', ...
        'Right-Putamen', ...
        'Right-Pallidum', ...
        'Right-Hippocampus', ...
        'Right-Amygdala', ...
        'Right-Accumbens-area', ...
        'Right-VentralDC'});

    isSubcorticalGM = ismember(roiNames, subcorticalGMList);

    isGM = isCorticalGM | isSubcorticalGM;

    Tgm = T(isGM, :);

    % Add ROI class
    roiClass = strings(height(Tgm),1);
    roiClass(startsWith(string(Tgm.roi_name), "ctx-lh-") | startsWith(string(Tgm.roi_name), "ctx-rh-")) = "NeocorticalGM";
    roiClass(ismember(string(Tgm.roi_name), subcorticalGMList)) = "SubcorticalGM";
    Tgm.roi_class = roiClass;

    % Sort for readability
    Tgm = sortrows(Tgm, {'roi_class','roi_name','subject_id','session_id'});

    % ------------------------------------------------------------
    % Save GM-only subject-level table
    % ------------------------------------------------------------
    gmCsv = fullfile(outDir, 'gm_roi_subject_level.csv');
    gmMat = fullfile(outDir, 'gm_roi_subject_level.mat');

    writetable(Tgm, gmCsv);
    save(gmMat, 'Tgm');

    % ------------------------------------------------------------
    % ROI-level summary table: mean + variance across subjects
    % ------------------------------------------------------------
    G = groupsummary(Tgm, {'roi_class','roi_name'}, {'mean','var'}, ...
        {'n_vox_total','n_vox_c1_0_to_0p4','n_vox_c1_0p4_to_1', ...
         'frac_c1_0_to_0p4','frac_c1_0p4_to_1','frac_outside_c1_range'});

    roiSummaryCsv = fullfile(outDir, 'gm_roi_summary_mean_variance.csv');
    roiSummaryMat = fullfile(outDir, 'gm_roi_summary_mean_variance.mat');

    writetable(G, roiSummaryCsv);
    save(roiSummaryMat, 'G');

    % ------------------------------------------------------------
    % Subject-level aggregate table:
    % sum across all neocortical or subcortical GM ROIs per subject
    % ------------------------------------------------------------
    subjectKey = strcat(string(Tgm.subject_id), "__", string(Tgm.session_id));
    Tgm.subject_session_key = subjectKey;

    [grpID, subjKeys, roiClasses] = findgroups(Tgm.subject_session_key, Tgm.roi_class);

    subjectAgg = table;
    subjectAgg.subject_session_key = subjKeys;
    subjectAgg.roi_class = roiClasses;

    % Split subject/session back out
    subjectAgg.subject_id = strings(height(subjectAgg),1);
    subjectAgg.session_id = strings(height(subjectAgg),1);

    for i = 1:height(subjectAgg)
        parts = split(subjectAgg.subject_session_key(i), "__");
        subjectAgg.subject_id(i) = parts(1);
        if numel(parts) >= 2
            subjectAgg.session_id(i) = parts(2);
        else
            subjectAgg.session_id(i) = "";
        end
    end

    subjectAgg.n_vox_total = splitapply(@sum, Tgm.n_vox_total, grpID);
    subjectAgg.n_vox_c1_0_to_0p4 = splitapply(@sum, Tgm.n_vox_c1_0_to_0p4, grpID);
    subjectAgg.n_vox_c1_0p4_to_1 = splitapply(@sum, Tgm.n_vox_c1_0p4_to_1, grpID);
    subjectAgg.n_vox_outside_c1_range = splitapply(@sum, Tgm.n_vox_outside_c1_range, grpID);

    % Recompute fractions from summed counts
    subjectAgg.frac_c1_0_to_0p4 = subjectAgg.n_vox_c1_0_to_0p4 ./ subjectAgg.n_vox_total;
    subjectAgg.frac_c1_0p4_to_1 = subjectAgg.n_vox_c1_0p4_to_1 ./ subjectAgg.n_vox_total;
    subjectAgg.frac_outside_c1_range = subjectAgg.n_vox_outside_c1_range ./ subjectAgg.n_vox_total;

    subjectAgg = sortrows(subjectAgg, {'roi_class','subject_id','session_id'});

    aggSubjectCsv = fullfile(outDir, 'gm_aggregate_subject_level.csv');
    aggSubjectMat = fullfile(outDir, 'gm_aggregate_subject_level.mat');

    writetable(subjectAgg, aggSubjectCsv);
    save(aggSubjectMat, 'subjectAgg');

    % ------------------------------------------------------------
    % Aggregate summary table: mean + variance across subjects
    % ------------------------------------------------------------
    aggSummary = groupsummary(subjectAgg, {'roi_class'}, {'mean','var'}, ...
        {'n_vox_total','n_vox_c1_0_to_0p4','n_vox_c1_0p4_to_1', ...
         'frac_c1_0_to_0p4','frac_c1_0p4_to_1','frac_outside_c1_range'});

    aggSummaryCsv = fullfile(outDir, 'gm_aggregate_summary_mean_variance.csv');
    aggSummaryMat = fullfile(outDir, 'gm_aggregate_summary_mean_variance.mat');

    writetable(aggSummary, aggSummaryCsv);
    save(aggSummaryMat, 'aggSummary');

    fprintf('Saved:\n');
    fprintf('  %s\n', gmCsv);
    fprintf('  %s\n', roiSummaryCsv);
    fprintf('  %s\n', aggSubjectCsv);
    fprintf('  %s\n', aggSummaryCsv);
end