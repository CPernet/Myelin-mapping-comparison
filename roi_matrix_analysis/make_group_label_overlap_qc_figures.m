function out = make_group_label_overlap_qc_figures(cfg)

% -------------------------------------------------------------------------
% MAKE PUBLICATION-READY QC FIGURES FOR GROUP LABEL OVERLAP MAPS
%
% Expected inputs:
%   cfg.overlapDir
%       Output directory from build_group_aparc_aseg_overlap_standardspace_spm
%
% Optional:
%   cfg.labelIDs             - labels to visualize explicitly
%   cfg.labelNames           - containers.Map or struct mapping segID->name
%   cfg.figDirName           - default 'QC_figures'
%   cfg.agreementThresholds  - default [0.25 0.50 0.75]
%   cfg.sliceDim             - default 3
%   cfg.nSlices              - default 9
%   cfg.sliceMode            - 'nonzero' or 'full', default 'nonzero'
%   cfg.compareDir           - second overlapDir for masked/unmasked comparison
%   cfg.compareNameA         - label for main overlapDir, default 'A'
%   cfg.compareNameB         - label for compareDir, default 'B'
%   cfg.makeSvg             - default false
%   cfg.sortLabelsBy         - 'max', 'mean_nonzero', or 'vol50', default 'max'
%
% Outputs:
%   out.figDir
%   out.summaryTable
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% PUBLICATION-READY QC FIGURES FOR GROUP LABEL OVERLAP
% -------------------------------------------------------------------------
% This step summarizes the spatial consistency of normalized aparc+aseg
% labels across subjects and generates publication-ready figures.
%
% The QC outputs include:
%   - whole-brain agreement maps based on the maximum-overlap atlas
%   - label-wise summary plots of overlap strength and agreement volume
%   - multi-panel slice figures for individual labels
%   - optional comparison figures between unmasked and GM-restricted labels
%
% These figures are intended to evaluate whether regions showing weak
% metric correlations also show reduced anatomical consistency after
% normalization to standard space.
% -------------------------------------------------------------------------
if ~isfield(cfg,'figDirName'); cfg.figDirName = 'QC_figures'; end
if ~isfield(cfg,'agreementThresholds'); cfg.agreementThresholds = [0.25 0.50 0.75]; end
if ~isfield(cfg,'sliceDim'); cfg.sliceDim = 3; end
if ~isfield(cfg,'nSlices'); cfg.nSlices = 9; end
if ~isfield(cfg,'sliceMode'); cfg.sliceMode = 'nonzero'; end
if ~isfield(cfg,'makeSvg'); cfg.makeSvg = false; end
if ~isfield(cfg,'sortLabelsBy'); cfg.sortLabelsBy = 'max'; end
if ~isfield(cfg,'compareNameA'); cfg.compareNameA = 'Primary'; end
if ~isfield(cfg,'compareNameB'); cfg.compareNameB = 'Comparison'; end
if ~isfield(cfg,'labelIDs'); cfg.labelIDs = []; end
if ~isfield(cfg,'labelNames'); cfg.labelNames = []; end

requiredFields = {'overlapDir'};
for i = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{i})
        error('Missing cfg field: %s', requiredFields{i});
    end
end

countDir = fullfile(cfg.overlapDir, 'label_counts');
propDir  = fullfile(cfg.overlapDir, 'label_props');
atlasDir = fullfile(cfg.overlapDir, 'group_atlas');

if ~exist(countDir,'dir') || ~exist(propDir,'dir') || ~exist(atlasDir,'dir')
    error('Could not find expected overlap outputs in: %s', cfg.overlapDir);
end

figDir = fullfile(cfg.overlapDir, cfg.figDirName);
mkdir_if_needed(figDir);

% -------------------------------------------------------------------------
% DISCOVER LABEL FILES
% -------------------------------------------------------------------------
countFiles = dir(fullfile(countDir, 'label_*_count.nii'));
propFiles  = dir(fullfile(propDir,  'label_*_prop.nii'));

if isempty(countFiles) || isempty(propFiles)
    error('No label count/prop maps found.');
end

labelIDs_all = extract_label_ids_from_dir(countFiles);

if isempty(cfg.labelIDs)
    labelIDs = labelIDs_all;
else
    labelIDs = cfg.labelIDs(:)';
end

% -------------------------------------------------------------------------
% READ MAXLABEL PROP FOR WHOLE-BRAIN QC
% -------------------------------------------------------------------------
maxPropFile = fullfile(atlasDir, 'maxlabel_prop.nii');
if ~exist(maxPropFile, 'file')
    error('Missing %s', maxPropFile);
end

[maxPropVol, maxPropHdr] = read_nifti(maxPropFile);

% -------------------------------------------------------------------------
% BUILD LABEL SUMMARY TABLE
% -------------------------------------------------------------------------
summaryRows = {};

for k = 1:numel(labelIDs)
    segID = labelIDs(k);

    propFile = fullfile(propDir, sprintf('label_%d_prop.nii', segID));
    countFile = fullfile(countDir, sprintf('label_%d_count.nii', segID));

    if ~exist(propFile,'file') || ~exist(countFile,'file')
        warning('Missing files for label %d; skipping summary', segID);
        continue
    end

    [propVol, ~]  = read_nifti(propFile);
    [countVol, ~] = read_nifti(countFile);

    nz = propVol(propVol > 0);

    if isempty(nz)
        maxProp = 0;
        meanPropNonzero = 0;
        medPropNonzero = 0;
    else
        maxProp = max(nz);
        meanPropNonzero = mean(nz);
        medPropNonzero = median(nz);
    end

    vol25 = nnz(propVol >= 0.25);
    vol50 = nnz(propVol >= 0.50);
    vol75 = nnz(propVol >= 0.75);
    totalNonzero = nnz(propVol > 0);
    maxCount = max(countVol(:));

    labelName = get_label_name(segID, cfg.labelNames);

    summaryRows(end+1,:) = { ... %#ok<AGROW>
        segID, labelName, maxProp, meanPropNonzero, medPropNonzero, ...
        totalNonzero, vol25, vol50, vol75, maxCount};
end

summaryTable = cell2table(summaryRows, 'VariableNames', { ...
    'segid','label_name','max_prop','mean_prop_nonzero','median_prop_nonzero', ...
    'n_nonzero_vox','vol_ge_025','vol_ge_050','vol_ge_075','max_count'});

summaryTable = sort_summary_table(summaryTable, cfg.sortLabelsBy);

writetable(summaryTable, fullfile(figDir, 'label_overlap_summary.csv'));

% -------------------------------------------------------------------------
% WHOLE-BRAIN QC FIGURE: MAXLABEL PROPORTION
% -------------------------------------------------------------------------
make_slice_montage_figure( ...
    maxPropVol, ...
    sprintf('Whole-brain spatial agreement (%s)', cfg.compareNameA), ...
    fullfile(figDir, 'wholebrain_maxlabel_prop.png'), ...
    cfg.sliceDim, cfg.nSlices, cfg.sliceMode, [0 1], true, cfg.makeSvg);

% -------------------------------------------------------------------------
% ROI SUMMARY BAR PLOTS
% -------------------------------------------------------------------------
make_summary_barplot(summaryTable, 'max_prop', ...
    'Maximum agreement proportion by label', ...
    fullfile(figDir, 'summary_max_prop.png'), cfg.makeSvg);

make_summary_barplot(summaryTable, 'mean_prop_nonzero', ...
    'Mean nonzero agreement proportion by label', ...
    fullfile(figDir, 'summary_mean_prop_nonzero.png'), cfg.makeSvg);

make_summary_barplot(summaryTable, 'vol_ge_050', ...
    'Volume with agreement proportion \geq 0.50 by label', ...
    fullfile(figDir, 'summary_vol_ge_050.png'), cfg.makeSvg);

make_summary_barplot(summaryTable, 'vol_ge_075', ...
    'Volume with agreement proportion \geq 0.75 by label', ...
    fullfile(figDir, 'summary_vol_ge_075.png'), cfg.makeSvg);

% -------------------------------------------------------------------------
% LABEL-SPECIFIC MULTI-PANEL FIGURES
% -------------------------------------------------------------------------
labelFigDir = fullfile(figDir, 'label_panels');
mkdir_if_needed(labelFigDir);

for k = 1:height(summaryTable)
    segID = summaryTable.segid(k);
    labelName = summaryTable.label_name{k};

    propFile = fullfile(propDir, sprintf('label_%d_prop.nii', segID));
    countFile = fullfile(countDir, sprintf('label_%d_count.nii', segID));

    if ~exist(propFile,'file') || ~exist(countFile,'file')
        continue
    end

    [propVol, ~] = read_nifti(propFile);
    [countVol, ~] = read_nifti(countFile);

    thrVol50 = double(propVol >= 0.50);

    make_label_triptych_figure( ...
        countVol, propVol, thrVol50, segID, labelName, ...
        fullfile(labelFigDir, sprintf('label_%d_%s_panel.png', segID, safe_name(labelName))), ...
        cfg.sliceDim, cfg.nSlices, cfg.sliceMode, cfg.makeSvg);
end

% -------------------------------------------------------------------------
% OPTIONAL COMPARISON FIGURES (e.g. raw vs c1>=0.4)
% -------------------------------------------------------------------------
if isfield(cfg,'compareDir') && ~isempty(cfg.compareDir)

    compareCountDir = fullfile(cfg.compareDir, 'label_counts');
    comparePropDir  = fullfile(cfg.compareDir,  'label_props');
    compareAtlasDir = fullfile(cfg.compareDir,  'group_atlas');

    if exist(compareCountDir,'dir') && exist(comparePropDir,'dir') && exist(compareAtlasDir,'dir')

        compareFigDir = fullfile(figDir, 'comparisons');
        mkdir_if_needed(compareFigDir);

        % whole-brain comparison
        compareMaxPropFile = fullfile(compareAtlasDir, 'maxlabel_prop.nii');
        if exist(compareMaxPropFile, 'file')
            [maxPropVolB, ~] = read_nifti(compareMaxPropFile);
            make_two_volume_comparison_figure( ...
                maxPropVol, maxPropVolB, ...
                sprintf('Whole-brain agreement: %s vs %s', cfg.compareNameA, cfg.compareNameB), ...
                cfg.compareNameA, cfg.compareNameB, ...
                fullfile(compareFigDir, 'wholebrain_compare_maxlabel_prop.png'), ...
                cfg.sliceDim, cfg.nSlices, cfg.sliceMode, cfg.makeSvg);
        end

        % label summary comparison table
        compareSummary = build_summary_table_from_dir(compareCountDir, comparePropDir, labelIDs, cfg.labelNames);
        compareSummary = sort_summary_table(compareSummary, cfg.sortLabelsBy);

        mergedSummary = outerjoin( ...
            summaryTable, compareSummary, ...
            'Keys', {'segid','label_name'}, ...
            'MergeKeys', true, ...
            'Type', 'full', ...
            'LeftVariables', {'max_prop','mean_prop_nonzero','vol_ge_050','vol_ge_075'}, ...
            'RightVariables', {'max_prop','mean_prop_nonzero','vol_ge_050','vol_ge_075'}, ...
            'Suffixes', {['_', safe_name(cfg.compareNameA)], ['_', safe_name(cfg.compareNameB)]});

        writetable(mergedSummary, fullfile(compareFigDir, 'label_overlap_summary_comparison.csv'));

        % label-specific comparison figures
        labelCompDir = fullfile(compareFigDir, 'label_panels');
        mkdir_if_needed(labelCompDir);

        for k = 1:numel(labelIDs)
            segID = labelIDs(k);
            labelName = get_label_name(segID, cfg.labelNames);

            propA = fullfile(propDir, sprintf('label_%d_prop.nii', segID));
            propB = fullfile(comparePropDir, sprintf('label_%d_prop.nii', segID));

            if exist(propA,'file') && exist(propB,'file')
                [A, ~] = read_nifti(propA);
                [B, ~] = read_nifti(propB);

                make_two_volume_comparison_figure( ...
                    A, B, ...
                    sprintf('Label %d (%s): %s vs %s', segID, labelName, cfg.compareNameA, cfg.compareNameB), ...
                    cfg.compareNameA, cfg.compareNameB, ...
                    fullfile(labelCompDir, sprintf('label_%d_%s_compare.png', segID, safe_name(labelName))), ...
                    cfg.sliceDim, cfg.nSlices, cfg.sliceMode, cfg.makeSvg);
            end
        end
    else
        warning('compareDir present but expected subfolders were not found. Comparison figures skipped.');
    end
end

% -------------------------------------------------------------------------
% OUTPUT
% -------------------------------------------------------------------------
out = struct();
out.figDir = figDir;
out.summaryTable = summaryTable;

fprintf('\nQC figures written to:\n%s\n', figDir);

end

% =========================================================================
function T = build_summary_table_from_dir(countDir, propDir, labelIDs, labelNames)

rows = {};

for k = 1:numel(labelIDs)
    segID = labelIDs(k);

    propFile = fullfile(propDir, sprintf('label_%d_prop.nii', segID));
    countFile = fullfile(countDir, sprintf('label_%d_count.nii', segID));

    if ~exist(propFile,'file') || ~exist(countFile,'file')
        continue
    end

    [propVol, ~] = read_nifti(propFile);
    [countVol, ~] = read_nifti(countFile);

    nz = propVol(propVol > 0);

    if isempty(nz)
        maxProp = 0;
        meanPropNonzero = 0;
    else
        maxProp = max(nz);
        meanPropNonzero = mean(nz);
    end

    vol50 = nnz(propVol >= 0.50);
    vol75 = nnz(propVol >= 0.75);

    labelName = get_label_name(segID, labelNames);

    rows(end+1,:) = {segID, labelName, maxProp, meanPropNonzero, vol50, vol75}; %#ok<AGROW>
end

T = cell2table(rows, 'VariableNames', ...
    {'segid','label_name','max_prop','mean_prop_nonzero','vol_ge_050','vol_ge_075'});

end

% =========================================================================
function T = sort_summary_table(T, sortMode)

switch lower(sortMode)
    case 'max'
        [~,ord] = sort(T.max_prop, 'descend');
    case 'mean_nonzero'
        [~,ord] = sort(T.mean_prop_nonzero, 'descend');
    case 'vol50'
        [~,ord] = sort(T.vol_ge_050, 'descend');
    otherwise
        [~,ord] = sort(T.max_prop, 'descend');
end

T = T(ord,:);

end

% =========================================================================
function make_summary_barplot(T, valueVar, figTitle, outFile, makeSvg)

f = figure('Color','w','Position',[100 100 1400 600]);
bar(T.(valueVar));
set(gca, ...
    'XTick', 1:height(T), ...
    'XTickLabel', strcat(string(T.segid), ":", string(T.label_name)), ...
    'XTickLabelRotation', 90, ...
    'TickLabelInterpreter','none', ...
    'FontSize', 10);
ylabel(strrep(valueVar,'_','\_'));
title(figTitle, 'Interpreter','none');
grid on;
box off;

exportgraphics(f, outFile, 'Resolution', 300);
if makeSvg
    exportgraphics(f, replace(outFile,'.png','.svg'), 'ContentType','vector');
end
close(f);

end

% =========================================================================
function make_label_triptych_figure(countVol, propVol, thrVol, segID, labelName, outFile, sliceDim, nSlices, sliceMode, makeSvg)

idx = choose_slice_indices(propVol, sliceDim, nSlices, sliceMode);

f = figure('Color','w','Position',[100 100 1500 900]);

tl = tiledlayout(3, nSlices, 'TileSpacing','compact', 'Padding','compact');

for i = 1:numel(idx)
    nexttile;
    I = get_slice_2d(countVol, sliceDim, idx(i));
    imagesc(rot90(I));
    axis image off;
    title(sprintf('%d', idx(i)));
end

for i = 1:numel(idx)
    nexttile;
    I = get_slice_2d(propVol, sliceDim, idx(i));
    imagesc(rot90(I), [0 1]);
    axis image off;
end

for i = 1:numel(idx)
    nexttile;
    I = get_slice_2d(thrVol, sliceDim, idx(i));
    imagesc(rot90(I), [0 1]);
    axis image off;
end

colormap(f, parula);

sgtitle(sprintf('Label %d: %s | Top: count, Middle: proportion, Bottom: prop\\geq0.50', ...
    segID, labelName), ...
    'Interpreter','none', 'FontWeight','bold');

exportgraphics(f, outFile, 'Resolution', 300);
if makeSvg
    exportgraphics(f, replace(outFile,'.png','.svg'), 'ContentType','vector');
end
close(f);

end

% =========================================================================
function make_slice_montage_figure(vol, figTitle, outFile, sliceDim, nSlices, sliceMode, clim, addColorbar, makeSvg)

idx = choose_slice_indices(vol, sliceDim, nSlices, sliceMode);

f = figure('Color','w','Position',[100 100 1500 500]);
tl = tiledlayout(1, nSlices, 'TileSpacing','compact', 'Padding','compact');

for i = 1:numel(idx)
    nexttile;
    I = get_slice_2d(vol, sliceDim, idx(i));
    imagesc(rot90(I), clim);
    axis image off;
    title(sprintf('%d', idx(i)));
end

colormap(f, parula);

if addColorbar
    cb = colorbar;
    cb.Layout.Tile = 'east';
end

sgtitle(figTitle, 'Interpreter','none', 'FontWeight','bold');

exportgraphics(f, outFile, 'Resolution', 300);
if makeSvg
    exportgraphics(f, replace(outFile,'.png','.svg'), 'ContentType','vector');
end
close(f);

end

% =========================================================================
function make_two_volume_comparison_figure(volA, volB, figTitle, nameA, nameB, outFile, sliceDim, nSlices, sliceMode, makeSvg)

idx = choose_slice_indices(max(volA, volB), sliceDim, nSlices, sliceMode);

f = figure('Color','w','Position',[100 100 1500 900]);
tl = tiledlayout(3, nSlices, 'TileSpacing','compact', 'Padding','compact');

for i = 1:numel(idx)
    nexttile;
    I = get_slice_2d(volA, sliceDim, idx(i));
    imagesc(rot90(I), [0 1]);
    axis image off;
    title(sprintf('%s | %d', nameA, idx(i)), 'Interpreter','none');
end

for i = 1:numel(idx)
    nexttile;
    I = get_slice_2d(volB, sliceDim, idx(i));
    imagesc(rot90(I), [0 1]);
    axis image off;
    title(sprintf('%s | %d', nameB, idx(i)), 'Interpreter','none');
end

for i = 1:numel(idx)
    nexttile;
    I = get_slice_2d(volB - volA, sliceDim, idx(i));
    imagesc(rot90(I), [-0.5 0.5]);
    axis image off;
    title(sprintf('Diff | %d', idx(i)));
end

colormap(f, parula);
sgtitle(figTitle, 'Interpreter','none', 'FontWeight','bold');

exportgraphics(f, outFile, 'Resolution', 300);
if makeSvg
    exportgraphics(f, replace(outFile,'.png','.svg'), 'ContentType','vector');
end
close(f);

end

% =========================================================================
function idx = choose_slice_indices(vol, dim, nSlices, mode)

if nargin < 4 || isempty(mode)
    mode = 'nonzero';
end

switch dim
    case 1
        prof = squeeze(sum(sum(abs(vol) > 0, 2), 3));
    case 2
        prof = squeeze(sum(sum(abs(vol) > 0, 1), 3));
    case 3
        prof = squeeze(sum(sum(abs(vol) > 0, 1), 2));
    otherwise
        error('sliceDim must be 1,2,or 3');
end

prof = prof(:);

switch lower(mode)
    case 'nonzero'
        nz = find(prof > 0);
        if isempty(nz)
            idx = round(linspace(1, size(vol,dim), nSlices));
        else
            idx = round(linspace(min(nz), max(nz), nSlices));
        end
    otherwise
        idx = round(linspace(1, size(vol,dim), nSlices));
end

idx = unique(max(1, min(size(vol,dim), idx)));

% ensure exact count when possible
if numel(idx) < nSlices
    extra = round(linspace(min(idx), max(idx), nSlices));
    idx = unique(max(1, min(size(vol,dim), extra)));
end

if numel(idx) > nSlices
    idx = idx(round(linspace(1, numel(idx), nSlices)));
end

end

% =========================================================================
function I = get_slice_2d(vol, dim, idx)

switch dim
    case 1
        I = squeeze(vol(idx,:,:));
    case 2
        I = squeeze(vol(:,idx,:));
    case 3
        I = squeeze(vol(:,:,idx));
    otherwise
        error('Invalid dim');
end

end

% =========================================================================
function labelIDs = extract_label_ids_from_dir(fileStruct)

labelIDs = nan(numel(fileStruct),1);

for i = 1:numel(fileStruct)
    tok = regexp(fileStruct(i).name, '^label_(\d+)_count\.nii$', 'tokens', 'once');
    if ~isempty(tok)
        labelIDs(i) = str2double(tok{1});
    else
        tok = regexp(fileStruct(i).name, '^label_(\d+)_', 'tokens', 'once');
        if ~isempty(tok)
            labelIDs(i) = str2double(tok{1});
        end
    end
end

labelIDs = unique(labelIDs(isfinite(labelIDs)))';

end

% =========================================================================
function labelName = get_label_name(segID, labelNames)

if isempty(labelNames)
    labelName = sprintf('seg%d', segID);
    return;
end

if isa(labelNames, 'containers.Map')
    if isKey(labelNames, segID)
        labelName = labelNames(segID);
    else
        labelName = sprintf('seg%d', segID);
    end
    return;
end

if isstruct(labelNames)
    fn = sprintf('seg%d', segID);
    if isfield(labelNames, fn)
        labelName = labelNames.(fn);
    else
        labelName = sprintf('seg%d', segID);
    end
    return;
end

labelName = sprintf('seg%d', segID);

end

% =========================================================================
function s = safe_name(s)
s = regexprep(char(s), '[^\w]+', '_');
end

% =========================================================================
function mkdir_if_needed(p)
    mkdir(p);
end

% =========================================================================
function [V, hdr] = read_nifti(f)
hdr = spm_vol(f);
V = spm_read_vols(hdr);
end