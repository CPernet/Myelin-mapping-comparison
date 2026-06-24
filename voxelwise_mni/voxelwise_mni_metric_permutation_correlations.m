function out = voxelwise_mni_metric_permutation_correlations(cfg)
% VOXELWISE_MNI_METRIC_PERMUTATION_CORRELATIONS
%
% Permutation-based voxelwise correlation analysis for already-normalized
% subject maps.
%
% This script assumes that subject maps are already in the same spatial grid
% (e.g. normalized MNI maps from an earlier preprocessing step). It does NOT
% perform spatial normalization.
%
% Workflow:
%   1) computes the observed voxelwise correlation map (all voxels),
%   2) performs nPerm subject-label permutations,
%   3) stores the null max(|r|) distribution,
%   4) thresholds the observed map at the 95th percentile of the null max
%      distribution (two-sided max-stat),
%   5) saves permutation maps as 3D files.
%
% Input cfg options
% Required:
%   cfg.outDir             - output directory
%   cfg.normRootDir        - folder containing already-normalized maps per subject
%
% Optional patterns (defaults):
%   cfg.r1Pattern          (default '_R1_mni.nii')
%   cfg.ratioPattern       (default '_Ratio_mni.nii')
%   cfg.icvfPattern        (default '_ICVF_mni.nii')
%   cfg.odPattern          (default '_OD_mni.nii')
%   cfg.nPerm              (default 1000)
%   cfg.pairSpecs          (default 6 pairwise correlations)
%
% Output:
%   out.outDir
%   out.mapDir
%   out.nullDir
%   out.summaryDir
%   out.subjects
%   out.conditionSummaries
%
% Fixed behavior:
%   - Always computes correlations for all voxels.
%   - Always uses max(|r|) null-statistic (two-sided).
%   - Always saves permutation maps.
%   - Random seed always 1.
% Author: Kalle Falk, 2026

if nargin < 1
    cfg = struct();
end

if ~isfield(cfg, 'outDir'); error('Missing required cfg field: outDir'); end
if ~isfield(cfg, 'nPerm'); cfg.nPerm = 1000; end
if ~isfield(cfg, 'r1Pattern'); cfg.r1Pattern = '_R1_mni.nii'; end
if ~isfield(cfg, 'ratioPattern'); cfg.ratioPattern = '_Ratio_mni.nii'; end
if ~isfield(cfg, 'icvfPattern'); cfg.icvfPattern = '_ICVF_mni.nii'; end
if ~isfield(cfg, 'odPattern'); cfg.odPattern = '_OD_mni.nii'; end
if ~isfield(cfg, 'pairSpecs')
    cfg.pairSpecs = { ...
        'R1',    'Ratio', 'R1_vs_Ratio'; ...
        'R1',    'ICVF',  'R1_vs_ICVF'; ...
        'R1',    'OD',    'R1_vs_OD'; ...
        'Ratio', 'ICVF',  'Ratio_vs_ICVF'; ...
        'Ratio', 'OD',    'Ratio_vs_OD'; ...
        'ICVF',  'OD',    'ICVF_vs_OD'};
end
if ~isfield(cfg, 'normRootDir'); cfg.normRootDir = ''; end
if isempty(cfg.normRootDir)
    error('Provide cfg.normRootDir.');
end

    mkdir(cfg.outDir);

mapDir = fullfile(cfg.outDir, 'observed_maps');
nullDir = fullfile(cfg.outDir, 'null_maps');
summaryDir = fullfile(cfg.outDir, 'summaries');
for d = {mapDir, nullDir, summaryDir}
    mkdir(d{1});
end

rng(1, 'twister');

% ---------------------------------------------------------------------
% Load already-normalized maps
% ---------------------------------------------------------------------
[subjects, normInfo, refFile] = load_normalized_subject_maps(cfg);
nSub = numel(normInfo);
if nSub < 2
    error('Not enough subjects after loading normalized maps: %d', nSub);
end

fprintf('Loaded %d already-normalized subjects\n', nSub);
fprintf('Reference file: %s\n', refFile);

[refVol, refHdr] = read_nifti_with_spm(refFile);
refSize = size(refVol);
nVox = prod(refSize);

R1_stack    = nan(nSub, nVox, 'single');
Ratio_stack = nan(nSub, nVox, 'single');
ICVF_stack  = nan(nSub, nVox, 'single');
OD_stack    = nan(nSub, nVox, 'single');

for s = 1:nSub
    [r1Vol, ~]    = read_nifti_with_spm(normInfo(s).r1);
    [ratioVol, ~] = read_nifti_with_spm(normInfo(s).ratio);
    [icvfVol, ~]  = read_nifti_with_spm(normInfo(s).icvf);
    [odVol, ~]    = read_nifti_with_spm(normInfo(s).od);

    R1_stack(s,:)    = single(r1Vol(:)');
    Ratio_stack(s,:) = single(ratioVol(:)');
    ICVF_stack(s,:)  = single(icvfVol(:)');
    OD_stack(s,:)    = single(odVol(:)');
end

% Load and resample ICV brain mask from SPM12
icvMaskFile = fullfile(spm('Dir'), 'tpm', 'mask_ICV.nii');
icvMaskVol = resample_template_mask_to_ref(icvMaskFile, refHdr, refSize);
icvMaskVec = icvMaskVol(:)';
icvMaskStack = repmat(icvMaskVec, nSub, 1);

conditionSummaries = struct();

valid_stack = isfinite(R1_stack) & isfinite(Ratio_stack) & isfinite(ICVF_stack) & isfinite(OD_stack);
subjMask = valid_stack & icvMaskStack;

% ---------------------------------------------------------------------
% Main loop over metric pairs
% ---------------------------------------------------------------------
X_R1    = R1_stack;   X_R1(~subjMask)    = NaN;
X_Ratio = Ratio_stack; X_Ratio(~subjMask) = NaN;
X_ICVF  = ICVF_stack;  X_ICVF(~subjMask)  = NaN;
X_OD    = OD_stack;    X_OD(~subjMask)    = NaN;

pairVars = {X_R1, X_Ratio, X_ICVF, X_OD};
pairNames = {'R1', 'Ratio', 'ICVF', 'OD'};

for p = 1:size(cfg.pairSpecs, 1)
    aName = cfg.pairSpecs{p,1};
    bName = cfg.pairSpecs{p,2};
    pairName = cfg.pairSpecs{p,3};

    idxA = find(strcmp(pairNames, aName), 1);
    idxB = find(strcmp(pairNames, bName), 1);
    XA = pairVars{idxA};
    XB = pairVars{idxB};

    obsDir = fullfile(mapDir, pairName, 'observed');
    nulDir = fullfile(nullDir, pairName);
    thrDir = fullfile(mapDir, pairName, 'thresholded');
    for d = {obsDir, nulDir, thrDir}
        mkdir(d{1});
    end

    fprintf('Pair: %s\n', pairName);

    % Observed map
    [rObs, nObs] = pairwise_corr_columns_r(XA, XB);
    write_rho_nifti(refHdr, fullfile(obsDir, [pairName '_rho.nii']), reshape(rObs, refSize));

    obsStat = abs(rObs);
    obsNullStat = max(obsStat(isfinite(obsStat)));
    if isempty(obsNullStat) || ~isfinite(obsNullStat)
        obsNullStat = NaN;
    end

    % Permutations: shuffle rows of XB relative to XA (subject labels)
    nullMax = nan(cfg.nPerm, 1);
    perm4DStack = nan([refSize, cfg.nPerm], 'single');

    for b = 1:cfg.nPerm
        permIdx = randperm(nSub);
        XBperm = XB(permIdx, :);
        rPerm = pairwise_corr_columns_r(XA, XBperm);

        nullMax(b) = max(abs(rPerm(isfinite(rPerm))));
        perm4DStack(:,:,:,b) = reshape(single(rPerm), refSize);
    end

    % Write 4D permutation stack as single NIfTI file
    perm4DFile = fullfile(nulDir, [pairName '_permutations_4d.nii.gz']);
    write_4d_rho_nifti(refHdr, perm4DFile, perm4DStack);

    nullMax = nullMax(isfinite(nullMax));
    thr95 = prctile(nullMax, 95);


    summaryT = table(string(pairName), obsNullStat, thr95, numel(nullMax), cfg.nPerm, ...
        'VariableNames', {'pairName','observed_null_stat','null_stat_95th','n_finite_perms','n_perm_requested'});
    writetable(summaryT, fullfile(summaryDir, sprintf('%s_null_threshold_summary.csv', pairName)));

    nullTable = table((1:numel(nullMax))', nullMax, 'VariableNames', {'permIndex','null_max_r'});
    writetable(nullTable, fullfile(summaryDir, sprintf('%s_null_max_distribution.csv', pairName)));

    % Threshold observed map using the max-statistic threshold
    if isfinite(thr95)
        rThr = rObs;
        rThr(abs(rThr) < thr95) = NaN;
        write_rho_nifti(refHdr, fullfile(thrDir, sprintf('%s_rho_thr95.nii', pairName)), reshape(rThr, refSize));
    end

    pairSummary = struct();
    pairSummary.observed = summaryT;
    pairSummary.nullMax = nullMax;
    pairSummary.obsR = rObs;
    pairSummary.obsN = nObs;
    pairSummary.threshold95 = thr95;
    conditionSummaries.(pairName) = pairSummary; %#ok<AGROW>
end

out = struct();
out.outDir = cfg.outDir;
out.mapDir = mapDir;
out.nullDir = nullDir;
out.summaryDir = summaryDir;
out.subjects = subjects;
out.conditionSummaries = conditionSummaries;

fprintf('\nDone.\nObserved maps: %s\nNull outputs: %s\n', mapDir, nullDir);
end

% =====================================================================
% Helpers
% =====================================================================
function [subjects, normInfo, refFile] = load_normalized_subject_maps(cfg)

subjects = {};
normInfo = struct('subject', {}, 'r1', {}, 'ratio', {}, 'icvf', {}, 'od', {});

if isempty(cfg.normRootDir)
    error('cfg.normRootDir is empty.');
end
if ~exist(cfg.normRootDir, 'dir')
    error('normRootDir not found: %s', cfg.normRootDir);
end

subjectDirs = dir(fullfile(cfg.normRootDir, 'sub-*'));
if isempty(subjectDirs)
    error('No subject folders found under normRootDir: %s', cfg.normRootDir);
end

for s = 1:numel(subjectDirs)
    subjectID = subjectDirs(s).name;
    subjDir = fullfile(subjectDirs(s).folder, subjectDirs(s).name);

    r1File    = find_subject_file(subjDir, subjectID, cfg.r1Pattern);
    ratioFile = find_subject_file(subjDir, subjectID, cfg.ratioPattern);
    icvfFile  = find_subject_file(subjDir, subjectID, cfg.icvfPattern);
    odFile    = find_subject_file(subjDir, subjectID, cfg.odPattern);

    if isempty(r1File) || isempty(ratioFile) || isempty(icvfFile) || isempty(odFile)
        warning('Skipping %s because one or more normalized files were not found.', subjectID);
        continue
    end

    normInfo(end+1).subject = subjectID; %#ok<AGROW>
    normInfo(end).r1 = r1File;
    normInfo(end).ratio = ratioFile;
    normInfo(end).icvf = icvfFile;
    normInfo(end).od = odFile;
    subjects{end+1,1} = subjectID; %#ok<AGROW>
end

if isempty(normInfo)
    error('No subjects could be loaded from %s', cfg.normRootDir);
end
refFile = normInfo(1).r1;
end

function [rVec, nVec] = pairwise_corr_columns_r(X, Y)
% Column-wise Pearson correlation across subjects.

valid = isfinite(X) & isfinite(Y);
nVec = sum(valid, 1);

X(~valid) = 0;
Y(~valid) = 0;

meanX = sum(X,1) ./ max(nVec, 1);
meanY = sum(Y,1) ./ max(nVec, 1);

Xc = X - meanX;
Yc = Y - meanY;

Xc(~valid) = 0;
Yc(~valid) = 0;

ssX = sum(Xc.^2, 1);
ssY = sum(Yc.^2, 1);
spXY = sum(Xc .* Yc, 1);

rVec = spXY ./ sqrt(ssX .* ssY);

bad = (ssX == 0) | (ssY == 0) | ~isfinite(rVec);
rVec(bad) = NaN;
end

function write_rho_nifti(refHdr, outFile, volData)
hdr = refHdr;
hdr.fname = outFile;
hdr.dt = [spm_type('float32') 0];
spm_write_vol(hdr, single(volData));
end

function write_4d_rho_nifti(refHdr, outFile, vol4DData)
% Write 4D NIfTI file with gzip compression by writing each volume
% and using SPM's file merge capability
% vol4DData should be (x, y, z, nVol)
nVols = size(vol4DData, 4);

% Create temporary directory for individual volume files
tmpDir = fullfile(tempname, 'perm_tmp');
mkdir(tmpDir);
c = onCleanup(@() cleanup_temp_dir(tmpDir)); %#ok<NASGU>

% Write each volume to separate temp file
tempFiles = {};
for i = 1:nVols
    tmpFile = fullfile(tmpDir, sprintf('vol_%04d.nii', i));
    hdr = refHdr;
    hdr.fname = tmpFile;
    hdr.dt = [spm_type('float32') 0];
    spm_write_vol(hdr, single(vol4DData(:,:,:,i)));
    tempFiles{i,1} = tmpFile;
end

% Merge into 4D using SPM
outFileTmp = strrep(outFile, '.gz', '');
spm_file_merge(char(tempFiles), outFileTmp, 0);

% Gzip the merged file using system command instead of MATLAB gzip()
if endsWith(outFile, '.gz')
    % Pause briefly to ensure file handles are released
    pause(0.5);
    
    % Verify file exists before gzipping
    if exist(outFileTmp, 'file')
        try
            % Use system gzip command (more reliable than MATLAB gzip function)
            cmd = sprintf('gzip -f "%s"', outFileTmp);
            [status, result] = system(cmd);
            if status ~= 0
                warning('gzip command failed: %s', result);
            end
        catch ME
            warning('Failed to gzip %s: %s', outFileTmp, ME.message);
        end
    else
        error('Merged NIfTI file not found: %s', outFileTmp);
    end
end
end

function [V, hdr] = read_nifti_with_spm(filename)
if endsWith(filename, '.gz')
    tmpDir = tempname;
    mkdir(tmpDir);
    tmp = gunzip(filename, tmpDir);
    filename = tmp{1};
    c = onCleanup(@() cleanup_temp_dir(tmpDir)); %#ok<NASGU>
end
hdr = spm_vol(filename);
V = spm_read_vols(hdr);
end

function cleanup_temp_dir(tmpDir)
if exist(tmpDir, 'dir')
    rmdir(tmpDir, 's');
end
end

function maskVol = resample_template_mask_to_ref(maskFile, refHdr, refSize)
% Resample template mask to the exact grid of refHdr/refSize
maskHdr = spm_vol(maskFile);

[x, y, z] = ndgrid(1:refSize(1), 1:refSize(2), 1:refSize(3));
XYZref = [x(:)'; y(:)'; z(:)'; ones(1, numel(x))];

% Convert reference voxel coordinates -> source mask voxel coordinates
XYZsrc = inv(maskHdr.mat) * refHdr.mat * XYZref;

vals = spm_sample_vol(maskHdr, XYZsrc(1,:), XYZsrc(2,:), XYZsrc(3,:), 0);

maskVol = reshape(vals > 0.5, refSize);
end

function filePath = find_subject_file(rootDir, subjectID, pattern)
filePath = '';
if iscell(pattern)
    patterns = pattern;
elseif isstring(pattern)
    patterns = cellstr(pattern(:));
else
    patterns = {pattern};
end
for p = 1:numel(patterns)
    thisPattern = patterns{p};
    if isempty(thisPattern)
        continue
    end
    cand = dir(fullfile(rootDir, subjectID, '**', ['*' thisPattern]));
    if ~isempty(cand)
        filePath = fullfile(cand(1).folder, cand(1).name);
        return
    end
    cand = dir(fullfile(rootDir, '**', ['*' thisPattern]));
    for i = 1:numel(cand)
        fullPath = fullfile(cand(i).folder, cand(i).name);
        if contains(fullPath, subjectID)
            filePath = fullPath;
            return
        end
    end
end
end
