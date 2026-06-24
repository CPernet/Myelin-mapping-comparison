function out = voxelwise_mni_metric_correlations(cfg)
% VOXELWISE_MNI_METRIC_CORRELATIONS
%
% Normalize subject maps to MNI using SPM deformation fields, then compute
% voxelwise across-subject correlations between:
%   1) R1 vs Ratio
%   2) R1 vs ICVF
%   3) Ratio vs ICVF
%
% under two c1-based conditions:
%   a) c1 > 0
%   b) c1 >= cfg.c1Threshold
%
% Required cfg fields:
%   cfg.defRootDir
%   cfg.defPattern
%   cfg.c1RootDir
%   cfg.c1Pattern
%   cfg.r1RootDir
%   cfg.r1Pattern
%   cfg.ratioRootDir
%   cfg.ratioPattern
%   cfg.icvfRootDir
%   cfg.icvfPattern
%   cfg.outDir
%
% Optional:
%   cfg.c1Threshold   - default 0.4
%   cfg.voxelSize     - default [1 1 1]
%   cfg.bb            - default SPM MNI bounding box
%   cfg.interp        - default 4
%   cfg.minSubjects   - default 10
%
% Output:
%   out.normDir
%   out.mapDir
%   out.subjects

if ~isfield(cfg, 'c1Threshold'); cfg.c1Threshold = 0.4; end
if ~isfield(cfg, 'voxelSize');   cfg.voxelSize   = [1 1 1]; end
if ~isfield(cfg, 'bb');          cfg.bb          = [-78 -112 -70; 78 76 85]; end
if ~isfield(cfg, 'interp');      cfg.interp      = 4; end
if ~isfield(cfg, 'minSubjects'); cfg.minSubjects = 10; end
if ~isfield(cfg, 'doNormalize'); cfg.doNormalize = true; end
if ~isfield(cfg, 'normInfoFile'); cfg.normInfoFile = fullfile(cfg.outDir, 'normInfo.mat'); end
if ~isfield(cfg, 'brainMaskThreshold'); cfg.brainMaskThreshold = 0.1; end
if ~isfield(cfg, 'useICVMaskForNomask'); cfg.useICVMaskForNomask = true; end
if ~isfield(cfg, 'icvMaskFile')
    cfg.icvMaskFile = fullfile(spm('Dir'), 'tpm', 'mask_ICV.nii');
end
if ~isfield(cfg, 'saveNMaps');      cfg.saveNMaps = true; end
if ~isfield(cfg, 'saveNomaskNMap'); cfg.saveNomaskNMap = false; end

requiredFields = { ...
    'defRootDir','defPattern', ...
    'c1RootDir','c1Pattern', ...
    'r1RootDir','r1Pattern', ...
    'ratioRootDir','ratioPattern', ...
    'icvfRootDir','icvfPattern', ...
    'odRootDir','odPattern', ...
    'outDir'};

for i = 1:numel(requiredFields)
    if ~isfield(cfg, requiredFields{i})
        error('Missing cfg field: %s', requiredFields{i});
    end
end

    mkdir(cfg.outDir);

normDir = fullfile(cfg.outDir, 'normalized_mni');
mapDir  = fullfile(cfg.outDir, 'correlation_maps');

mkdir(normDir);
mkdir(mapDir);

% ---------------------------------------------------------------------
% Either normalize now, or load previous normalization info
% ---------------------------------------------------------------------
if cfg.doNormalize

    % -----------------------------------------------------------------
    % Find subjects from deformation fields
    % -----------------------------------------------------------------
    defFiles = dir(fullfile(cfg.defRootDir, '**', ['*' cfg.defPattern]));
    if isempty(defFiles)
        error('No deformation fields found.');
    end

    subjects = {};
    normInfo = struct('subject', {}, 'wr1', {}, 'wratio', {}, 'wicvf', {}, 'wod', {}, 'wc1', {});
    fprintf('Found %d deformation fields\n', numel(defFiles));

    % -----------------------------------------------------------------
    % Normalize each subject to MNI
    % -----------------------------------------------------------------
    for s = 1:numel(defFiles)

        defFile = fullfile(defFiles(s).folder, defFiles(s).name);
        subjectID = extract_subject_id(defFile);

        if isempty(subjectID)
            warning('Could not determine subject ID from %s. Skipping.', defFile);
            continue
        end

        fprintf('\nNormalizing subject %d/%d: %s\n', s, numel(defFiles), subjectID);

        c1File    = find_subject_file(cfg.c1RootDir,    subjectID, cfg.c1Pattern);
        r1File    = find_subject_file(cfg.r1RootDir,    subjectID, cfg.r1Pattern);
        ratioFile = find_subject_file(cfg.ratioRootDir, subjectID, cfg.ratioPattern);
        icvfFile  = find_subject_file(cfg.icvfRootDir,  subjectID, cfg.icvfPattern);
        odFile = find_subject_file(cfg.odRootDir, subjectID, cfg.odPattern);

        if isempty(c1File) || isempty(r1File) || isempty(ratioFile) || isempty(icvfFile) || isempty(odFile)
            warning('Missing one or more input maps for %s. Skipping.', subjectID);
            continue
        end

        subjNormDir = fullfile(normDir, subjectID);
        mkdir(subjNormDir);

        try
            [DfieldPath, cleanupDef] = prepare_nifti_for_spm(defFile);
            [r1Path,     cleanupR1]  = prepare_nifti_for_spm(r1File);
            [ratioPath,  cleanupRat] = prepare_nifti_for_spm(ratioFile);
            [icvfPath,   cleanupICV] = prepare_nifti_for_spm(icvfFile);
            [c1Path,     cleanupC1]  = prepare_nifti_for_spm(c1File);
            [odPath,     cleanupOD]  = prepare_nifti_for_spm(odFile);

            matlabbatch = [];
            matlabbatch{1}.spm.spatial.normalise.write.subj.def = {DfieldPath};
            matlabbatch{1}.spm.spatial.normalise.write.subj.resample = { ...
                r1Path
                ratioPath
                icvfPath
                odPath
                c1Path
                };
            matlabbatch{1}.spm.spatial.normalise.write.woptions.bb = cfg.bb;
            matlabbatch{1}.spm.spatial.normalise.write.woptions.vox = cfg.voxelSize;
            matlabbatch{1}.spm.spatial.normalise.write.woptions.interp = cfg.interp;
            matlabbatch{1}.spm.spatial.normalise.write.woptions.prefix = 'w';

            spm_jobman('run', matlabbatch);
    
            wr1_tmp    = fullfile(fileparts(r1Path),    ['w' get_file_name_noext(r1Path)    '.nii']);
            wratio_tmp = fullfile(fileparts(ratioPath), ['w' get_file_name_noext(ratioPath) '.nii']);
            wicvf_tmp  = fullfile(fileparts(icvfPath),  ['w' get_file_name_noext(icvfPath)  '.nii']);
            wod_tmp = fullfile(fileparts(odPath), ['w' get_file_name_noext(odPath) '.nii']);
            wc1_tmp    = fullfile(fileparts(c1Path),    ['w' get_file_name_noext(c1Path)    '.nii']);
        
            if ~(exist(wr1_tmp,'file') && exist(wratio_tmp,'file') && exist(wicvf_tmp,'file') && ...
                    exist(wod_tmp,'file') && exist(wc1_tmp,'file'))                
                warning('Normalized outputs missing for %s. Skipping.', subjectID);
                clear cleanupDef cleanupC1 cleanupR1 cleanupRat cleanupICV cleanupOD
                continue
            end

            wr1    = fullfile(subjNormDir, [subjectID '_R1_mni.nii']);
            wratio = fullfile(subjNormDir, [subjectID '_Ratio_mni.nii']);
            wicvf  = fullfile(subjNormDir, [subjectID '_ICVF_mni.nii']);
            wod = fullfile(subjNormDir, [subjectID '_OD_mni.nii']);
            wc1    = fullfile(subjNormDir, [subjectID '_c1_mni.nii']);

            movefile(wr1_tmp,    wr1,    'f');
            movefile(wratio_tmp, wratio, 'f');
            movefile(wicvf_tmp,  wicvf,  'f');
            movefile(wod_tmp, wod, 'f');
            movefile(wc1_tmp,    wc1,    'f');

            subjects{end+1,1} = subjectID; %#ok<AGROW>
            normInfo(end+1).subject = subjectID; %#ok<AGROW>
            normInfo(end).wr1 = wr1;
            normInfo(end).wratio = wratio;
            normInfo(end).wicvf = wicvf;
            normInfo(end).wod = wod;
            normInfo(end).wc1 = wc1;

            clear cleanupDef cleanupC1 cleanupR1 cleanupRat cleanupICV cleanupOD

        catch ME
            warning('Normalization failed for %s: %s', subjectID, ME.message);
            continue
        end
    end

    if isempty(normInfo)
        error('No subjects normalized successfully.');
    end

    save(cfg.normInfoFile, 'normInfo', 'subjects');
    fprintf('\nSaved normalization info to:\n%s\n', cfg.normInfoFile);

else
    % -----------------------------------------------------------------
    % Load previous normalization info
    % -----------------------------------------------------------------
    if ~exist(cfg.normInfoFile, 'file')
        error('cfg.doNormalize is false, but normInfo file was not found:\n%s', cfg.normInfoFile);
    end

    S = load(cfg.normInfoFile, 'normInfo', 'subjects');

    if ~isfield(S, 'normInfo')
        error('normInfo file does not contain variable ''normInfo''.');
    end

    normInfo = S.normInfo;

    if isfield(S, 'subjects')
        subjects = S.subjects;
    else
        subjects = {normInfo.subject}';
    end

    fprintf('\nLoaded existing normalization info from:\n%s\n', cfg.normInfoFile);

    % optional safety check
    for k = 1:numel(normInfo)
        if ~exist(normInfo(k).wr1, 'file') || ~exist(normInfo(k).wratio, 'file') || ...
           ~exist(normInfo(k).wicvf, 'file') || ~exist(normInfo(k).wc1, 'file')
            error('Normalized file missing for subject %s. Check normInfo or rerun normalization.', normInfo(k).subject);
        end
    end
end

% ---------------------------------------------------------------------
% Load normalized data into stacks
% ---------------------------------------------------------------------
fprintf('\nLoading normalized data stacks...\n');

[refVol, refHdr] = read_nifti_with_spm(normInfo(1).wr1);
refSize = size(refVol);

nSub = numel(normInfo);
nVox = prod(refSize);

R1_stack    = nan(nSub, nVox);
Ratio_stack = nan(nSub, nVox);
ICVF_stack  = nan(nSub, nVox);
OD_stack = nan(nSub, nVox);
c1_stack    = nan(nSub, nVox);

if cfg.useICVMaskForNomask
    icvMaskVol = resample_template_mask_to_ref(cfg.icvMaskFile, refHdr, refSize);
    icvMaskVec = icvMaskVol(:)';
    icvMaskStack = repmat(icvMaskVec, nSub, 1);
    write_nifti_like(refHdr, fullfile(mapDir, 'ICV_mask_resampled_to_ref.nii'), double(icvMaskVol), 'uint8');
else
    icvMaskStack = true(nSub, nVox);
end



for s = 1:nSub
    [r1Vol, ~]    = read_nifti_with_spm(normInfo(s).wr1);
    [ratioVol, ~] = read_nifti_with_spm(normInfo(s).wratio);
    [icvfVol, ~]  = read_nifti_with_spm(normInfo(s).wicvf);
    [odVol, ~]    = read_nifti_with_spm(normInfo(s).wod);
    [c1Vol, ~]    = read_nifti_with_spm(normInfo(s).wc1);

    if ~isequal(size(r1Vol), refSize, size(ratioVol), size(icvfVol), size(odVol), size(c1Vol))
    error('Normalized image size mismatch for subject %s', normInfo(s).subject);
    end

    R1_stack(s,:)    = r1Vol(:)';
    Ratio_stack(s,:) = ratioVol(:)';
    ICVF_stack(s,:)  = icvfVol(:)';
    OD_stack(s,:) = odVol(:)';
    c1_stack(s,:)    = c1Vol(:)';
end

% ---------------------------------------------------------------------

valid_stack = isfinite(R1_stack) & isfinite(Ratio_stack) & isfinite(ICVF_stack) & isfinite(OD_stack);

condNames = {'nomask', 'c1gt0', 'c1geThresh'};
condMasks = {
    valid_stack & icvMaskStack, ...
    valid_stack & icvMaskStack & (c1_stack > 0), ...
    valid_stack & icvMaskStack & (c1_stack >= cfg.c1Threshold)
    };

for c = 1:numel(condNames)

    condName = condNames{c};
    subjMask = condMasks{c};

    fprintf('\nComputing voxelwise correlations for condition: %s\n', condName);

    X_R1    = R1_stack;
    X_Ratio = Ratio_stack;
    X_ICVF  = ICVF_stack;
    X_OD    = OD_stack;

    X_R1(~subjMask)    = NaN;
    X_Ratio(~subjMask) = NaN;
    X_ICVF(~subjMask)  = NaN;
    X_OD(~subjMask)    = NaN;

    % -------------------------------------------------------------
    % One N map per condition
    % Since subjMask is already common across metrics, this is enough
    % -------------------------------------------------------------
    nMapCond = reshape(sum(subjMask, 1), refSize);

    if cfg.saveNMaps
        if ~(strcmp(condName, 'nomask') && ~cfg.saveNomaskNMap)
            write_nifti_like(refHdr, ...
                fullfile(mapDir, [condName '_N.nii']), ...
                nMapCond, 'int16');
        end
    end

    % -------------------------------------------------------------
    % Correlation pairs
    % -------------------------------------------------------------
    pairSpecs = { ...
        X_R1,    X_Ratio, 'R1_vs_Ratio'; ...
        X_R1,    X_ICVF,  'R1_vs_ICVF'; ...
        X_R1,    X_OD,    'R1_vs_OD'; ...
        X_Ratio, X_ICVF,  'Ratio_vs_ICVF'; ...
        X_Ratio, X_OD,    'Ratio_vs_OD'; ...
        X_ICVF,  X_OD,    'ICVF_vs_OD'};

    for p = 1:size(pairSpecs,1)
        XA = pairSpecs{p,1};
        XB = pairSpecs{p,2};
        pairName = pairSpecs{p,3};

        [rMap, pMap] = pairwise_corr_columns_noN(XA, XB, cfg.minSubjects);
        write_corr_outputs_noN(rMap, pMap, refHdr, refSize, mapDir, ...
            sprintf('%s_%s', pairName, condName));
    end
end
% ---------------------------------------------------------------------
% Output
% ---------------------------------------------------------------------
out = struct();
out.normDir = normDir;
out.mapDir = mapDir;
out.subjects = subjects;

fprintf('\nDone.\nNormalized maps: %s\nCorrelation maps: %s\n', normDir, mapDir);
end

function [rVec, pVec] = pairwise_corr_columns_noN(X, Y, minSubjects)
% Column-wise correlation across subjects
% Returns r and p only

valid = isfinite(X) & isfinite(Y);
nVec = sum(valid, 1);

X(~valid) = 0;
Y(~valid) = 0;

meanX = sum(X,1) ./ nVec;
meanY = sum(Y,1) ./ nVec;

meanX(nVec == 0) = NaN;
meanY(nVec == 0) = NaN;

Xc = X - meanX;
Yc = Y - meanY;

Xc(~valid) = 0;
Yc(~valid) = 0;

ssX = sum(Xc.^2, 1);
ssY = sum(Yc.^2, 1);
spXY = sum(Xc .* Yc, 1);

rVec = spXY ./ sqrt(ssX .* ssY);

bad = (nVec < minSubjects) | (ssX == 0) | (ssY == 0);
rVec(bad) = NaN;

tVec = rVec .* sqrt((nVec - 2) ./ max(1 - rVec.^2, eps));
pVec = 2 * tcdf(-abs(tVec), nVec - 2);
pVec(bad) = NaN;
end

%% =======================================================================
function write_corr_outputs(rVec, pVec, nVec, refHdr, refSize, outDir, prefix, minSubjects)

rVol = reshape(rVec, refSize);
pVol = reshape(pVec, refSize);
nVol = reshape(nVec, refSize);

rVol(nVol < minSubjects) = NaN;
pVol(nVol < minSubjects) = NaN;

write_nifti_like(refHdr, fullfile(outDir, [prefix '_rho.nii']), rVol, 'float32');
write_nifti_like(refHdr, fullfile(outDir, [prefix '_p.nii']),   pVol, 'float32');
write_nifti_like(refHdr, fullfile(outDir, [prefix '_N.nii']),   nVol, 'int16');
end

function write_corr_outputs_noN(rVec, pVec, refHdr, refSize, outDir, prefix)

rVol = reshape(rVec, refSize);
pVol = reshape(pVec, refSize);

write_nifti_like(refHdr, fullfile(outDir, [prefix '_rho.nii']), rVol, 'float32');
write_nifti_like(refHdr, fullfile(outDir, [prefix '_p.nii']),   pVol, 'float32');
end

%% =======================================================================
function write_nifti_like(refHdr, outFile, volData, dtypeName)

hdr = refHdr;
hdr.fname = outFile;
hdr.dt = [spm_type(dtypeName) 0];
spm_write_vol(hdr, volData);
end

%% =======================================================================
function [spmPath, cleanupObj] = prepare_nifti_for_spm(inputPath)

cleanupObj = [];
spmPath = inputPath;

if endsWith(inputPath, '.nii.gz')
    tmpDir = tempname;
    mkdir(tmpDir);
    tmpFiles = gunzip(inputPath, tmpDir);
    spmPath = tmpFiles{1};
    cleanupObj = onCleanup(@() cleanup_temp_dir(tmpDir));
end
end

%% =======================================================================
function cleanup_temp_dir(tmpDir)
if exist(tmpDir, 'dir')
    rmdir(tmpDir, 's');
end
end

%% =======================================================================
function [V, hdr] = read_nifti_with_spm(filename)

hdr = spm_vol(filename);
V   = spm_read_vols(hdr);
end

%% =======================================================================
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

%% =======================================================================
function subjectID = extract_subject_id(filePath)

subjectID = '';
parts = strsplit(filePath, filesep);

for i = 1:numel(parts)
    if startsWith(parts{i}, 'sub-')
        subjectID = parts{i};
        return
    end
end
end

%% =======================================================================
function name = get_file_name_noext(filePath)
[~, name, ext] = fileparts(filePath);
if strcmp(ext, '.gz')
    [~, name] = fileparts(name);
end
end

function brainMaskVol = make_spm_brain_mask(refHdr, refSize, thresh)
% Make an MNI brain mask from SPM TPM: GM + WM + CSF > thresh

    tpmFile = fullfile(spm('Dir'), 'tpm', 'TPM.nii');
    if ~exist(tpmFile, 'file')
        error('Could not find SPM TPM file: %s', tpmFile);
    end

    gmHdr  = spm_vol([tpmFile ',1']);
    wmHdr  = spm_vol([tpmFile ',2']);
    csfHdr = spm_vol([tpmFile ',3']);

    [x,y,z] = ndgrid(1:refSize(1), 1:refSize(2), 1:refSize(3));
    XYZ = [x(:)'; y(:)'; z(:)'; ones(1,numel(x))];
    M = refHdr.mat;
    XYZmm = M * XYZ;

    gm  = spm_sample_vol(gmHdr,  XYZmm(1,:), XYZmm(2,:), XYZmm(3,:), 1);
    wm  = spm_sample_vol(wmHdr,  XYZmm(1,:), XYZmm(2,:), XYZmm(3,:), 1);
    csf = spm_sample_vol(csfHdr, XYZmm(1,:), XYZmm(2,:), XYZmm(3,:), 1);

    brainProb = gm + wm + csf;
    brainMaskVol = reshape(brainProb > thresh, refSize);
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