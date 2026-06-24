function out = build_group_aparc_aseg_overlap_standardspace_spm(cfg)

% -------------------------------------------------------------------------
% GROUP APARC+ASEG OVERLAP IN STANDARD SPACE (SPM NORMALIZE)
%
% Features:
%   - Uses SPM normalization (same as voxelwise pipeline)
%   - Handles .nii.gz automatically (temp unzip + cleanup)
%   - Optional c1 masking in subject space (c1 >= threshold)
%   - Produces:
%       • per-label count maps
%       • per-label proportion maps
%       • max-label atlas + agreement maps
% -------------------------------------------------------------------------

% ========================= DEFAULTS ======================================
if ~isfield(cfg,'voxelSize'); cfg.voxelSize = [1 1 1]; end
if ~isfield(cfg,'bb'); cfg.bb = [-78 -112 -70; 78 76 85]; end
if ~isfield(cfg,'doNormalize'); cfg.doNormalize = true; end
if ~isfield(cfg,'normInfoFile'); cfg.normInfoFile = fullfile(cfg.outDir,'label_normInfo.mat'); end

if ~isfield(cfg,'applyC1Mask'); cfg.applyC1Mask = false; end
if ~isfield(cfg,'c1Threshold'); cfg.c1Threshold = 0.4; end

required = {'defRootDir','defPattern','labelRootDir','labelPattern','outDir'};
for i=1:numel(required)
    if ~isfield(cfg,required{i})
        error('Missing cfg field: %s', required{i});
    end
end

if cfg.applyC1Mask
    assert(isfield(cfg,'c1RootDir') && isfield(cfg,'c1Pattern'), ...
        'c1RootDir + c1Pattern required when applyC1Mask=true');
end

% ========================= DIRS ==========================================
mkdir_if_needed(cfg.outDir);

normDir  = fullfile(cfg.outDir,'normalized_labels');
countDir = fullfile(cfg.outDir,'label_counts');
propDir  = fullfile(cfg.outDir,'label_props');
atlasDir = fullfile(cfg.outDir,'group_atlas');

mkdir_if_needed(normDir);
mkdir_if_needed(countDir);
mkdir_if_needed(propDir);
mkdir_if_needed(atlasDir);

spm('Defaults','fMRI');
spm_jobman('initcfg');

% ========================= NORMALIZATION =================================
if cfg.doNormalize

    defFiles = dir(fullfile(cfg.defRootDir,'**',['*' cfg.defPattern]));
    if isempty(defFiles)
        error('No deformation fields found');
    end

    normInfo = struct('subject',{},'wlabel',{});
    subjects = {};

    for s=1:numel(defFiles)

        defFile = fullfile(defFiles(s).folder, defFiles(s).name);
        subjectID = extract_subject_id(defFile);
        if isempty(subjectID); continue; end

        fprintf('\n--- %s ---\n', subjectID);

        labelFile = find_subject_file(cfg.labelRootDir, subjectID, cfg.labelPattern);
        if isempty(labelFile)
            warning('Missing label'); continue
        end

        % ================= unzip (TEMP) =================
        [defPath, cleanDef] = unzip_if_needed(defFile);
        [labPath, cleanLab] = unzip_if_needed(labelFile);

        % ================= OPTIONAL C1 MASK =================
        if cfg.applyC1Mask

            c1File = find_subject_file(cfg.c1RootDir, subjectID, cfg.c1Pattern);
            if isempty(c1File)
                warning('Missing c1'); continue
            end

            [c1Path, cleanC1] = unzip_if_needed(c1File);

            [labVol, labHdr] = read_nifti(labPath);
            [c1Vol, ~] = read_nifti(c1Path);

            if ~isequal(size(labVol), size(c1Vol))
                error('Label/c1 mismatch');
            end

            labVol(c1Vol < cfg.c1Threshold) = 0;

            tmpMasked = fullfile(tempdir, [subjectID '_masked.nii']);
            write_nifti(labHdr, tmpMasked, labVol, 'int16');

            labPathUse = tmpMasked;

            cleanMasked = onCleanup(@() safe_delete(tmpMasked));

        else
            labPathUse = labPath;
        end

        % ================= NORMALIZE =================
        try
            matlabbatch = [];
            matlabbatch{1}.spm.spatial.normalise.write.subj.def = {defPath};
            matlabbatch{1}.spm.spatial.normalise.write.subj.resample = {labPathUse};
            matlabbatch{1}.spm.spatial.normalise.write.woptions.bb = cfg.bb;
            matlabbatch{1}.spm.spatial.normalise.write.woptions.vox = cfg.voxelSize;
            matlabbatch{1}.spm.spatial.normalise.write.woptions.interp = 0;
            matlabbatch{1}.spm.spatial.normalise.write.woptions.prefix = 'w';

            spm_jobman('run', matlabbatch);

            wtmp = fullfile(fileparts(labPathUse), ['w' get_name(labPathUse) '.nii']);

            if ~exist(wtmp,'file')
                warning('Normalization failed'); continue
            end

            subjDir = fullfile(normDir, subjectID);
            mkdir_if_needed(subjDir);

            wlabel = fullfile(subjDir, [subjectID '_label_mni.nii']);
            movefile(wtmp, wlabel,'f');

            subjects{end+1,1} = subjectID;
            normInfo(end+1).subject = subjectID;
            normInfo(end).wlabel = wlabel;

        catch ME
            warning(ME.identifier, 'FAILED: %s', ME.message);
        end

        % ================= CLEANUP =================
        clear cleanDef cleanLab
        if cfg.applyC1Mask; clear cleanC1 cleanMasked; end

    end

    save(cfg.normInfoFile,'normInfo','subjects');

else
    S = load(cfg.normInfoFile);
    normInfo = S.normInfo;
    subjects = S.subjects;
end

if isempty(normInfo)
    error('No subjects processed');
end

% ========================= LOAD ==========================================
fprintf('\nLoading normalized data...\n');

[refVol, refHdr] = read_nifti(normInfo(1).wlabel);
refSize = size(refVol);

nSub = numel(normInfo);
stack = nan(nSub, prod(refSize));

for s=1:nSub
    [v,~] = read_nifti(normInfo(s).wlabel);
    stack(s,:) = round(v(:)');
end

% ========================= LABEL SET =====================================
segIDs = unique(stack(:));
segIDs = segIDs(segIDs > 0);

fprintf('Labels: %d\n', numel(segIDs));

% ========================= ACCUMULATION ==================================
nVox = prod(refSize);
nLab = numel(segIDs);

counts = zeros(nVox,nLab,'single');

for k=1:nLab
    counts(:,k) = sum(stack == segIDs(k),1)';
end

props = counts / nSub;

% ========================= SAVE ==========================================
for k=1:nLab

    write_nifti(refHdr, ...
        fullfile(countDir, sprintf('label_%d_count.nii',segIDs(k))), ...
        reshape(counts(:,k),refSize),'float32');

    write_nifti(refHdr, ...
        fullfile(propDir, sprintf('label_%d_prop.nii',segIDs(k))), ...
        reshape(props(:,k),refSize),'float32');
end

% ========================= MAX ATLAS =====================================
[maxCount, idx] = max(counts,[],2);

maxLabel = zeros(nVox,1);
for k=1:nLab
    maxLabel(idx==k)=segIDs(k);
end

write_nifti(refHdr, fullfile(atlasDir,'maxlabel.nii'), reshape(maxLabel,refSize),'float32');
write_nifti(refHdr, fullfile(atlasDir,'maxlabel_count.nii'), reshape(maxCount,refSize),'float32');
write_nifti(refHdr, fullfile(atlasDir,'maxlabel_prop.nii'), reshape(maxCount/nSub,refSize),'float32');

fprintf('\nDONE\n');

out.subjects = subjects;

end

function mkdir_if_needed(p)
mkdir(p);
end

function [V,hdr]=read_nifti(f)
hdr=spm_vol(f); V=spm_read_vols(hdr);
end

function write_nifti(hdr,fname,vol,dt)
h=hdr; h.fname=fname; h.dt=[spm_type(dt) 0]; spm_write_vol(h,vol);
end

function subjectID = extract_subject_id(p)
subjectID=''; parts=strsplit(p,filesep);
for i=1:numel(parts)
    if startsWith(parts{i},'sub-'); subjectID=parts{i}; return; end
end
end

function f = find_subject_file(root,subj,pattern)
f=''; d=dir(fullfile(root,subj,'**',['*' pattern]));
if ~isempty(d); f=fullfile(d(1).folder,d(1).name); return; end
end

function [outPath,cleanup]=unzip_if_needed(p)
cleanup=[]; outPath=p;
if endsWith(p,'.nii.gz')
    tmp=tempname; mkdir(tmp);
    f=gunzip(p,tmp);
    outPath=f{1};
    cleanup=onCleanup(@() rmdir(tmp,'s'));
end
end

function safe_delete(f)
if exist(f,'file'); delete(f); end
end

function n=get_name(p)
[~,n,e]=fileparts(p);
if strcmp(e,'.gz'); [~,n]=fileparts(n); end
end