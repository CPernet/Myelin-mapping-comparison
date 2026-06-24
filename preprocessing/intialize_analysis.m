function [Ffilt,T1andT2pairs , t1wACPCfiles, mp2ragemag1files, subjectsKeep] = intialize_analysis(path2codefolder)


cd(fileparts(path2codefolder))
system('git clone https://github.com/bids-standard/bids-matlab.git');
system('git clone https://gitlab.nru.dk/cyrilpernet/bids-curation.git');
system('git clone https://gitlab.nru.dk/cyrilpernet/t1_t2_ratio-images.git');
system('git clone https://gitlab.nru.dk/cyrilpernet/free-surfer-qc.git');
system('git clone https://gitlab.nru.dk/kalle.falk/mp2rage_based_t1-mapping.git');
%system('git clone https://github.com/xiangruili/dicm2nii.git');

addpath(genpath('free-surfer-qc'));
addpath('bids-matlab');
addpath(genpath('bids-curation'));
addpath('t1_t2_ratio-images');
addpath(genpath('spm_local'));

% path setup

%inputpaths
bidsDerivFolder = '/indirect/bidsderiv/BrainDrugs-Depression/';
bidsRawFolder = '/indirect/bidsinprogress/BDD/';
projectFolder = '/indirect/student/kallefalk/MSc_project/';
rawBIDSpath = bidsRawFolder;
path2QSIrecondir = fullfile(bidsDerivFolder,'pipeline-QSIRecon_version-1.1.1_NODDI/derivatives/qsirecon-NODDI/');
path2QSIprepdir = fullfile(bidsDerivFolder,'pipeline-QSIPrep_version-1.1.1');
path2rawFSdir = fullfile(bidsDerivFolder,'pipeline-FastSurfer_version-v2.3.3');

% outputpaths
path2T1T2dir = fullfile(bidsDerivFolder,'pipeline-T1T2pipeline');
path2R1mapdir = fullfile(bidsDerivFolder,'pipeline-mp2rage_2_T1map');
path2FSdir = fullfile(bidsDerivFolder,'pipeline-SPM_VBM');

save('workspacefiles/dirpaths.mat')
%% Load directory info containg file-tree
% rawBIDS = bids.layout(rawBIDSpath);
% noddiBIDS = bids.layout(path2QSIrecondir,'use_schema',false);
% qsiprepBIDS = bids.layout(path2QSIprepdir,'use_schema',false);
% save('workspacefiles/workspaceBIDS.mat','rawBIDS','noddiBIDS','qsiprepBIDS')

%% Make query
load('workspacefiles/workspaceBIDS.mat')
F = struct();

% Load relevant file paths into F-struct

% paths to T1w/T2w-ratio files
F.t1w = bids.query(rawBIDS, 'data', 'modality', 'anat', 'suffix', 'T1w', 'rec','norm');
F.t1wjson = bids.query(rawBIDS, 'metafiles', 'modality', 'anat', 'rec','norm', 'suffix', 'T1w')';
F.t2w = bids.query(rawBIDS, 'data', 'modality', 'anat', 'suffix', 'T2w', 'rec','norm','acq','space', 'extension','.nii.gz');
F.t2wjson = bids.query(rawBIDS, 'metafiles', 'modality', 'anat', 'rec','norm', 'acq','space','suffix', 'T2w')';

% paths to MP2RAGE files and B1-field map for R1map grenration
F.mp2rageinv1mag = bids.query(rawBIDS, 'data', 'modality', 'anat', 'suffix', 'MP2RAGE', 'inv','1','part','mag','extension', '.nii.gz');
F.mp2rageinv1magjson = bids.query(rawBIDS, 'metafiles', 'modality', 'anat','inv','1', 'part','mag', 'suffix', 'MP2RAGE')';
F.mp2rageinv1phase = bids.query(rawBIDS, 'data', 'modality', 'anat', 'suffix', 'MP2RAGE','inv','1','part','phase', 'extension', '.nii.gz');
F.mp2rageinv1phasejson = bids.query(rawBIDS, 'metafiles', 'modality', 'anat','inv','1','part','phase', 'suffix', 'MP2RAGE')';
F.mp2rageinv2mag = bids.query(rawBIDS, 'data', 'modality', 'anat', 'suffix', 'MP2RAGE', 'inv','2','part','mag','extension', '.nii.gz');
F.mp2rageinv2magjson = bids.query(rawBIDS, 'metafiles', 'modality', 'anat','inv','2', 'part','mag','suffix', 'MP2RAGE')';
F.mp2rageinv2phase = bids.query(rawBIDS, 'data', 'modality', 'anat', 'suffix', 'MP2RAGE','inv','2','part','phase', 'extension', '.nii.gz');
F.mp2rageinv2phasejson = bids.query(rawBIDS, 'metafiles', 'modality', 'anat', 'inv','2','part','phase','suffix', 'MP2RAGE')';
F.fmap = bids.query(rawBIDS, 'data', 'modality', 'fmap', 'suffix', 'RB1map', 'extension', '.nii.gz');
F.fmapjson = bids.query(rawBIDS, 'metafiles', 'modality', 'fmap', 'suffix', 'RB1map')';

% paths to reference t1w
F.t1wACPC = bids.query(qsiprepBIDS, 'data', 'modality', 'anat', 'suffix', 'T1w'); % from hannas pipeline

% paths to low-res NODDI paramter maps
F.odi = bids.query(noddiBIDS, 'data', 'modality', 'dwi','param','od','desc','');
F.isovf = bids.query(noddiBIDS, 'data', 'modality', 'dwi','param','isovf');
F.icvf = bids.query(noddiBIDS, 'data', 'modality', 'dwi','param','icvf','desc','');



%% Compute subjectsKeep and filter all fields
requiredFields = { ...
    't1w','t1wjson','t1wACPC','t2w','t2wjson', ...
    'mp2rageinv1mag','mp2rageinv1magjson', ...
    'mp2rageinv1phase','mp2rageinv1phasejson', ...
    'mp2rageinv2mag','mp2rageinv2magjson', ...
    'mp2rageinv2phase','mp2rageinv2phasejson', ...
    'fmap','fmapjson', ...
    'odi','isovf','icvf' ...
    };

% filter files path struct to only keep  subjects with all files specified
% in the requiredfields struct
[subjectsKeep, Ffilt] = keepSubjectsWithAllRequired(F, requiredFields);

fprintf('Subjects with ALL required files: %d\n', numel(subjectsKeep));
if ~isempty(subjectsKeep)
    disp(subjectsKeep(1:min(10,end)))
end


%% manual file remove for specific subjects with multiple files
T2wRemove = {
    '/indirect/bidsdata/in_progress/BDD/sub-58768/anat/sub-58768_acq-space_rec-norm_run-1_T2w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-59376/anat/sub-59376_acq-space_rec-norm_run-1_T2w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60147/anat/sub-60147_acq-space_rec-norm_run-1_T2w.nii.gz'
    };
T2wJSONRemove = {
    '/indirect/bidsdata/in_progress/BDD/sub-58768/anat/sub-58768_acq-space_rec-norm_run-1_T2w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-59376/anat/sub-59376_acq-space_rec-norm_run-1_T2w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60147/anat/sub-60147_acq-space_rec-norm_run-1_T2w.json'
    };
T1wRemove = {
    '/indirect/bidsdata/in_progress/BDD/sub-58778/anat/sub-58778_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-58768/anat/sub-58768_acq-mprage_rec-norm_run-1_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-59136/anat/sub-59136_acq-mprage_rec-norm_run-1_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-59632/anat/sub-59632_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-59886/anat/sub-59886_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60004/anat/sub-60004_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60004/anat/sub-60004_acq-mprage_rec-norm_run-3_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60011/anat/sub-60011_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60026/anat/sub-60026_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60068/anat/sub-60068_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60113/anat/sub-60113_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60115/anat/sub-60115_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60175/anat/sub-60175_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60179/anat/sub-60179_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60190/anat/sub-60190_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60216/anat/sub-60216_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-60313/anat/sub-60313_acq-mprage_rec-norm_run-2_T1w.nii.gz'
    };
T1wJSONRemove = {
    '/indirect/bidsdata/in_progress/BDD/sub-58778/anat/sub-58778_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-58768/anat/sub-58768_acq-mprage_rec-norm_run-1_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-59136/anat/sub-59136_acq-mprage_rec-norm_run-1_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-59632/anat/sub-59632_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-59886/anat/sub-59886_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60004/anat/sub-60004_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60004/anat/sub-60004_acq-mprage_rec-norm_run-3_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60011/anat/sub-60011_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60026/anat/sub-60026_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60068/anat/sub-60068_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60113/anat/sub-60113_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60115/anat/sub-60115_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60175/anat/sub-60175_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60179/anat/sub-60179_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60190/anat/sub-60190_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60216/anat/sub-60216_acq-mprage_rec-norm_run-2_T1w.json'
    '/indirect/bidsdata/in_progress/BDD/sub-60313/anat/sub-60313_acq-mprage_rec-norm_run-2_T1w.json'
    };

% Keep legacy absolute paths in manual exclusion lists compatible if raw
% root changes location.
legacyRawRoot = '/indirect/bidsdata/in_progress/BDD';
if ~strcmp(regexprep(bidsRawFolder, '/+$', ''), legacyRawRoot)
    T2wRemove = strrep(T2wRemove, legacyRawRoot, regexprep(bidsRawFolder, '/+$', ''));
    T2wJSONRemove = strrep(T2wJSONRemove, legacyRawRoot, regexprep(bidsRawFolder, '/+$', ''));
    T1wRemove = strrep(T1wRemove, legacyRawRoot, regexprep(bidsRawFolder, '/+$', ''));
    T1wJSONRemove = strrep(T1wJSONRemove, legacyRawRoot, regexprep(bidsRawFolder, '/+$', ''));
end


mp2rageRemove = {
    '/indirect/bidsdata/in_progress/BDD/sub-58326/anat/sub-58326_run-1_inv-1_part-mag_MP2RAGE.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-58501/anat/sub-58501_run-1_inv-1_part-mag_MP2RAGE.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-59636/anat/sub-59636_run-2_inv-1_part-mag_MP2RAGE.nii.gz'
    '/indirect/bidsdata/in_progress/BDD/sub-59660/anat/sub-59660_run-1_inv-1_part-mag_MP2RAGE.nii.gz'
    };
mp2ragetoKeep = ~ismember(Ffilt.mp2rageinv1mag, mp2rageRemove);


% remove specified files
Ffilt.t2w = Ffilt.t2w(~ismember(Ffilt.t2w, T2wRemove));
Ffilt.t2wjson = Ffilt.t2wjson(~ismember(Ffilt.t2w, T2wJSONRemove));
Ffilt.t1w = Ffilt.t1w(~ismember(Ffilt.t1w, T1wRemove));
Ffilt.t1wjson = Ffilt.t1wjson(~ismember(Ffilt.t1w, T1wJSONRemove));
Ffilt.mp2rageinv1mag = Ffilt.mp2rageinv1mag(mp2ragetoKeep);
Ffilt.mp2rageinv1magjson = Ffilt.mp2rageinv1magjson(mp2ragetoKeep);
Ffilt.mp2rageinv1phase = Ffilt.mp2rageinv1phase(mp2ragetoKeep);
Ffilt.mp2rageinv1phasejson = Ffilt.mp2rageinv1phasejson(mp2ragetoKeep);
Ffilt.mp2rageinv2mag = Ffilt.mp2rageinv2mag(mp2ragetoKeep);
Ffilt.mp2rageinv2magjson = Ffilt.mp2rageinv2magjson(mp2ragetoKeep);
Ffilt.mp2rageinv2phase = Ffilt.mp2rageinv2phase(mp2ragetoKeep);
Ffilt.mp2rageinv2phasejson = Ffilt.mp2rageinv2phasejson(mp2ragetoKeep);

%%
% load relevant files into Nx4 cell where the rows are subject specific,
% first coloumn is the the t1w image and second coloumn is t2w image both
% in scanner space, the 3rd column is the t1w reference in ACPC space for
% later registration and the 4th columns is the paths to the INV-1
% magnitude image of the mp2rage sequence for use in coreg estimation.

N = numel(subjectsKeep);
fileCell = cell(N,3);
getSub = @(p) regexp(p, '(sub-[^_/\\]+)', 'match', 'once');

for i = 1:N
    thisSub = subjectsKeep{i};
    idxT1 = find(strcmp( ...
        cellfun(getSub, Ffilt.t1w, 'UniformOutput', false), ...
        thisSub), 1, 'first');

    if isempty(idxT1)
        error('Missing T1w for %s', thisSub);
    end
    fileCell{i,1} = Ffilt.t1w{idxT1};

    idxT2 = find(strcmp( ...
        cellfun(getSub, Ffilt.t2w, 'UniformOutput', false), ...
        thisSub), 1, 'first');

    if isempty(idxT2)
        error('Missing T2w for %s', thisSub);
    end

    fileCell{i,2} = Ffilt.t2w{idxT2};

    idxT1ACPC = find(strcmp( ...
        cellfun(getSub, Ffilt.t1wACPC, 'UniformOutput', false), ...
        thisSub), 1, 'first');

    if isempty(idxT1ACPC)
        error('Missing T1wACPC for %s', thisSub);
    end

    fileCell{i,3} = Ffilt.t1wACPC{idxT1ACPC};

    idxMP2RAGE = find(strcmp( ...
        cellfun(getSub, Ffilt.mp2rageinv1mag, 'UniformOutput', false), ...
        thisSub), 1, 'first');

    if isempty(idxMP2RAGE)
        error('Missing MP2RAGE inv1 magnitude for %s', thisSub);
    end

    fileCell{i,4} = Ffilt.mp2rageinv1mag{idxMP2RAGE};

end
clear idxT2 idxT1 idxT1ACPC idxMP2RAGE i

T1andT2pairs = fileCell(:,1:2);
t1wACPCfiles = fileCell(:,3);
mp2ragemag1files = fileCell(:,4);


cd(path2codefolder) % change back to original dir


end


function [subjectsKeep, Fout] = keepSubjectsWithAllRequired(Fin, requiredFields)

% Extract "sub-..." from path (works for both folder and filename)
getSub = @(p) regexp(p, '(sub-[^_/\\]+)', 'match', 'once');

% Normalize all fields to cell arrays of char (defensive)
fields = fieldnames(Fin);
Fout = Fin;

% Build subject lists for required fields
subjLists = cell(size(requiredFields));
for i = 1:numel(requiredFields)
    fn = requiredFields{i};
    if ~isfield(Fin, fn)
        error('Required field "%s" not found in input struct F.', fn);
    end
    files = Fin.(fn);
    if isempty(files)
        subjLists{i} = {};
        continue
    end

    % Ensure it's a cell array
    if isstring(files), files = cellstr(files); end

    subs = cellfun(getSub, files, 'UniformOutput', false);
    subs = subs(~cellfun('isempty', subs));   % drop non-matching/empty
    subjLists{i} = unique(subs);
end

% Intersect across all required lists
subjectsKeep = subjLists{1};
for i = 2:numel(subjLists)
    subjectsKeep = intersect(subjectsKeep, subjLists{i});
    if isempty(subjectsKeep)
        break
    end
end
subjectsKeep = subjectsKeep(:)'; % row cell

% Filter every field in Fin by subjectsKeep
for k = 1:numel(fields)
    fn = fields{k};
    files = Fin.(fn);

    if isempty(files)
        Fout.(fn) = files;
        continue
    end

    if isstring(files), files = cellstr(files); end

    subs = cellfun(getSub, files, 'UniformOutput', false);
    keep = ismember(subs, subjectsKeep);
    Fout.(fn) = files(keep);
    Fout.(fn) = Fout.(fn)(:);   % keep as column cell (common for bids.query)
end
end