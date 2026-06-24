function out = coregister_raw_t1w_t2w_to_acpc_for_subjects(subjectSummaryCsv, bidsRawFolder, path2QSIprepdir, outDir)
%COREGISTER_RAW_T1W_T2W_TO_ACPC_FOR_SUBJECTS
% Copy raw T1w/T2w files for selected subjects into a dedicated derivative
% folder, then coregister copies to subject ACPC T1w reference.
% Raw BIDS files are never modified.
%
% Inputs:
%   subjectSummaryCsv : CSV from cortical/subcortical analysis containing a
%                       'subject' column. Subjects in this CSV define the
%                       whitelist for processing.
%   bidsRawFolder     : Raw BIDS root (read-only source).
%   path2QSIprepdir   : QSIPrep root containing ACPC T1w reference.
%   outDir            : Derivative output root for copied/coregistered files.
%
% Output struct fields:
%   out.processingLogCsv
%   out.processingLog
%   out.subjectsProcessed
%   out.subjectsSkipped

if nargin < 4
    error('Usage: coregister_raw_t1w_t2w_to_acpc_for_subjects(subjectSummaryCsv, bidsRawFolder, path2QSIprepdir, outDir)');
end

if ~isfile(subjectSummaryCsv)
    error('Subject summary CSV not found: %s', subjectSummaryCsv);
end

if ~isfolder(bidsRawFolder)
    error('Raw BIDS folder not found: %s', bidsRawFolder);
end

if ~isfolder(path2QSIprepdir)
    error('QSIPrep folder not found: %s', path2QSIprepdir);
end

    mkdir(outDir);

logDir = fullfile(outDir, 'logs');
    mkdir(logDir);

Tsubjects = readtable(subjectSummaryCsv);
if ~ismember('subject', Tsubjects.Properties.VariableNames)
    error('Subject summary CSV must include a subject column: %s', subjectSummaryCsv);
end
subjectIDs = unique(string(Tsubjects.subject));
subjectIDs = subjectIDs(strlength(subjectIDs) > 0);

rows = table('Size', [0 10], ...
    'VariableTypes', {'string','string','string','string','string','string','string','string','string','string'}, ...
    'VariableNames', {'subject','status','raw_t1w','raw_t2w','copy_t1w','copy_t2w','coreg_t1w','coreg_t2w','acpc_ref','message'});

subjectsProcessed = strings(0,1);
subjectsSkipped = strings(0,1);

for i = 1:numel(subjectIDs)
    subID = char(subjectIDs(i));
    fprintf('[raw2acpc] %d/%d %s\n', i, numel(subjectIDs), subID);

    acpcRef = fullfile(path2QSIprepdir, subID, 'anat', sprintf('%s_space-ACPC_desc-preproc_T1w.nii.gz', subID));
    if ~isfile(acpcRef)
        rows(end+1,:) = {string(subID), "skipped", "", "", "", "", "", "", string(acpcRef), "Missing ACPC reference"}; %#ok<AGROW>
        subjectsSkipped(end+1,1) = string(subID); %#ok<AGROW>
        continue
    end

    [rawT1, msgT1] = find_raw_anat_file(bidsRawFolder, subID, 'T1w');
    [rawT2, msgT2] = find_raw_anat_file(bidsRawFolder, subID, 'T2w');
    if isempty(rawT1) || isempty(rawT2)
        msg = strjoin(string({msgT1, msgT2}), ' | ');
        rows(end+1,:) = {string(subID), "skipped", string(rawT1), string(rawT2), "", "", "", "", string(acpcRef), msg}; %#ok<AGROW>
        subjectsSkipped(end+1,1) = string(subID); %#ok<AGROW>
        continue
    end

    subjOutDir = fullfile(outDir, subID, 'anat');
    mkdir(subjOutDir);

    try
        copyT1 = copy_with_desc_suffix(rawT1, subjOutDir, 'desc-copyfromraw');
        copyT2 = copy_with_desc_suffix(rawT2, subjOutDir, 'desc-copyfromraw');

        % Coregister copied files only; raw files remain untouched.
        t1CoregNii = coregMaptoACPC(acpcRef, copyT1, copyT1, 4);
        t2CoregNii = coregMaptoACPC(acpcRef, copyT2, copyT2, 4);

        t1CoregNii = rename_coreg_output(t1CoregNii, 'desc-coregToACPCfromRaw');
        t2CoregNii = rename_coreg_output(t2CoregNii, 'desc-coregToACPCfromRaw');

        t1CoregGz = ensure_gz_output(t1CoregNii);
        t2CoregGz = ensure_gz_output(t2CoregNii);

        rows(end+1,:) = {string(subID), "ok", string(rawT1), string(rawT2), string(copyT1), string(copyT2), string(t1CoregGz), string(t2CoregGz), string(acpcRef), ""}; %#ok<AGROW>
        subjectsProcessed(end+1,1) = string(subID); %#ok<AGROW>
    catch ME
        rows(end+1,:) = {string(subID), "failed", string(rawT1), string(rawT2), "", "", "", "", string(acpcRef), string(ME.message)}; %#ok<AGROW>
        subjectsSkipped(end+1,1) = string(subID); %#ok<AGROW>
    end
end

processingLogCsv = fullfile(logDir, 'raw_t1w_t2w_coregister_to_acpc_log.csv');
writetable(rows, processingLogCsv);

out = struct();
out.processingLogCsv = processingLogCsv;
out.processingLog = rows;
out.subjectsProcessed = subjectsProcessed;
out.subjectsSkipped = subjectsSkipped;

fprintf('[raw2acpc] Done. processed=%d skipped/failed=%d\n', numel(subjectsProcessed), numel(subjectsSkipped));
fprintf('[raw2acpc] Log: %s\n', processingLogCsv);

end

function [filePath, message] = find_raw_anat_file(bidsRawFolder, subID, suffix)
filePath = '';
message = '';

anatDir = fullfile(bidsRawFolder, subID, 'anat');
if ~isfolder(anatDir)
    message = sprintf('Missing anat dir: %s', anatDir);
    return
end

% Prefer sequences with explicit acquisition tokens
if strcmpi(suffix, 'T1w')
    % Only accept T1w files that include the 'acq-mprage' token and 'rec-norm'
    candidates = dir(fullfile(anatDir, sprintf('%s*acq-mprage_rec-norm*_T1w.nii*', subID)));
else
    % Only accept T2w files that include the 'acq-space' token and 'rec-norm'
    candidates = dir(fullfile(anatDir, sprintf('%s*acq-space_rec-norm*_T2w.nii*', subID)));
end

if isempty(candidates)
    message = sprintf('No %s candidate with required acq token found in %s', suffix, anatDir);
    return
end

names = sort({candidates.name});
filePath = fullfile(anatDir, names{1});
if numel(names) > 1
    message = sprintf('Multiple %s candidates with required token, selected first lexicographic: %s', suffix, names{1});
end

end

function outFile = copy_with_desc_suffix(inFile, outDir, descTag)

[inDir, name, ext] = fileparts(inFile); %#ok<ASGLU>
if strcmp(ext, '.gz')
    [~, name2, ext2] = fileparts(name);
    stem = name2;
    outFile = fullfile(outDir, [inject_desc(stem, descTag) ext2 ext]);
else
    stem = name;
    outFile = fullfile(outDir, [inject_desc(stem, descTag) ext]);
end

if ~copyfile(inFile, outFile, 'f')
    error('Failed to copy %s to %s', inFile, outFile);
end

end

function outNii = rename_coreg_output(inNii, descTag)
[p, n, e] = fileparts(inNii);
outNii = fullfile(p, [inject_desc(n, descTag) e]);
if strcmp(inNii, outNii)
    return
end
if exist(outNii, 'file')
    delete(outNii);
end
movefile(inNii, outNii, 'f');
end

function outStem = inject_desc(stem, descTag)
if contains(stem, '_desc-')
    outStem = regexprep(stem, '_desc-[^_]+', ['_' descTag], 'once');
else
    outStem = regexprep(stem, '(_[A-Za-z0-9-]+)$', ['_' descTag '$1'], 'once');
    if strcmp(outStem, stem)
        outStem = [stem '_' descTag];
    end
end
end

function outGz = ensure_gz_output(outNii)
if endsWith(outNii, '.gz')
    outGz = outNii;
    return
end

if ~isfile(outNii)
    error('Expected coregistered output not found: %s', outNii);
end

outGz = [outNii '.gz'];
if isfile(outGz)
    delete(outGz);
end

gzip(outNii);
delete(outNii);
end