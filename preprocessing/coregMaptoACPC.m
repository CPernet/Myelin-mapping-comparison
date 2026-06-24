function outPath = coregMaptoACPC(refpath, sourcepath, otherpath, interpValue)
% Estimate rigid transform Source -> Ref using temporary copies
% Apply transform to Other using same estimate
% Keep only final resliced Other output renamed with ref space label
% Originals remain untouched

    if nargin < 4 || isempty(interpValue)
        interpValue = 4;
    end

    refpath    = unwrap_path(refpath);
    sourcepath = unwrap_path(sourcepath);
    otherpath  = unwrap_path(otherpath);

    tempFiles = {};   % files to delete at end

    % -------------------------
    % Prepare reference
    % -------------------------
    if endsWith(refpath,'.gz')
        refpath = gunzip_single(refpath);
        tempFiles{end+1} = refpath;
    end

    % -------------------------
    % Prepare source as temp copy
    % -------------------------
    if endsWith(sourcepath,'.gz')
        source_nii = gunzip_single(sourcepath);
        tempFiles{end+1} = source_nii;
    else
        source_nii = sourcepath;
    end

    source_work = make_temp_copy(source_nii, '_tmpcoregsrc');
    tempFiles{end+1} = source_work;

    % -------------------------
    % Prepare other as temp copy
    % -------------------------
    if endsWith(otherpath,'.gz')
        other_nii = gunzip_single(otherpath);
        tempFiles{end+1} = other_nii;
    else
        other_nii = otherpath;
    end

    other_work = make_temp_copy(other_nii, '_tmpcoregoth');
    tempFiles{end+1} = other_work;

    % -------------------------
    % SPM inputs
    % -------------------------
    ref = [refpath ',1'];
    src = [source_work ',1'];
    oth = [other_work ',1'];

    spm_jobman('initcfg');
    clear matlabbatch

    matlabbatch{1}.spm.spatial.coreg.estwrite.ref    = {ref};
    matlabbatch{1}.spm.spatial.coreg.estwrite.source = {src};
    matlabbatch{1}.spm.spatial.coreg.estwrite.other  = {oth};

    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.cost_fun = 'nmi';
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.sep      = [4 2];
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.tol      = ...
        [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.fwhm     = [7 7];

    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.interp   = interpValue;
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.wrap     = [0 0 0];
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.mask     = 0;
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.prefix   = 'r';

    out = spm_jobman('run', matlabbatch); %#ok<NASGU>

    % -------------------------
    % Find generated resliced OTHER
    % -------------------------
    [otherWorkDir,otherWorkName,otherWorkExt] = fileparts(other_work);
    coregOtherFile = fullfile(otherWorkDir, ['r' otherWorkName otherWorkExt]);

    if ~exist(coregOtherFile,'file')
        error('Could not find resliced other file: %s', coregOtherFile);
    end

    % -------------------------
    % Build final output name based on ORIGINAL other filename
    % -------------------------
    [otherOrigDir,otherOrigName,otherOrigExt] = fileparts(other_nii);

    [~,refBase,~] = fileparts(refpath);
    spaceToken = regexp(refBase,'_space-([^_]+)','tokens','once');
    if isempty(spaceToken)
        newSpace = '';
    else
        newSpace = spaceToken{1};
    end

    if ~isempty(newSpace)
        newBase = local_insert_space_after_sub(otherOrigName, newSpace);
    else
        newBase = otherOrigName;
    end

    newOutPath = fullfile(otherOrigDir, [newBase otherOrigExt]);

    movefile(coregOtherFile, newOutPath);
    outPath = newOutPath;

    % -------------------------
    % Cleanup temp files
    % -------------------------
    for k = 1:numel(tempFiles)
        if exist(tempFiles{k},'file')
            delete(tempFiles{k});
        end
    end

    % Delete resliced temp source if it exists
    [srcWorkDir,srcWorkName,srcWorkExt] = fileparts(source_work);
    rSource = fullfile(srcWorkDir, ['r' srcWorkName srcWorkExt]);
    if exist(rSource,'file')
        delete(rSource);
    end
end


function outpath = make_temp_copy(inpath, suffix)
    [p,n,e] = fileparts(inpath);
    outpath = fullfile(p, [n suffix e]);
    copyfile(inpath, outpath);
end


function newBase = local_insert_space_after_sub(oldBase, newSpace)
    subTok = regexp(oldBase, '^(sub-[^_]+)', 'match', 'once');
    if isempty(subTok)
        error('Expected filename to start with "sub-". Got: %s', oldBase);
    end

    rest = regexprep(oldBase, ['^' regexptranslate('escape',subTok) '_?'], '');
    rest = regexprep(rest, '(^|_)space-[^_]+_?', '');
    rest = regexprep(rest, '_+', '_');
    rest = regexprep(rest, '^_', '');
    rest = regexprep(rest, '_$', '');

    if isempty(rest)
        newBase = sprintf('%s_space-%s', subTok, newSpace);
    else
        newBase = sprintf('%s_space-%s_%s', subTok, newSpace, rest);
    end
end


function p = unwrap_path(x)
    if iscell(x), x = x{1}; end
    if isstring(x), x = char(x); end
    p = x;
end


function out = gunzip_single(infile)
    tmp = gunzip(infile);
    out = tmp{1};
end