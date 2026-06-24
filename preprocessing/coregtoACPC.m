function outPath = coregtoACPC(refpath, sourcepath)
% Estimate rigid transform Source -> Ref
% Apply transform to other path
% Rename output to match ref space label (BIDS compliant)
% Remove temporary unzipped files and keep only BIDS compliant coreg of
% otherpath.

    refpath = unwrap_path(refpath);
    sourcepath  = unwrap_path(sourcepath);

    tempFiles = {};  % track files to delete

    if endsWith(refpath,'.gz')
        refpath = gunzip_single(refpath);
        tempFiles{end+1} = refpath;
    end

    if endsWith(sourcepath,'.gz')
        sourcepath = gunzip_single(sourcepath);
        tempFiles{end+1} = sourcepath;
    end

    % Add ",1" for SPM
    ref = [refpath ',1'];
    src = [sourcepath  ',1'];

    spm_jobman('initcfg');
    clear matlabbatch

    matlabbatch{1}.spm.spatial.coreg.estwrite.ref    = {ref};
    matlabbatch{1}.spm.spatial.coreg.estwrite.source = {src};
    matlabbatch{1}.spm.spatial.coreg.estwrite.other  = {''};

    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.cost_fun = 'nmi';
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.sep      = [4 2];
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.tol      = ...
        [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
    matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.fwhm     = [7 7];

    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.interp   = 4;
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.wrap     = [0 0 0];
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.mask     = 0;
    matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.prefix   = 'r';

    out = spm_jobman('run', matlabbatch);

    %Find generated file 
    [SourceDir,SourceName,sourceExt] = fileparts(sourcepath);
    coregotherFile = fullfile(SourceDir, ['r' SourceName sourceExt]);
    
    %Extract space label from reference
    [~,refBase,~] = fileparts(refpath);
    spaceToken = regexp(refBase,'_space-([^_]+)','tokens','once');
    if isempty(spaceToken)
        newSpace = '';  % no space label found -> keep map name space as-is
    else
        newSpace = spaceToken{1};
    end

    if ~isempty(newSpace)
        newBase = local_insert_space_after_sub(SourceName, newSpace);
    else
        newBase = SourceName; % fallback if ref has no '_space-'
    end

    newOutPath = fullfile(SourceDir, [newBase sourceExt]);

    movefile(coregotherFile, newOutPath);
    outPath = newOutPath;

    %Delete temporary unzipped files
    for k = 1:numel(tempFiles)
        if exist(tempFiles{k},'file')
            delete(tempFiles{k});
        end
    end
end

function newBase = local_insert_space_after_sub(oldBase, newSpace)
    % Extract subject label (sub-XXXX)
    subTok = regexp(oldBase, '^(sub-[^_]+)', 'match', 'once');
    if isempty(subTok)
        error('Expected filename to start with "sub-". Got: %s', oldBase);
    end

    % Remove the leading 'sub-XXXX_' part from the rest (if present)
    rest = regexprep(oldBase, ['^' regexptranslate('escape',subTok) '_?'], '');

    % Remove any existing _space-... anywhere in the rest
    rest = regexprep(rest, '(^|_)space-[^_]+_?', '');
    rest = regexprep(rest, '_+', '_');          % collapse double underscores
    rest = regexprep(rest, '^_', '');           % remove leading underscore
    rest = regexprep(rest, '_$', '');           % remove trailing underscore

    if isempty(rest)
        % If nothing left, just do sub + space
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
