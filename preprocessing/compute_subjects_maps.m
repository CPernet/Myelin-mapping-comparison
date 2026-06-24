function [subs2keepAfterproc] = compute_subjects_maps(subjectsKeep,t1wACPCfiles,T1andT2pairs,mp2ragemag1files,bidsRawFolder,path2T1T2dir,path2R1mapdir)

% ----------------------------------------------
% function [] = compute_subjects_maps()
% coregister t2w image from scanner space to T1w oriented to ACPC using rigid
% transformation to t1ACPC reference - using spline interpolation
t2wACPCpath = cell(numel(subjectsKeep),1);
for s = 1:numel(subjectsKeep)
    t2wACPCpath{s} = coregtoACPC(t1wACPCfiles{s}, T1andT2pairs{s,2});
end

% perform multispectral tissue segmentation using 2 guassians for WM/GM/CSF segmentation.
% software used is spm12. Resulting output is the individual tissue
% probabilitymaps, deformation fields for spatial normalization and data
% files containg volume info such as TIV. All is done in our ACPC space.
t1wt2wpairsACPC = {t1wACPCfiles{:}; t2wACPCpath{:}}';
bids_anat_process_largeoutput(t1wt2wpairsACPC,'','FastSurfer','off') %on anat T1w T2W
delete(t2wACPCpath{:}) %t2w-ACPC is now redundant

% do the same segmentation put in scanner space, and use generated files in
% T1T2-ratio generation
bids_anat_process_largeoutput(T1andT2pairs,'','FastSurfer','off') %on anat T1w T2W

% t1t2 proceccing
% We build path to subject specific segmentation folder and  choose subject specific output dir 
% whereafter we feed pairwise t1w and t2w images in scanner space to our
% T1T2w-ratio pipiline.
%%
path2T1T2dir = [path2T1T2dir '_updated'];
mkdir(path2T1T2dir);
%segDerivativesFolder = fullfile(bidsDerivFolder,'pipeline-bids_anat_process/derivatives/SPM12_pipeline/');
segDerivativesFolder = fullfile(bidsRawFolder,'derivatives/SPM12_pipeline/');
T1wT2wratiopath = cell(numel(subjectsKeep),1);
outACPCratiopath = T1wT2wratiopath;
for s = 1:numel(subjectsKeep)
    subID = subjectsKeep{s};
    subjectSegFolder = fullfile(segDerivativesFolder,subID,'anat');
    subjectOutFolder = fullfile(path2T1T2dir,subID,'anat');
    mkdir(subjectOutFolder);
    % run T1T2-pipeline on subject
    unzippedT1T2Files = gunzip(T1andT2pairs(s,:));
    T1wT2wratiopath{s} = T1T2ratio_pipeline(unzippedT1T2Files(1),unzippedT1T2Files(2),'outputdir',subjectOutFolder,'segmentdir',subjectSegFolder);  

    % Coregister the generated t1w/t2w-ratio map to ACPC space using the t1w image in scanner space as
    % source for rigid transformation estimation to t1w reference in ACPC
    % space. Default spm12 settings are used for the transformation e.g.
    % spline interpolation.
    outACPCratiopath{s} = coregMaptoACPC(t1wACPCfiles(s),unzippedT1T2Files(1),T1wT2wratiopath(s));
    delete(unzippedT1T2Files{:})
end
save(fullfile(fileparts(path2codefolder),'workspacefiles/T1T2ratio_ACPCspace_paths_v2.mat'), 'T1wT2wratiopath');

%mp2rage
%%
% run R1map generation pipeline, read documentation for details
path2R1mapdir = [path2R1mapdir '_updated'];
addpath(genpath('mp2rage_based_t1-mapping'))
mp2rage2t1(bidsRawFolder,'outputdir',path2R1mapdir)
rmpath(genpath('mp2rage_based_t1-mapping'))

%% 2 realign R1 map ACPC

% Coregister the generated R1map to ACPC space using the inv-1 magnitude image 
% in scanner space as source for rigid transformation estimation to t1w reference in ACPC
% space. Default spm12 settings are used for the transformation e.g.
% spline interpolation.

ACPCr1Mappath = cell(numel(subjectsKeep),1);
for s = 1:numel(subjectsKeep)
    subID = subjectsKeep{s};
    % if ~(subID == "sub-59660")
    %     continue
    % end
    R1mapfilepath = fullfile(path2R1mapdir,subID,'anat',[subID '_desc-B1corrected_R1map.nii.gz']);
    %sanity check
    if contains(t1wACPCfiles{s},subID) && contains(mp2ragemag1files{s},subID) ...
            && exist(R1mapfilepath,'file')
    % Crop magnitude image
    croppedMagPath = crop_x_lastline(mp2ragemag1files{s});

    ACPCr1Mappath{s} = coregMaptoACPC( ...
    t1wACPCfiles(s), ...
    croppedMagPath, ...
    R1mapfilepath);
    else
        if exist(R1mapfilepath,'file')
            warning('Skipping subject %s: provided files dont contain the same subID', ...
                 subID);
        else
            warning('Skipping subject %s: provided R1map don''t exist', ...
                 subID); 
        end
    end
end
save('workspacefiles/R1map_ACPCspace_paths_v2.mat', 'ACPCr1Mappath')


%%  Sort subjects to only subjects which survived processing
load('workspacefiles/R1map_ACPCspace_paths_v2.mat', 'ACPCr1Mappath')

emptyMask = cellfun(@(x) isempty(x) || ...
    (ischar(x) && strlength(string(x))==0) || ...
    (isnumeric(x) && isempty(x)), ACPCr1Mappath);

ACPCr1Mappath    = ACPCr1Mappath(~emptyMask);
allPaths = string(ACPCr1Mappath(:));
% extract "sub-XXXXX" from each path
subFromPath = regexp(allPaths, 'sub-[^_/\\]+', 'match', 'once');
subFromPath = subFromPath(~cellfun('isempty', subFromPath));
subFromPath = unique(subFromPath);
subs2keepAfterproc = intersect(subjectsKeep, subFromPath, 'stable');
% end
% ----------------------------------------------

end