function check_FS_data(subs2keepAfterproc,path2rawFSdir,path2FSdir)

% ----------------------------------------------
% function [] = check_FS_data()
% setup subdir for relevant subs (
% copy relevant FS subjects too path2FSdir to do QC.
% Ensure destination root exists
if ~exist(path2FSdir,'dir')
    mkdir(path2FSdir);

for s = 1:numel(subs2keepAfterproc)

    subID = subs2keepAfterproc{s};

    sourceFolder = fullfile(path2rawFSdir, subID);
    destFolder   = fullfile(path2FSdir, subID);

    if ~exist(sourceFolder,'dir')
        warning('FastSurfer folder missing for %s → skipping', subID);
        continue
    end

    % If already exists in new location, remove it first (clean copy)
    if exist(destFolder,'dir')
        fprintf('Removing existing folder for %s in new dir...\n', subID);
        rmdir(destFolder,'s');
    end

    fprintf('Copying %s ...\n', subID);
    copyfile(sourceFolder, destFolder);

end

fprintf('Finished copying %d subjects.\n', numel(subs2keepAfterproc));

else 
    warning('Subjects already have a new folder, continuing QC on existing folder.\n');
end

%after QC, subjects have been removed, keep only subjects that survived
FSdirSubs = dir(fullfile(path2FSdir,'sub-*'));
FSdirsubnames = string({FSdirSubs.name}');
subs2keepAfterQC = intersect(subs2keepAfterproc, FSdirsubnames, 'stable');


%% update participants.tsv to only have relevant subjects
% Copy
src_tsv  = fullfile(bidsRawFolder,'participants.tsv');
src_json = fullfile(bidsRawFolder,'participants.json');

dst_tsv  = fullfile(path2FSdir,'participants.tsv');
dst_json = fullfile(path2FSdir,'participants.json');

copyfile(src_tsv,  dst_tsv);
copyfile(src_json, dst_json);

% Load
t = readtable(dst_tsv,'FileType','text','Delimiter','\t','TreatAsEmpty',{'N/A','n/a'});

% Filter
keepMask = ismember(t.participant_id, subs2keepAfterQC);
t = t(keepMask,:);

% Optional: reorder
[~, idx] = ismember(subs2keepAfterQC, t.participant_id);
t = t(idx,:);

% Save
writetable(t, dst_tsv,'FileType','text','Delimiter','\t');


%% Run QC on new subs
% Set cd to where you want to store the tables

currentWorkingFolder = pwd;
QCoutdir = fullfile(path2FSdir,'QC_outlier_tables');
mkdir(QCoutdir);

cd(QCoutdir)

% This function will create tables with FS stats about surface areas, 
% thicknesses and volumes for all regions and store them in 'tabledir'
Make_FStable(path2FSdir,path2FSdir,QCoutdir);

% Files
first_tsv  = fullfile(QCoutdir,'FS_Volumes.tsv');
second_tsv = fullfile(QCoutdir,'FS_Thicknesses.tsv');
third_tsv  = fullfile(QCoutdir,'FS_SurfaceAreas.tsv');

files = {first_tsv, second_tsv, third_tsv};
subsToRemove = {'sub-58447','sub-59371'};

for f = 1:numel(files)

    if ~exist(files{f},'file')
        warning('File not found: %s', files{f});
        continue
    end

    t = readtable(files{f}, ...
        'FileType','text', ...
        'Delimiter','\t', ...
        'TreatAsEmpty',{'N/A','n/a'});

    if ~ismember('participant_id', t.Properties.VariableNames)
        warning('participant_id column not found in %s', files{f});
        continue
    end
    removeMask = ismember(t.participant_id, subsToRemove);
    t(removeMask,:) = [];

    % Overwrite file
    writetable(t, files{f}, ...
        'FileType','text', ...
        'Delimiter','\t');

    fprintf('Updated: %s\n', files{f});
end

% Compute outliers
% Output will be stored in current directory
outlier_surface = FS_QC("FS_SurfaceAreas.tsv");
outlier_thickness = FS_QC("FS_Thicknesses.tsv");
outlier_volume = FS_QC("FS_Volumes.tsv");

% This saves the workspace so you can look into the outliers stored in
% outlier_surface, outlier_thickness and outlier_volume 
save('workspace.mat','outlier_surface','outlier_thickness','outlier_volume')

cd(currentFolder)

%% internal QC
cd /indirect/student/kallefalk/MSc_project/Code/free-surfer-qc/SCRIPTS % directory to folder with matlab files
addpath(path2FSdir) % path to FS subject output

%Create folder for Internal QC output

InternalQC_outputdir = fullfile(path2FSdir,'Internal_ENIGMA_QC');

mkdir(InternalQC_outputdir); 

FS_directory = path2FSdir; % this is the directory to your FS processed subjects 

a=dir(char(strcat(FS_directory,'/*'))); %this makes sure to only include subject folders that contain FS output

for x = 3:size(a,1) % a will have the size [(n+2) 1] where n is the number of subjects
    [c,b,d]=fileparts(a(x,1).name); %b becomes the subject_name
%display(['Running on subject: ', b, ': ', num2str(x-2), ' of ', num2str(size(a,1)-2)]);
fprintf('Running subject %s %s of %s\n',b,num2str(x-2), num2str(size(a,1)-2))

    try
        func_make_corticalpngs_ENIGMA_QC(InternalQC_outputdir, b,[FS_directory,'/', b,'/mri/orig.mgz'],...
            [FS_directory,'/', b,'/mri/aparc+aseg.mgz']);
    catch qcerror
        report{x}=sprintf('subject %s %s',b,qcerror.message);
    end
display(['Done with subject: ', b, ': ', num2str(x-2), ' of ', num2str(size(a,1)-2)]);
end

% Make sure you have all rights to the make_ENIGMA_QC_webpage.sh script
command = ['chmod 777 ', 'make_ENIGMA_QC_webpage.sh'];
[status, cmdout] = system(command);

% Run the script and direct to output folder
command = ['./make_ENIGMA_QC_webpage.sh',' ', char(InternalQC_outputdir)];
[status, cmdout] = system(command);

%This script will create a webpage called ENIGMA_Cortical_QC.html  in the same folder as your QC output.

%% Make External QC

fsqcfolder = fullfile(path2FSdir,'fsqcdir');
mkdir(fsqcfolder);
projectCodeFolder = '/indirect/student/kallefalk/MSc_project/Code/';
qcCodeFolder = fullfile(projectCodeFolder,'free-surfer-qc/SCRIPTS/ENIGMA_QC_cortical_updApril2021');

sprintf('export SUBJECTS_DIR=%s',path2FSdir)

cmd = [
    'proc_bids; ' ...
    'cd ' qcCodeFolder '; ' ...
    './make_cortical_FreeSurfer_external_QC_v2_loop.sh' ...
];
system(cmd)

cmd = [
    'proc_bids; ' ...
    'cd ' qcCodeFolder '; ' ...
    'sh make_ENIGMA_QC_external_webpage_v2.sh '...
    fsqcfolder '/ '...
    path2FSdir '/'
];
% when done
system(cmd)

%% Perform subcortical QC based on ENIGMA-pipeline

Code_dir = '/indirect/student/kallefalk/MSc_project/Code/free-surfer-qc/SCRIPTS/ENIGMA_QC';
curDir = pwd;
cd(Code_dir) % directory to folder with matlab files
%setup folderpath to processed subjects
FS_directory=path2FSdir; % this is the directory to your FS processed subjects 
addpath(FS_directory) % path to FS subject output
%Create folder for Internal QC output
QC_output_directory = fullfile(path2FSdir,'QC_Subcortical'); % this is where the output wil be stored
mkdir(QC_output_directory);

a=dir(char(strcat(FS_directory,'/sub-*'))); %this makes sure to only include subject folders that contain FS output

for x = 1:size(a,1) % a will have the size [(n+2) 1] where n is the number of subjects
    [c,b,d]=fileparts(a(x,1).name); %b becomes the subject_name
%display(['Running on subject: ', b, ': ', num2str(x-2), ' of ', num2str(size(a,1)-2)]);
    fprintf('Running subject %s %s of %s\n',b,num2str(x), num2str(size(a,1)))

    try
        func_make_subcorticalFS_ENIGMA_QC(QC_output_directory, b,[FS_directory,'/', b,'/mri/orig.mgz'],...
            [FS_directory,'/', b,'/mri/aparc+aseg.mgz']);
    catch qcerror
        report{x}=sprintf('subject %s %s',b,qcerror.message);
    end
    display(['Done with subject: ', b, ': ', num2str(x), ' of ', num2str(size(a,1))]);
end

% Make sure you have all rights to the make_ENIGMA_QC_webpage.sh script
command = ['chmod 777 ', 'make_subcortical_ENIGMA_QC_webpage.sh'];
[status, cmdout] = system(command);

% Run the script and direct to output folder
command = ['./make_subcortical_ENIGMA_QC_webpage.sh',' ', char(QC_output_directory)];
[status, cmdout] = system(command);

%This script will create a webpage called ENIGMA_Hypothalamic_QC.html  in the same folder as your QC output.

cd(curDir)
end