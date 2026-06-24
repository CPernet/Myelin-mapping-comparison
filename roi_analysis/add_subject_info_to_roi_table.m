function outFile = add_subject_info_to_roi_table(roiTableFile, xlsxFile, outFile)
%ADD_SUBJECT_INFO_TO_ROI_TABLE
% Merge subject-level metadata from an Excel file into an ROI table.
%
% Required in xlsx:
%   CIMBIID       numeric subject number matching sub-XXXX
%
% Expected columns to add if present:
%   PersonStatus
%   AgeAtMRScan
%   Gender
%
% Input:
%   roiTableFile : output CSV from extract_roi_values
%   xlsxFile     : Excel file with subject-level metadata
%   outFile      : path for merged output CSV
%
% Output:
%   outFile      : path to merged table

Troi = readtable(roiTableFile);
Tsub = readtable(xlsxFile);

if ~ismember('subject', Troi.Properties.VariableNames)
    error('ROI table must contain column: subject');
end

if ~ismember('CIMBIID', Tsub.Properties.VariableNames)
    error('Subject info file must contain column: CIMBIID');
end

% -------------------------------------------------------------------------
% Parse numeric subject code from strings like sub-1234
% -------------------------------------------------------------------------
subjNum = nan(height(Troi),1);

for i = 1:height(Troi)
    subjStr = Troi.subject{i};
    tok = regexp(subjStr, 'sub-(\d+)', 'tokens', 'once');

    if ~isempty(tok)
        subjNum(i) = str2double(tok{1});
    end
end

Troi.CIMBIID = subjNum;

% -------------------------------------------------------------------------
% Keep wanted columns if they exist
% -------------------------------------------------------------------------
wantedCols = {'CIMBIID','PersonStatus','AgeAtMRScan','Gender'};
keepMask = ismember(wantedCols, Tsub.Properties.VariableNames);
wantedCols = wantedCols(keepMask);

TsubSmall = Tsub(:, wantedCols);

% remove duplicate subject rows if any
[~, ia] = unique(TsubSmall.CIMBIID, 'stable');
TsubSmall = TsubSmall(ia,:);

% -------------------------------------------------------------------------
% Merge
% -------------------------------------------------------------------------
Tmerged = outerjoin(Troi, TsubSmall, ...
    'Keys', 'CIMBIID', ...
    'MergeKeys', true, ...
    'Type', 'left');

% move CIMBIID near subject if possible
try
    varNames = Tmerged.Properties.VariableNames;
    idxSubject = find(strcmp(varNames,'subject'),1);
    idxCIMBIID = find(strcmp(varNames,'CIMBIID'),1);

    if ~isempty(idxSubject) && ~isempty(idxCIMBIID) && idxCIMBIID ~= idxSubject+1
        Tmerged = movevars(Tmerged, 'CIMBIID', 'After', 'subject');
    end
catch
end

writetable(Tmerged, outFile);

fprintf('Saved merged ROI + subject info table:\n%s\n', outFile);

end