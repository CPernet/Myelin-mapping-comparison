function cfgQC = set_cfg_MNImaskQC(projectFolder, overlapDir)
cfgQC = struct();
if nargin < 2 || isempty(overlapDir)
    overlapDir = fullfile(projectFolder, 'data', 'derivates', 'voxelwise_mni_correlations_masks');
end
cfgQC.overlapDir = overlapDir;

% optional: focus on selected labels only
%cfgQC.labelIDs = [1006 1016 2006 2016]; 
cfgQC.makeSvg = true;

% optional
cfgQC.sliceDim = 3;
cfgQC.nSlices = 8;
cfgQC.sliceMode = 'nonzero';
end