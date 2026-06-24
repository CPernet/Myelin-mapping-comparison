function out = get_sagittal_roi_orders()
%GET_SAGITTAL_ROI_ORDERS
% Fixed ROI base-name ordering for hemisphere-separated first-order
% covariance matrices.
%
% Ordering target:
%   - left hemisphere first, then right hemisphere
%   - within each hemisphere: approximate sagittal anterior->posterior
%
% Labels are matched after normalization (lowercase, alphanumeric only).

out = struct();



out.cortical = {
    'superiorfrontal'
    'medialorbitofrontal'
    'rostralmiddlefrontal'
    'lateralorbitofrontal'
    'rostralanteriorcingulate'
    'parstriangularis'
    'parsorbitalis'
    'caudalanteriorcingulate'
    'parsopercularis'
    'caudalmiddlefrontal'
    'insula'
    'transversetemporal'
    'entorhinal'
    'precentral'
    'paracentral'
    'posteriorcingulate'
    'postcentral'
    'parahippocampal'
    'supramarginal'
    'superiortemporal'
    'isthmuscingulate'
    'inferiortemporal'
    'middletemporal'
    'precuneus'
    'fusiform'
    'superiorparietal'
    'inferiorparietal'
    'pericalcarine'
    'lingual'
    'cuneus'
    'lateraloccipital'
    };

out.subcortical = {
    'accumbensarea'
    'caudate'
    'putamen'
    'pallidum'    
    'amygdala'
    'thalamusproper'
    'ventraldc'
    'hippocampus'
    'brainstem'
    };

end
