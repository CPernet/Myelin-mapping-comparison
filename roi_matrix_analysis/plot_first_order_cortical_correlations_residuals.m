function plot_first_order_cortical_correlations_residuals(inFile,outDir,varargin)

p = inputParser;
p.addParameter('showFigures', false, @(x) islogical(x) || isnumeric(x));
p.parse(varargin{:});
showFigures = logical(p.Results.showFigures);
figVis = 'off';
if showFigures
    figVis = 'on';
end

origDefaultFigureVisible = get(0, 'DefaultFigureVisible');
figureVisCleanup = onCleanup(@() set(0, 'DefaultFigureVisible', origDefaultFigureVisible)); %#ok<NASGU>
set(0, 'DefaultFigureVisible', figVis);

    mkdir(outDir);

T = readtable(inFile);
roiOrders = get_sagittal_roi_orders();

% -------------------------------------------------------------------------
% Make a pair label
% -------------------------------------------------------------------------
pairLabel = strcat(T.metric_1, '_vs_', T.metric_2);

% Keep only the 3 expected pairs in a fixed order
pairOrder = {'r1_residual_vs_ratio_residual','r1_residual_vs_icvf_residual','ratio_residual_vs_icvf_residual'};
T = T(ismember(pairLabel, pairOrder), :);
pairLabel = strcat(T.metric_1, '_vs_', T.metric_2);

% -------------------------------------------------------------------------
% Hemisphere-separated ROI plot (fixed LH->RH sagittal order)
% -------------------------------------------------------------------------
baseROI = strip_hemi_from_roi_names(T.roi);
hemiNorm = normalize_hemi_labels(T.hemi, T.roi);
roiHemiLabel = strcat(hemiNorm, '_', baseROI);
roiHemiOrder = reorder_roi_labels(roiHemiLabel, roiOrders.cortical);

M62 = nan(numel(roiHemiOrder), numel(pairOrder));

for i = 1:numel(roiHemiOrder)
    for j = 1:numel(pairOrder)
        idx = strcmp(roiHemiLabel, roiHemiOrder{i}) & strcmp(pairLabel, pairOrder{j});
        if any(idx)
            M62(i,j) = T.pearson_r(find(idx,1,'first'));
        end
    end
end

figure('Color','w','Position',[100 100 700 1200],'Visible', figVis);
imagesc(M62, [-1 1]);
colormap(jet);
colorbar;
axis tight;
set(gca, ...
    'XTick', 1:numel(pairOrder), ...
    'XTickLabel', pairOrder, ...
    'YTick', 1:numel(roiHemiOrder), ...
    'YTickLabel', roiHemiOrder, ...
    'TickLabelInterpreter','none', ...
    'FontSize', 8);
xtickangle(45);
title('First-order cortical correlations by ROI (LH and RH separate)');

saveas(gcf, fullfile(outDir,'first_order_cortical_correlations_62ROIs_residuals.png'));

M62table = array2table(M62, 'VariableNames', pairOrder);
M62table = addvars(M62table, roiHemiOrder, 'Before', 1, 'NewVariableNames', 'roi_hemi');
writetable(M62table, fullfile(outDir,'first_order_cortical_correlations_62ROIs_residuals.csv'));

end

function baseROI = strip_hemi_from_roi_names(roiNames)
baseROI = string(roiNames);
baseROI = regexprep(baseROI, '^ctx-lh-', '');
baseROI = regexprep(baseROI, '^ctx-rh-', '');
baseROI = regexprep(baseROI, '^lh_', '');
baseROI = regexprep(baseROI, '^rh_', '');
baseROI = regexprep(baseROI, '^Left-', '');
baseROI = regexprep(baseROI, '^Right-', '');
baseROI = cellstr(baseROI);
end

function hemiNorm = normalize_hemi_labels(hemiVals, roiVals)
hemiNorm = strings(numel(roiVals), 1);
for i = 1:numel(roiVals)
    h = lower(string(hemiVals{i}));
    r = lower(string(roiVals{i}));
    if startsWith(h, "lh") || contains(h, "left") || startsWith(r, "ctx-lh-") || startsWith(r, "lh_") || startsWith(r, "left-")
        hemiNorm(i) = "lh";
    elseif startsWith(h, "rh") || contains(h, "right") || startsWith(r, "ctx-rh-") || startsWith(r, "rh_") || startsWith(r, "right-")
        hemiNorm(i) = "rh";
    else
        hemiNorm(i) = "mid";
    end
end
hemiNorm = cellstr(hemiNorm);
end

function ordered = reorder_roi_labels(labels, baseOrder)
labels = string(labels(:));
normOrder = normalize_token(baseOrder(:));

hemiRank = ones(numel(labels),1) * 3;
basePart = labels;
for i = 1:numel(labels)
    if startsWith(labels(i), "lh_")
        hemiRank(i) = 1;
        basePart(i) = extractAfter(labels(i), 3);
    elseif startsWith(labels(i), "rh_")
        hemiRank(i) = 2;
        basePart(i) = extractAfter(labels(i), 3);
    end
end

normBase = normalize_token(basePart);
baseRank = ones(numel(labels),1) * (numel(normOrder)+1);
for i = 1:numel(labels)
    idx = find(normOrder == normBase(i), 1, 'first');
    if ~isempty(idx)
        baseRank(i) = idx;
    end
end

[~, ord] = sortrows([hemiRank, baseRank, (1:numel(labels))']);
ordered = cellstr(labels(ord));
end

function out = normalize_token(in)
in = string(in);
out = lower(regexprep(in, '[^a-zA-Z0-9]+', ''));
end