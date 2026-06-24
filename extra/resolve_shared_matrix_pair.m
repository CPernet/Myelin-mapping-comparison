function [fileA, fileB, matrixTag] = resolve_shared_matrix_pair(baseDirA, baseDirB, orderingTag)

tablesA = fullfile(baseDirA, 'tables');
tablesB = fullfile(baseDirB, 'tables');

listA = find_ordering_candidates(tablesA, orderingTag);
listB = find_ordering_candidates(tablesB, orderingTag);

if isempty(listA)
    error('No %s matrix files found in %s', orderingTag, tablesA);
end
if isempty(listB)
    error('No %s matrix files found in %s', orderingTag, tablesB);
end

tagsA = string({listA.tag});
tagsB = string({listB.tag});
sharedTags = intersect(tagsA, tagsB, 'stable');

if isempty(sharedTags)
    error('No shared matrix size tags found between %s and %s for ordering %s.', baseDirA, baseDirB, orderingTag);
end

dims = zeros(numel(sharedTags), 1);
for i = 1:numel(sharedTags)
    dims(i) = parse_square_dim(sharedTags(i));
end

[~, idxBest] = max(dims);
matrixTag = char(sharedTags(idxBest));

fileA = '';
for i = 1:numel(listA)
    if strcmp(listA(i).tag, matrixTag)
        fileA = listA(i).file;
        break;
    end
end

fileB = '';
for i = 1:numel(listB)
    if strcmp(listB(i).tag, matrixTag)
        fileB = listB(i).file;
        break;
    end
end

if isempty(fileA) || isempty(fileB)
    error('Failed to resolve matrix files for tag %s (%s).', matrixTag, orderingTag);
end

end



function listOut = find_ordering_candidates(tablesRoot, orderingTag)

listing = dir(fullfile(tablesRoot, '*x*', sprintf('covariance_*_%s_r.csv', orderingTag)));
listOut = struct('tag', {}, 'file', {});

for i = 1:numel(listing)
    if listing(i).isdir
        continue;
    end

    parts = split(string(listing(i).folder), filesep);
    tag = string(parts{end});

    if parse_square_dim(tag) <= 0
        continue;
    end

    listOut(end+1).tag = char(tag); %#ok<AGROW>
    listOut(end).file = fullfile(listing(i).folder, listing(i).name);
end

end

function d = parse_square_dim(tag)

tokens = regexp(char(string(tag)), '^(\d+)x(\d+)$', 'tokens', 'once');
if isempty(tokens)
    d = -1;
    return;
end

n1 = str2double(tokens{1});
n2 = str2double(tokens{2});
if ~isfinite(n1) || ~isfinite(n2) || n1 ~= n2
    d = -1;
else
    d = n1;
end

end
