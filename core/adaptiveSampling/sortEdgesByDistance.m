function edges = sortEdgesByDistance(edges, S_unit)

%--% Input
% edges: matrix that contains connectivity of samples (indices of the two
% samples per row)
% S_unit: position of samples in unit space [0,1]

%--% Output
% edgesSorted: matrix like edges, but sorted with decreasing distance

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% compute distance between samples of each edge

% initialize distance storage
distances = zeros(size(edges,1), 1);

% loop over all edges
for i = 1:size(edges, 1)
    
    % compute distance as euclidian norm of difference
    distances(i) = norm(S_unit(edges(i,1),:) - S_unit(edges(i,2),:), 2);
    
end

%% sort edges by decreasing distance

% concatenate distances and edges
extendedList = [distances, edges];

% sort the rows based on the first column
sortedExtendedList = sortrows(extendedList, 'descend');

% get sorted edges
edges = sortedExtendedList(:,2:end);

end
