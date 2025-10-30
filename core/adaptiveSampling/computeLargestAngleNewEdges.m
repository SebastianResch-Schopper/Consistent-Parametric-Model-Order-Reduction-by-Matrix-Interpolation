function theta = computeLargestAngleNewEdges(oldEdges, edges, V, oldTheta)

%--% Input
% oldEdges: list of connectivity before the new samples were added
% edges: new list of connectivity
% V: reduced bases
% oldTheta: largest subspace angles of old edges

%--% Output
% theta: largest subspace angle of each edge

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% initialize theta

% get number of edges
numEdges = size(edges, 1);

% initialize theta
theta = zeros(numEdges, 1);

%% get the edges that did not change

[~, unchanged_old, unchanged_new] = intersect(oldEdges, edges, 'rows');

% compute the complementary set
allEdges = 1:numEdges;
changed_new = setdiff(allEdges', unchanged_new);

%% loop over egdes that did not change

for i = 1:length(unchanged_new)

    % assign the known value
    theta(unchanged_new(i)) = oldTheta(unchanged_old(i));

end

for i = changed_new'

    % perform SVD
    [~,Sigma,~] = svd(V{edges(i,1)}'*V{edges(i,2)});
    
    % compute largest subspace angle
    theta(i) = acosd(Sigma(end,end));
    
end

end % function