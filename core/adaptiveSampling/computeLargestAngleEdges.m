function theta = computeLargestAngleEdges(edges, V)

%--% Input
% edges: list of connectivity
% V: reduced bases

%--% Output
% theta: largest subspace angle of each edge

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% initialize theta

% get number of edges
numEdges = size(edges, 1);

% initialize theta
theta = zeros(numEdges, 1);

%% loop over egdes

for i = 1:numEdges
    
    % perform SVD
    [~,Sigma,~] = svd(V{edges(i,1)}'*V{edges(i,2)});
    
    % compute largest subspace angle
    theta(i) = acosd(Sigma(end,end));
    
end