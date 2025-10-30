function distancesUnit = getEdgeLengths(edges, S_unit)

%--% Input
% edges: list of edges (each row contains index of the two samples it
% connects)
% S_unit: samples in the unit space, one sample per row

%--% Output
% distancesUnit: length of the edges in the unit space

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% initialize storage

distancesUnit = zeros(size(edges, 1), 1);

%% loop over all edges

for i = 1:size(edges, 1)

    distancesUnit(i) = norm(S_unit(edges(i,1), :) - S_unit(edges(i,2), :), 2);

end
