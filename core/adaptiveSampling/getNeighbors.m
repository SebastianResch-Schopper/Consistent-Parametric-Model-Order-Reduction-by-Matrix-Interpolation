function [neighbors, rows] = getNeighbors(sample, edges)

%--% Input
% sample: id of the sample, of which the nieghbors are sought
% edges: matrix containing the connectivity of the samples

%--% Output
% neighbors: ids of the samples, with which sample is connected
% rows: ids of the edge between sample and the correpsonding neighbor

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% get neighbors

% get rows, in which sample is the first/second point in edges
rows1 = find(edges(:,1) == sample);
rows2 = find(edges(:,2) == sample);

% concatenate to output rows
rows = [rows1; rows2];

% find the neighbors in these rows
neighbors = [edges(rows1, 2); edges(rows2, 1)];
