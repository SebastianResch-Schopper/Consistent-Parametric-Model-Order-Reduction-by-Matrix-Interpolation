function [edges, theta, consistency, distancesUnit] = ...
    updateQuantitiesNewEdge(createNewEdge, edges, theta, consistency, ...
    distancesUnit, V, S_unit, consistencies, oldNeighborsAngle, idNewSample)

%--% Input
% createNewEdge: Boolean vector stating whether a new edge needs to be
% created
% edges: list of connections between samples
% theta: largest subspace angles of edges
% consistency: flag, whether samples of this edge are consistent,
% inconsisent or unknown consistency
% distancesUnit: length of edges measured in unit space
% V: reduced bases
% S_unit: samples in unit space (one sample per row)
% consistencies: consistency of the new sample with the old neighbors
% oldNeighborsAngles: ids of the samples that were connected before the new
% sample was placed between them
% idNewSample: id of the new sample

%--% Output
% egdes: new list of edges
% theta: new list of largest subspace angles
% consistency: new list of consistencies
% distancesUnit: new list of distances

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% check if the connection to the first old neighbor needs to be established

for i = 1:2
    if createNewEdge(i) == true
    
        % update edge list
        edges = [edges; [oldNeighborsAngle(i), idNewSample]];

        % compute largest subspace angle between the two samples
        [~,Sigma,~] = svd(V{oldNeighborsAngle(i)}'*V{idNewSample});
        theta = [theta; acosd(Sigma(end,end))];

        % update vector of consistencies
        consistency(end+1, 1) = consistencies(i);

        % compute distance between samples in unit space
        distancesUnit(end+1, 1) = norm(S_unit(oldNeighborsAngle(i),:) - S_unit(idNewSample,:), 2);

    end
end

%% delete edge between old neighbors if necessary

% find the index of the old edge
[tf, ind] = ismember([oldNeighborsAngle(1), oldNeighborsAngle(2)], edges, 'rows');

% check if this edge exists
if tf == 1

    % delete the entry in edges, theta, consistency and distancesUnit
    edges(ind,:) = [];
    theta(ind) = [];
    consistency(ind) = [];
    distancesUnit(ind) = [];

end % function
