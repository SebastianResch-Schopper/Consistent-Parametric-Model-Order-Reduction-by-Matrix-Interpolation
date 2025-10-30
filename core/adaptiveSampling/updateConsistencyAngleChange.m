function [consistency , createNewEdge] = updateConsistencyAngleChange(consistency, consistencies, edges, oldNeighborsAngle, idNewSample)

%--% Input
% consistency: array of flags whether the edge is consistent (1),
% inconsistent (-1) or unknown
% consistencies: consistency of the new sample with the old neighbors
% edges: list of connections between samples
% oldNeighborsAngles: ids of the samples that were connected before the new
% sample was placed between them
% idNewSample: id of the new sample

%--% Output
% consistency: updated array of flags whether the edge is consistent (1),
% inconsistent (-1) or unknown
% createNewEdge: Boolean vector stating whether a new edge needs to be
% created

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% find the new edges in the list of edges

[tf1, index1] = ismember([oldNeighborsAngle(1), idNewSample], edges, 'rows');
[tf2, index2] = ismember([oldNeighborsAngle(2), idNewSample], edges, 'rows');

%% replace the value of the consistency with the real value or create a new edge

if tf1 == 1
    consistency(index1) = consistencies(1);
    createNewEdge(1) = false;
else % new edge needs to be created
    createNewEdge(1) = true;
end

if tf2 == 1
    consistency(index2) = consistencies(2);
    createNewEdge(2) = false;
else % new edge needs to be created
    createNewEdge(2) = true;
end

end %function