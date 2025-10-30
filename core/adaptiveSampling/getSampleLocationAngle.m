function [s, oldNeighbors, minimumAngleFulfilled] = getSampleLocationAngle(S, S_unit, Bounds, theta0, edges0, minDistance)

%--% Input
% S: samples (one sample per row)
% S_unit: samples in unit space
% Bounds: bounds of parameter space (all lower bounds in first row, upper
% bounds in second row)
% theta0: subspace angle for edges with unknown consistency
% edges0: edges with unknown consistency
% minDistance: minimal distance allowed between two samples

%--% Output
% s: sample location (empty if no new location was found)
% oldNeighbors: samples between which the new is located
% minimumAngleFulfilled: flag, whether there are no more samples to add

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% sort edges by their subspace angles in descending order
[~, ids] = sort(theta0, 'descend');

% initialize dist
dist = -1;

%% loop over possible locations

for i = ids'

    % compute position in between those two sample points
    s = mean([S(edges0(i,1),:); S(edges0(i,2),:)]);

    % transform s to unit space
    s_unit = transformToUnitSpace(s, Bounds);

    % get distance to closest sample
    [~, dist] = knnsearch(S_unit, s_unit);

    % check if distance is larger than minimal allowed distance
    if dist >= minDistance
        break
    end
end

%% get the old neighbors (between which s is located)
oldNeighbors = edges0(i,:);

%% check if any sample fulfilled the criterion (last dist must be larger than minDistance)

if dist < minDistance
    % no sample fulfills the criterion
    s = [];
    minimumAngleFulfilled = true;
else
    minimumAngleFulfilled = false;
end