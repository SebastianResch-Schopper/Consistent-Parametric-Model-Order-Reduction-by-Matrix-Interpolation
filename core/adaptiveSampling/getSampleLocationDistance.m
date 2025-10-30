function [s, oldNeighbors, maxDistanceFulfilled] = getSampleLocationDistance(S, ...
    S_unit, Bounds, distancesUnit_1, edges_1, minDistance)

%--% Input
% S: samples (one sample per row)
% S_unit: samples in unit space
% Bounds: bounds of parameter space (all lower bounds in first row, upper
% bounds in second row)
% distancesUnit_1: distances of inconsistent edges measured in unit space
% edges_1: inconsistent edges
% minDistance: minimal distance allowed between two samples

%--% Output
% s: sample location (empty if no new location was found)
% oldNeighbors: samples between which the new is located
% maxDistanceFulfilled: flag, whether there are no more samples to add


%% sort edges by their distance in descending order
[~, ids] = sort(distancesUnit_1, 'descend');

% initialize dist
dist = -1;

%% loop over possible locations

for i = ids'

    % compute position in between those two sample points
    s = mean([S(edges_1(i,1),:); S(edges_1(i,2),:)]);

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
oldNeighbors = edges_1(i,:);

%% check if any sample fulfilled the criterion (last dist must be larger than minDistance)

if dist < minDistance
    % no sample fulfills the criterion
    s = [];
    maxDistanceFulfilled = true;
    disp('max Distance fulfilled (distance)')
else
    maxDistanceFulfilled = false;
end