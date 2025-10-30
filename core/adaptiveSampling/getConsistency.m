function consistency = getConsistency(theta, angleConsistency, angleInconsistency, distancesUnit, minDistance)

%--% Input:
% theta: column vector of largest subspace angles of all edges
% angleConsistency: lower threshold for subspace angle (consistency)
% angleInconsistency: upper threshold for subspace angle (inconsistency)
% distancesUnit: length of each edge measured in the unit space
% minDistance: minimal lenght allowed for neighboring samples with unknown
% consistency

%--% Output:
% consistency: column vector with the following flag
%   1: samples of this edge are consistent
%   0: samples of this edge have an angle above threshold, but could be
%   consistent
%   -1: samples of this edge are inconsistent (angle almost 90)

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% initialize storage

consistency = zeros(size(theta));

%% fill storage

for i = 1:size(theta,1)
    
    if theta(i) <= angleConsistency
        
        consistency(i) = 1;
        
    elseif theta(i) > angleConsistency && theta(i) < angleInconsistency && distancesUnit(i) > minDistance
        
        consistency(i) = 0;
        
    else
        
        consistency(i) = -1;
    end
end