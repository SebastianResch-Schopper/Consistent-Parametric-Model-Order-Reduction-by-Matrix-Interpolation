function [consistencies, angles] = getConsistencyAngleChange(oldNeighborsAngle, V, Vnew, angleThreshold, dist, minDistance)

%--% Input
% oldNeighborsAngle: ids of the sample that were neighbors before the new
% sample was placed between them
% V: all reduced bases
% Vnew: reduced basis of the new sample
% angleThreshold: threshold for the subspace angles such that two samples
% are considered consistent
% dist: distance between the new sample and the old neighboring samples
% minDistance: minimal distance allowed between two samples with unknown
% consistency

%--% Output
% consistencies: array with 2 entries, contains the flag, whether the new
% sample is consistent with first and second point of old edge
% angles: arrray with 2 entries, angles between new reduced basis and V1/V2

%% initialize outputs

consistencies = zeros(2,1);
angles = zeros(2,1);

%% get reduced bases of old neighbors

V1 = V{oldNeighborsAngle(1)};
V2 = V{oldNeighborsAngle(2)};

%% compute subspace angles

% perform SVDs
[~,Sig1,~] = svd(Vnew'*V1);
[~,Sig2,~] = svd(Vnew'*V2);
[~,Sig12,~] = svd(V1'*V2);

% compute angles
angles(1,1) = acosd(Sig1(end,end));
angles(2,1) = acosd(Sig2(end,end));
th12 = acosd(Sig12(end,end));

%% check consistency

% the following rule is used
% - consistent (1) if new angle is below threshold
% - possibly consistent (0) if new angle is still above threshold but changed
%   more than 10%, and minimal distance between samples with unknown
%   consistency is not reached yet
% - inconsistent (-1) else

for i = 1:2
    if angles(i,1) < angleThreshold
        consistencies(i,1) = 1;
    elseif angles(i,1) > angleThreshold && angles(i,1) < 0.9*th12 && dist > minDistance
        consistencies(i,1) = 0;
    else
        consistencies(i,1) = -1;
    end
end