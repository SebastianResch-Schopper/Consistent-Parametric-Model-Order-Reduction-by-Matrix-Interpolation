function [consistencies, angles] = checkConsistency(Vnew, V1, V2, th12, angleThreshold)

%--% Input
% Vnew: reduced basis of new sample point
% V1: reduced basis of first point of old edge
% V2: reduced basis of second point of old edge
% th12: largest subspace angle between V1 and V2
% angleThreshold: threshold or largest subspace angle

%--% Output
% consistencies: array with 2 entries, contains the flag, whether the new
% sample is consistent with first and second point of old edge
% angles: arrray with 2 entries, angles between new reduced basis and V1/V2

% author: Sebastian Resch-Schopper (sebastian.resch-schopper@tum.de)

%% initialize outputs

consistencies = zeros(2,1);
angles = zeros(2,1);

%% compute subspace angles

% perform SVDs
[~,Sig1,~] = svd(Vnew'*V1);
[~,Sig2,~] = svd(Vnew'*V2);

% compute angles
angles(1,1) = acosd(Sig1(end,end));
angles(2,1) = acosd(Sig2(end,end));

%% check consistency

% the following rule is used:
% - consistent (1) if new angle is below threshold
% - possibly consistent (0) if new angle is still above threshold but changed
%   more than 10%
% - inconsistent (-1) else

for i = 1:2
    if angles(i,1) < angleThreshold
        consistencies(i,1) = 1;
    elseif angles(i,1) > angleThreshold && angles(i,1) < 0.9*th12
        consistencies(i,1) = 0;
    else
        consistencies(i,1) = -1;
    end
end