function [Kr_t, Dr_t, Mr_t, Fr_t, Gr_t, R, Vt] = transform(Kr,Dr,Mr,Fr,Gr,V)

% TRANSFORMATION transform the reduced operators into a common coordinate 
% system 
%
% [Kr_t, Dr_t, Mr_t, Fr_t, Gr_t] = transformation(Kr, Dr, Mr, Fr, Gr, V)
% computes a generalized coordinate system from the bases of the numSamples 
% sampled local systems and then transforms the individual reduced 
% operators into a new coordinate system
%
% Input:
%   - Kr: stiffness matrices (r x r) stored in a cell
%   - Dr: damping matrices (r x r) stored in a cell
%   - Mr: mass matrices (r x r) stored in a cell
%   - Fr: input vector (r x 1) stored in a cell
%   - Gr: output vector (1 x r) stored in a cell
%
% Output:
%   - Kr_t: transformed, reduced stiffness matrix (r x r x numSamples 3d-matrix)
%   - Dr_t: transformed, reduced damping matrix (r x r x numSamples 3d-matrix)
%   - Mr_t: transformed, reduced mass matrix (r x r x numSamples 3d-matrix)
%   - Fr_t: transformed, reduced force vector (r x 1 x numSamples 3d-matrix)
%   - Gr_t: transformed, reduced output vector (1 x r x numSamples 3d-matrix)
%
% Reference: Peuscher, Heiko, et al. "Parametric model order reduction by matrix interpolation." (2010): 475-484.
%
% Author: Sebastian Schopper

%% get number of samples and size of reduced models

numSamples = length(Kr);            % length of cell

% size of 1st reduced stiffness matrix: at the moment it is assumed that
% this size is the same for every reduced matrix
r = size(Kr{1}, 1);     

% initial number of degrees of freedom
n = size(V{1}, 1);

%% compute R

% stack all sampled bases together
V_all = cat(2, V{:});

% perform the economy singular value decomposition
[U, ~, ~] = svd(full(V_all), "econ");

% select the first r left singular vectors as generalized coordinate system
R = U(:, 1:r);

% initialize transformed, reduced matrices: since they will all have the
% same size, they can be stored as 3d matrix
Kr_t = zeros(r, r, numSamples);
Dr_t = zeros(r, r, numSamples);
Mr_t = zeros(r, r, numSamples);
Gr_t = zeros(1, r, numSamples);
Fr_t = zeros(r, 1, numSamples);
Vt = zeros(n, r, numSamples);

%% iterate over samples

for i = 1:numSamples
           
    % compute inverse of transformation matrix
    T_inv = R'*V{i};
    
    % perform T'*A*T by using the \ and / operators instead of multiplying
    % with an inverse matrix
    
    Kr_t(:,:,i) = T_inv' \ Kr{i} / T_inv;  
    Dr_t(:,:,i) = T_inv' \ Dr{i} / T_inv;  
    Mr_t(:,:,i) = T_inv' \ Mr{i} / T_inv;  
    Fr_t(:,1,i) = T_inv' \ Fr{i};    
    Gr_t(:,:,i) = Gr{i} / T_inv;
    Vt(:,:,i) = V{i} / T_inv;

end

