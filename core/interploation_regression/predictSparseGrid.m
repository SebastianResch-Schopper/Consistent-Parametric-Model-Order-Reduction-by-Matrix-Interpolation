function [K, D, M, F, G] = predictSparseGrid(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, varargin)

% PREDICSPARSEGRID predict operators (or their Cholesky decomposition or 
% their exponential maps) from the sparse grid interpolation models

% % Input
% x: queried parameter point (number of queried points x dimension of 
% parameter space)
% Mdl_K: sparse grid interpolation model for entries in K
% Mdl_D: sparse grid interpolation model for entries in D
% Mdl_M: sparse grid interpolation model for entries in M
% Mdl_F: sparse grid interpolation model for input matrix
% Mdl_G: sparse grid interpolation model for output matrix
% varargin
%   - Y_K_MinMax: matrix containing minimal (1st row) and maximal (2nd
%   row)value in Y_K before normalization
%   - Y_D_MinMax: matrix containing minimal (1st row) and maximal (2nd
%   row)value in Y_D before normalization 
%   - Y_M_MinMax: matrix containing minimal (1st row) and maximal (2nd
%   row)value in Y_M before normalization
%   - Y_F_MinMax: matrix containing minimal (1st row) and maximal (2nd
%   - row)value in Y_F before normalization
%   - Y_G_MinMax: matrix containing minimal (1st row) and maximal (2nd
%   - row)value in Y_G before normalization

%% get additional arguments

if nargin > 6
    
    normalization = true;
    
    Y_K_MinMax = varargin{1};
    Y_D_MinMax = varargin{2};
    Y_M_MinMax = varargin{3};
    Y_F_MinMax = varargin{4};
    Y_G_MinMax = varargin{5};
    
else
    normalization = false;
end

%% get sizes

n_K = size(Mdl_K.vals,1);                % number of learned entries in K, D & M
n_x = size(x, 1);                   % number of queried parameter points
n_F = size(Mdl_F.vals,1);                % number of learned entries in F
n_G = size(Mdl_G.vals,1);                % number of learned entries in G

Y = zeros(1, n_K);

%% prediction of stiffness matrix

r = -0.5 + sqrt(0.25 + 2 * n_K);        % size of reduced matrix
K = zeros(r, r, n_x);

for j = 1:n_x
    for i = 1:n_K

        Mdl_K.selectOutput = i;         % select i-th entry in Y
        Y(i) = spinterp(Mdl_K, x(j, :));

    end
    
    if normalization == true
        K(:,:,j) = Vector2symmMatrix(Y, Y_K_MinMax);
    else
        K(:,:,j) = Vector2symmMatrix(Y);
    end
    
end

%% prediction of damping matrix

D = zeros(r, r, n_x);

for j = 1:n_x
    for i = 1:n_K

        Mdl_D.selectOutput = i;         % select i-th entry in Y
        Y(i) = spinterp(Mdl_D, x(j, :));

    end
    
    if normalization == true
        D(:,:,j) = Vector2symmMatrix(Y, Y_D_MinMax);
    else
        D(:,:,j) = Vector2symmMatrix(Y);
    end
    
end

%% prediction of mass matrix

M = zeros(r, r, n_x);

for j = 1:n_x
    for i = 1:n_K

        Mdl_M.selectOutput = i;         % select i-th entry in Y
        Y(i) = spinterp(Mdl_M, x(j, :));

    end
    
    if normalization == true
        M(:,:,j) = Vector2symmMatrix(Y, Y_M_MinMax);
    else
        M(:,:,j) = Vector2symmMatrix(Y);
    end
    
end

%% prediction of input matrix

Y_F = zeros(1, n_F);

% number of inputs is number of learned entries divided by r
n_i = n_F / r;  

F = zeros(r, n_i, n_x);

for j = 1:n_x
    for i = 1:n_F

        Mdl_F.selectOutput = i;         % select i-th entry in Y
        Y_F(i) = spinterp(Mdl_F, x(j, :));

    end
    
    if normalization == true
        F(:,:,j) = Vector2InputMatrix(Y_F, r, Y_F_MinMax);
    else
        F(:,:,j) = Vector2InputMatrix(Y_F, r);
    end
    
end

%% prediction of output matrix

Y_G = zeros(1, n_G);

% number of outputs is number of learned entries divided by r
n_o = n_G / r;  

G = zeros(n_o, r, n_x);

for j = 1:n_x
    for i = 1:n_G

        Mdl_G.selectOutput = i;         % select i-th entry in Y
        Y_G(i) = spinterp(Mdl_G, x(j, :));

    end
    
    if normalization == true
        G(:,:,j) = Vector2OutputMatrix(Y_G, r, Y_G_MinMax);
    else
        G(:,:,j) = Vector2OutputMatrix(Y_G, r);
    end
    
end

end % function