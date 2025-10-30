function [K, D, M, F, G] = predictRBE(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, varargin)

% PREDICTPOLYREG predict operators (or their Cholesky decomposition or 
% their exponential maps from the polynomial regression

% % Input
% x: queried parameter point (dimension of parameter space times number of 
% queried points)
% Mdl_K: radial basis network for entries in K
% Mdl_D: radial basis network for entries in D
% Mdl_M: radial basis network for entries in M
% Mdl_F: radial basis network for input matrix
% Mdl_G: radial basis network for output matrix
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

n_x = size(x, 2);                   % number of queried parameter points

%% prediction of stiffness matrix

Y = sim(Mdl_K, x);
Y = Y';     % transpose to have number of queried points x number of outputs

n_K = size(Y, 2);   % number of learned entries in K

r = -0.5 + sqrt(0.25 + 2 * n_K);        % size of reduced matrix
K = zeros(r, r, n_x);

for j = 1:n_x
    
    if normalization == true
        K(:,:,j) = Vector2symmMatrix(Y(j,:), Y_K_MinMax);
    else
        K(:,:,j) = Vector2symmMatrix(Y(j,:));
    end
    
end

%% prediction of damping matrix

Y = sim(Mdl_D, x);
Y = Y';     % transpose to have number of queried points x number of outputs

D = zeros(r, r, n_x);

for j = 1:n_x
    
    if normalization == true
        D(:,:,j) = Vector2symmMatrix(Y(j,:), Y_D_MinMax);
    else
        D(:,:,j) = Vector2symmMatrix(Y(j,:));
    end
    
end

%% prediction of mass matrix

Y = sim(Mdl_M, x);
Y = Y';     % transpose to have number of queried points x number of outputs

M = zeros(r, r, n_x);

for j = 1:n_x
    
    if normalization == true
        M(:,:,j) = Vector2symmMatrix(Y(j,:), Y_M_MinMax);
    else
        M(:,:,j) = Vector2symmMatrix(Y(j,:));
    end
    
end

%% prediction of input matrix

Y = sim(Mdl_F, x);
Y = Y';     % transpose to have number of queried points x number of outputs

n_F = size(Y, 2);   % number of learned entries in F

% number of inputs is number of learned entries divided by r
n_i = n_F / r;  

F = zeros(r, n_i, n_x);

for j = 1:n_x
    
    if normalization == true
        F(:,:,j) = Vector2InputMatrix(Y(j,:), r, Y_F_MinMax);
    else
        F(:,:,j) = Vector2InputMatrix(Y(j,:), r);
    end
    
end

%% prediction of output matrix

Y = sim(Mdl_G, x);
Y = Y';     % transpose to have number of queried points x number of outputs

n_G = size(Y, 2);   % number of learned entries in G

% number of outputs is number of learned entries divided by r
n_o = n_G / r;  

G = zeros(n_o, r, n_x);

for j = 1:n_x
    
    if normalization == true
        G(:,:,j) = Vector2OutputMatrix(Y(j,:), r, Y_G_MinMax);
    else
        G(:,:,j) = Vector2OutputMatrix(Y(j,:), r);
    end
    
end

end % function