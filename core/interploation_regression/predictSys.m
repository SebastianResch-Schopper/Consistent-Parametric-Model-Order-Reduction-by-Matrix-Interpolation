function [K, D, M, F, G] = predictSys(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
    method, varargin)

% PREDICTSYS predict operators (or their Cholesky decopmposition or 
% their exponential maps) from the given models

% % Input
% x: queried parameter point (number of queried points x dimension of 
% parameter space)
% Mdl_K: model for entries in K
% Mdl_D: model for entries in D
% Mdl_M: model for entries in M
% Mdl_F: model for input matrix
% Mdl_G: model for output matrix
% method: interpolation/regression method
%   - 'PolyReg': polynomial regression
%   - 'RidgeReg': ridge regression
%   - 'Spline': cubic spline interpolation
%   - 'RBE': exact radial basis network
%   - 'RBF': Radial Basis Function
%   - 'Kriging': Kriging
%   - 'NN': Neural Network
%   - 'Rnet': regression neural network with one output only
%   - 'SparseGrid': Sparse grid interpolation
%   - 'RA': Rational Approximation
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

%% check for data for normalization
if nargin > 7
    
    normalize = true;
    
    Y_K_MinMax = varargin{1};
    Y_D_MinMax = varargin{2};
    Y_M_MinMax = varargin{3};
    Y_F_MinMax = varargin{4};
    Y_G_MinMax = varargin{5};
    
else
    normalize = false;
end

switch method
    
    %% Polynomial Regression
    case 'PolyReg'
        
        if normalize == true
            [K, D, M, F, G] = predictPolyReg(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictPolyReg(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'RidgeReg'
        
        if normalize == true
            [K, D, M, F, G] = predictRidgeReg(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictRidgeReg(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'Spline'
        
        if normalize == true
            [K, D, M, F, G] = predictSpline(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictSpline(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'RBE'
        
        % for RBE, x is dimension of parameter space times number of
        % queried points
        x = x';
        
        if normalize == true
            [K, D, M, F, G] = predictRBE(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictRBE(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'RBF'
        
        if normalize == true
            [K, D, M, F, G] = predictRBF(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictRBF(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'Kriging'
        
        if normalize == true
            [K, D, M, F, G] = predictKriging(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictKriging(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'NN'
        
        if normalize == true
            [K, D, M, F, G] = predictNN(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictNN(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'Rnet'
        
        if normalize == true
            [K, D, M, F, G] = predictRnet(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictRnet(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    %% Sparse Grid Interpolation
    case 'SparseGrid'
        
        if normalize == true
            [K, D, M, F, G] = predictSparseGrid(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictSparseGrid(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end
        
    case 'RA'
        
        if normalize == true
            [K, D, M, F, G] = predictRA(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, ...
                Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, Y_F_MinMax, Y_G_MinMax);
        else
            [K, D, M, F, G] = predictRA(x, Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G);
        end

end %switch

end %function