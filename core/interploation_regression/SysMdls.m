function [Mdl_K, Mdl_D, Mdl_M, Mdl_F, Mdl_G, Y_K_MinMax, Y_D_MinMax, Y_M_MinMax, ...
    Y_F_MinMax, Y_G_MinMax] = SysMdls(X, K, D, M, F, G, method, options, normalize)

% SYSMDLS generate polynomial regression models for stiffness, damping,
% mass, input and output matrix (or any representation of them)

%--% Input:
% X: matrix of observations (will be adjusted to the required format in 
% the interpolation/regression method)
% K: matrix of stiffness matrices (or their Cholesky decomposition or their
% exponential map): in each layer, one matrix is stored
% D: matrix of damping matrices (or their Cholesky decomposition or their
% exponential map): in each layer, one matrix is stored
% M: matrix of mass matrices (or their Cholesky decomposition or their
% exponential map): in each layer, one matrix is stored
% F: matrix of input matrices (r x 1 x number of observations)
% G: matrix of output matrices (1 x r x number of observations)
% method: interpolation/regression method used to generate the model
%   - 'PolyReg'
%   - 'RidgeReg'
%   - 'Spline'
%   - 'RBE'
%   - 'RBF'
%   - 'Kriging'
%   - 'NN'
%   - 'SparseGrid'
%   - 'RA'
% options: additional input for the different interpolation/regression
% methods
%   - case 'PolyReg': order of the polynomial regression model
%   - case 'RidgeReg': '
%       - terms:  the orders of the polynomial terms (see variable model for x2fx)
%       - k: ridge regression parameter
%   - case 'Spline': none
%   - case 'RBE': spread of the radial basis function, if no value is
%   given, the average minimal distance between the data points X is used
%   - case 'RBF':
%       - rbf: function handle to radial basis kernel function
%       - eps: shape parameter of Radial Basis kernel function
%       - lob: lower bound for optimization of eps (optional)
%       - upb: upper bound for optimization of eps (optional)
%   - case 'Kriging':
%       - regr: function handdle to regression model (regpoly0, regpoly1 or regpoy2)
%       - corr: function handel to correlation model (correxp, correxpg,
%       corrgauss, corrlin, corrspherical or corrspline)
%       - theta0: correlation function parameter
%       - lob: lower bound for optimization of theta0
%       - upb: upper bound for optimization of theta0
%   - case 'NN':
%       - layers: layers of the neural network
%       - NNoptions: training options
%   - case 'Rnet'
%       - LayerSizes: vector of sizes of hidden layers
%   - case 'SparseGrid'
%       - level: level of the sparse grid
%   - case 'RA'
%       - p_max_p: Max. pol. order (numerator)
%       - q_trunc_p: truncation type (numerator)
%       - r_max_p: order of interaction (numerator)
%       - p_max_q: Max. pol. order (denominator)
%       - q_trunc_q: truncation type  (denominator)
%       - r_max_q: order of interaction (denominator)
% normalize: Boolean, whether to normalize the output or not

%--% Output:
% Mdl_K: model for the entries in the stiffness
% matrix (or its Cholesky decomposition or its exponential map)
% Mdl_D: model for the entries in the damping
% matrix (or its Cholesky decomposition or its exponential map)
% Mdl_M: model for the entries in the mass
% matrix (or its Cholesky decomposition or its exponential map)
% Mdl_F: model for the entries in the input
% matrix (or its exponential map)
% Mdl_G: model for the entries in the output
% matrix (or its exponential map)

%% reorder entries

Y_K = symmMatrix2Vector(K);
Y_D = symmMatrix2Vector(D);
Y_M = symmMatrix2Vector(M);
Y_F = InputMatrix2Vector(F);
Y_G = OutputMatrix2Vector(G);

Y_K_MinMax = zeros(2, size(Y_K, 2));
Y_D_MinMax = zeros(2, size(Y_D, 2));
Y_M_MinMax = zeros(2, size(Y_M, 2));
Y_F_MinMax = zeros(2, size(Y_F, 2));
Y_G_MinMax = zeros(2, size(Y_G, 2));

%% normalize

if normalize == true
    
    % stiffness matrix entries   
    for j = 1:size(Y_K,2)
        
        [~,indMin] = min(abs(Y_K(:,j)));
        [~,indMax] = max(abs(Y_K(:,j)));
        
        Y_K_MinMax(1,j) = Y_K(indMin,j);
        Y_K_MinMax(2,j) = Y_K(indMax,j);
              
        for i = 1:size(Y_K,1)
            
            if Y_K_MinMax(2,j) == Y_K_MinMax(1,j)
                % prevent dividing by zero
                Y_K(i,j) = 1;
            else
                Y_K(i,j) = (Y_K(i,j) - Y_K_MinMax(1,j)) / (Y_K_MinMax(2,j) - Y_K_MinMax(1,j));
            end
        end
    end
    
    % damping matrix entries
    for j = 1:size(Y_D,2)
        
        [~,indMin] = min(abs(Y_D(:,j)));
        [~,indMax] = max(abs(Y_D(:,j)));
        
        Y_D_MinMax(1,j) = Y_D(indMin,j);
        Y_D_MinMax(2,j) = Y_D(indMax,j);
              
        for i = 1:size(Y_D,1)
            
            if Y_D_MinMax(2,j) == Y_D_MinMax(1,j)
                % prevent dividing by zero
                Y_D(i,j) = 1;
            else
                Y_D(i,j) = (Y_D(i,j) - Y_D_MinMax(1,j)) / (Y_D_MinMax(2,j) - Y_D_MinMax(1,j));
            end
        end
    end
    
    % mass matrix entries
    for j = 1:size(Y_M,2)
        
        [~,indMin] = min(abs(Y_M(:,j)));
        [~,indMax] = max(abs(Y_M(:,j)));
        
        Y_M_MinMax(1,j) = Y_M(indMin,j);
        Y_M_MinMax(2,j) = Y_M(indMax,j);
              
        for i = 1:size(Y_M,1)
            
            if Y_M_MinMax(2,j) == Y_M_MinMax(1,j)
                % prevent dividing by zero
                Y_M(i,j) = 1;
            else
                Y_M(i,j) = (Y_M(i,j) - Y_M_MinMax(1,j)) / (Y_M_MinMax(2,j) - Y_M_MinMax(1,j));
            end
        end
    end
    
    % input matrix entries
    for j = 1:size(Y_F,2)
        
        [~,indMin] = min(abs(Y_F(:,j)));
        [~,indMax] = max(abs(Y_F(:,j)));
        
        Y_F_MinMax(1,j) = Y_F(indMin,j);
        Y_F_MinMax(2,j) = Y_F(indMax,j);
              
        for i = 1:size(Y_F,1)
            
            if Y_F_MinMax(2,j) == Y_F_MinMax(1,j)
                % prevent dividing by zero
                Y_F(i,j) = 1;
            else
                Y_F(i,j) = (Y_F(i,j) - Y_F_MinMax(1,j)) / (Y_F_MinMax(2,j) - Y_F_MinMax(1,j));
            end
        end
    end
    
    % output matrix entries
    for j = 1:size(Y_G,2)
        
        [~,indMin] = min(abs(Y_G(:,j)));
        [~,indMax] = max(abs(Y_G(:,j)));
        
        Y_G_MinMax(1,j) = Y_G(indMin,j);
        Y_G_MinMax(2,j) = Y_G(indMax,j);
              
        for i = 1:size(Y_G,1)
            
            if Y_G_MinMax(2,j) == Y_G_MinMax(1,j)
                % prevent dividing by zero
                Y_G(i,j) = 1;
            else
                Y_G(i,j) = (Y_G(i,j) - Y_G_MinMax(1,j)) / (Y_G_MinMax(2,j) - Y_G_MinMax(1,j));
            end
        end
    end
    
else
    
    Y_K_MinMax = [];
    Y_D_MinMax = [];
    Y_M_MinMax = [];
    Y_F_MinMax = [];
    Y_G_MinMax = [];
    
end

%% switch methods
switch method
    
    %% Polynomial regression model
    case 'PolyReg'
        
        order = options.order;
        
        % check if X has correct shape, should be number of samples x
        % number of input parameters
        
        numSamples = size(Y_K, 1);
        
        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end

        % initialize number of models (amount of entries to be learned)

        n_K = size(Y_K, 2);
        n_D = size(Y_D, 2);
        n_M = size(Y_M, 2);
        n_F = size(Y_F, 2);
        n_G = size(Y_G, 2);

        Mdl_K = cell(1, n_K);                 % create one model for each entry
        Mdl_D = cell(1, n_D);                 % create one model for each entry
        Mdl_M = cell(1, n_M);                 % create one model for each entry
        Mdl_F = cell(1, n_F);                 % create one model for each entry
        Mdl_G = cell(1, n_G);                 % create one model for each entry

        % fit polynomial regression models

        for i = 1:n_K

            Mdl_K{i} = polyfitn(X, Y_K(:,i), order);        % fit model
            Mdl_D{i} = polyfitn(X, Y_D(:,i), order);        % fit model
            Mdl_M{i} = polyfitn(X, Y_M(:,i), order);        % fit model

        end

        for i = 1:n_F

            Mdl_F{i} = polyfitn(X, Y_F(:,i), order);        % fit model

        end

        for i = 1:n_G

                Mdl_G{i} = polyfitn(X, Y_G(:,i), order);        % fit model

        end
        
    %% Ridge Regression
    case 'RidgeReg'
        
        % get the options of that method
        terms = options.terms;

        if isfield(options, 'lob')
            
            lob = options.lob;
            upb = options.upb;
            
        end
        
        % check if X has correct shape, should be number of input parameters x
        % number of samples
        
        numSamples = size(Y_K, 1);
        
        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end

        % find optimal value for eps in case lob and upb are given
        
        if isfield(options, 'lob')
                        
            % find optimal shape parameters: adapt bounds until shape
            % parameter does not lie on bounds anymore
            optKfound = false; optDfound = false; optMfound = false;
            optFfound = false; optGfound = false;
            
            upbK = upb;    lobK = lob;    upbD = upb;    lobD = lob;
            upbM = upb;    lobM = lob;    upbF = upb;    lobF = lob;
            upbG = upb;    lobG = lob;
            
            iterK = 1;  iterD = 1;  iterM = 1;  iterF = 1;  iterG = 1;
            
            while optKfound == false && iterK <= options.maxIter
            
                [kK,~] = fminbnd(@(k) CostK(X,Y_K,terms,k),lobK,upbK);
                
                if abs(kK - upbK) < 1e-10
                    upbK = upbK * 10;               % increase ten times
                elseif abs(kK - lobK) < 1e-10
                    lobK = lobK * 0.1;              % decrease ten times
                else
                    optKfound = true;               % optimum found
                end

                iterK = iterK + 1;
                
            end

            kK
            
            while optDfound == false && iterD <= options.maxIter
            
                [kD,~] = fminbnd(@(k) CostK(X,Y_D,terms,k),lobD,upbD);
                
                if abs(kD - upbD) < 1e-10
                    upbD = upbD * 10;               % increase ten times
                elseif abs(kD - lobD) < 1e-10
                    lobD = lobD * 0.1;              % decrease ten times
                else
                    optDfound = true;               % optimum found
                end
                
                iterD = iterD + 1;
                
            end

            kD
            
            while optMfound == false && iterM <= options.maxIter
            
                [kM,~] = fminbnd(@(k) CostK(X,Y_M,terms,k),lobM,upbM);
                
                if abs(kM - upbM) < 1e-10
                    upbM = upbM * 10;               % increase ten times
                elseif abs(kM - lobM) < 1e-10
                    lobM = lobM * 0.1;              % decrease ten times
                else
                    optMfound = true;               % optimum found
                end
                
                iterM = iterM + 1;
                
            end

            kM
             
            while optFfound == false && iterF <= options.maxIter
            
                [kF,~] = fminbnd(@(k) CostK(X,Y_F,terms,k),lobF,upbF);
                
                if abs(kF - upbF) < 1e-10
                    upbF = upbF * 10;               % increase ten times
                elseif abs(kF - lobF) < 1e-10
                    lobF = lobF * 0.1;              % decrease ten times
                else
                    optFfound = true;               % optimum found
                end
                
                iterF = iterF + 1;
                
            end
            
            kF

            while optGfound == false && iterG <= options.maxIter
            
                [kG,~] = fminbnd(@(k) CostK(X,Y_G,terms,k),lobG,upbG);
                
                if abs(kG - upbG) < 1e-10
                    upbG = upbG * 10;               % increase ten times
                elseif abs(kG - lobG) < 1e-10
                    lobG = lobG * 0.1;              % decrease ten times
                else
                    optGfound = true;               % optimum found
                end
                
                iterG = iterG + 1;
                
            end

            kG
            
        else
            
            % if not optimized, take given value
            kK = options.k;     kD = options.k;     kM = options.k;
            kF = options.k;     kG = options.k;

        end
        
        % fit models
        Mdl_K = ridgeRegression(X, Y_K, terms, kK);
        Mdl_D = ridgeRegression(X, Y_D, terms, kD);
        Mdl_M = ridgeRegression(X, Y_M, terms, kM); 
        Mdl_F = ridgeRegression(X, Y_F, terms, kF); 
        Mdl_G = ridgeRegression(X, Y_G, terms, kG);        
        
    %% Exact Radial Basis Network --> Standard Radial Basis Function    
    case 'RBE'
        
        % check if X has correct shape, should be number of input parameters x
        % number of samples
        
        numSamples = size(Y_K, 1);
        
        if size(X, 1) == numSamples && size(X, 2) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end
        
        % check if spread is given
        if isfield(options, 'spread')
            
            spread = options.spread;
            
        else    % compute average minimal distance between sample points
            
            Distances = dist(X);
            
            % storage for minimal distance for each sample point
            minDist = zeros(1, size(Distances, 1));
            
            for i = 1:length(minDist)
                
                
                distances = Distances(:,i); % all distances of one sample point
                minDist(i) = min(distances(distances > 0));
                
            end
            
            spread = mean(minDist);
            
        end
        
        % fit models (can take high-dimensional output, so only one model
        % per system matrix is returned)
        
        Mdl_K = newrbe(X, Y_K', spread);    % output rows & cols corr. to X
        Mdl_D = newrbe(X, Y_D', spread);
        Mdl_M = newrbe(X, Y_M', spread);
        Mdl_F = newrbe(X, Y_F', spread);
        Mdl_G = newrbe(X, Y_G', spread);
        
    %% Cubic Spline Interpolation 
    case 'Spline'
        
        % shape of X is irrelevant since cubic spline interpolation works
        % for one input parameter only
        
        % fit models (can take high-dimensional output, so only one model
        % per system matrix is returned)
        
        Mdl_K = spline(X, Y_K');    % last index of Y must have the 
        Mdl_D = spline(X, Y_D');    % same length as X, so Y has to
        Mdl_M = spline(X, Y_M');    % be transposed
        Mdl_F = spline(X, Y_F');
        Mdl_G = spline(X, Y_G');
        
    %% Radial Basis Function
    
    case 'RBF'
        
        rbf = options.rbf;
        eps = options.eps;
        
        if isfield(options, 'lob')
            
            lob = options.lob;
            upb = options.upb;
            
        end
        
        % check if X has correct shape, should be number of samples x
        % number of input parameters
        
        numSamples = size(Y_K, 1);
        
        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end
        
        % find optimal value for eps in case lob and upb are given
        
        if isfield(options, 'lob')
            
            % compute distances between training samples
            DM = ipdm(X);
            
            % find optimal shape parameters: adapt bounds until shape
            % parameter does not lie on bounds anymore
            optKfound = false; optDfound = false; optMfound = false;
            optFfound = false; optGfound = false;
            
            upbK = upb;    lobK = lob;    upbD = upb;    lobD = lob;
            upbM = upb;    lobM = lob;    upbF = upb;    lobF = lob;
            upbG = upb;    lobG = lob;
            
            iterK = 1;  iterD = 1;  iterM = 1;  iterF = 1;  iterG = 1;
            
            while optKfound == false && iterK <= options.maxIter
            
                [eps_K,~] = fminbnd(@(eps) CostEps(DM,Y_K,rbf,eps),lobK,upbK);
                
                if abs(eps_K - upbK) < 1e-10
                    upbK = upbK * 10;               % increase ten times
                elseif abs(eps_K - lobK) < 1e-10
                    lobK = lobK * 0.1;              % decrease ten times
                else
                    optKfound = true;               % optimum found
                end
                
                iterK = iterK + 1;
                
            end
            
            while optDfound == false && iterD <= options.maxIter
            
                [eps_D,~] = fminbnd(@(eps) CostEps(DM,Y_D,rbf,eps),lobD,upbD);
                
                if abs(eps_D - upbD) < 1e-10
                    upbD = upbD * 10;               % increase ten times
                elseif abs(eps_D - lobD) < 1e-10
                    lobD = lobD * 0.1;              % decrease ten times
                else
                    optDfound = true;               % optimum found
                end
                
                iterD = iterD + 1;
                
            end
            
            while optMfound == false && iterM <= options.maxIter
            
                [eps_M,~] = fminbnd(@(eps) CostEps(DM,Y_M,rbf,eps),lobM,upbM);
                
                if abs(eps_M - upbM) < 1e-10
                    upbM = upbM * 10;               % increase ten times
                elseif abs(eps_M - lobM) < 1e-10
                    lobM = lobM * 0.1;              % decrease ten times
                else
                    optMfound = true;               % optimum found
                end
                
                iterM = iterM + 1;
                
            end
             
            while optFfound == false && iterF <= options.maxIter
            
                [eps_F,~] = fminbnd(@(eps) CostEps(DM,Y_F,rbf,eps),lobF,upbF);
                
                if abs(eps_F - upbF) < 1e-10
                    upbF = upbF * 10;               % increase ten times
                elseif abs(eps_F - lobF) < 1e-10
                    lobF = lobF * 0.1;              % decrease ten times
                else
                    optFfound = true;               % optimum found
                end
                
                iterF = iterF + 1;
                
            end
            
            while optGfound == false && iterG <= options.maxIter
            
                [eps_G,~] = fminbnd(@(eps) CostEps(DM,Y_G,rbf,eps),lobG,upbG);
                
                if abs(eps_G - upbG) < 1e-10
                    upbG = upbG * 10;               % increase ten times
                elseif abs(eps_G - lobG) < 1e-10
                    lobG = lobG * 0.1;              % decrease ten times
                else
                    optGfound = true;               % optimum found
                end
                
                iterG = iterG + 1;
                
            end

        else
            
            % if not optimized, take given value
            eps_K = eps;    eps_D = eps;    eps_M = eps;
            eps_F = eps;    eps_G = eps;
            
        end
        
        % fit RBF model (can handle multidimensional output -> only one
        % model)
        Mdl_K = RBFfit(X,Y_K,rbf,eps_K);
        Mdl_D = RBFfit(X,Y_D,rbf,eps_D);
        Mdl_M = RBFfit(X,Y_M,rbf,eps_M);
        Mdl_F = RBFfit(X,Y_F,rbf,eps_F);
        Mdl_G = RBFfit(X,Y_G,rbf,eps_G);

    %% Kriging
    case 'Kriging'
        
        regr = options.regr;
        corr = options.corr;
        theta0 = options.theta0;
        
        if isfield(options, 'lob')
            
            lob = options.lob;
            upb = options.upb;
            
        end
        
        % check if X has correct shape, should be number of samples x
        % number of input parameters
        
        numSamples = size(Y_K, 1);
        
        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end

        % fit Kriging models (can take high-dimensional output, so only one 
        % model per system matrix is returned)
        
        if isfield(options, 'lob')
            
            dimension = length(lob);
            
            % find optimal hyperparameters: adapt bounds until hyper
            % parameter does not lie on bounds anymore
            optKfound = zeros(1, dimension); optDfound = zeros(1, dimension);
            optMfound = zeros(1, dimension); optFfound = zeros(1, dimension); 
            optGfound = zeros(1, dimension);
            
            upbK = upb;    lobK = lob;    upbD = upb;    lobD = lob;
            upbM = upb;    lobM = lob;    upbF = upb;    lobF = lob;
            upbG = upb;    lobG = lob;
            
            iterK = 1;  iterD = 1;  iterM = 1;  iterF = 1;  iterG = 1;
            
            while any(optKfound == 0) && iterK <= options.maxIter
            
                [Mdl_K, ~] = dacefit(X, Y_K, regr, corr, theta0, lob, upb);
                
                for dim = 1:length(Mdl_K.theta)  % theta can be a vector    
                    if abs(Mdl_K.theta(dim) - upbK(dim)) < 1e-10
                        upbK(dim) = upbK(dim) * 10;               % increase ten times
                    elseif abs(Mdl_K.theta(dim) - lobK(dim)) < 1e-10
                        lobK(dim) = lobK(dim) * 0.1;              % decrease ten times
                    else
                        optKfound(dim) = 1;               % optimum found
                    end
                end
                
                iterK = iterK + 1;
                
            end
            
            while any(optDfound == 0) && iterD <= options.maxIter
            
                [Mdl_D, ~] = dacefit(X, Y_D, regr, corr, theta0, lob, upb);
                
                for dim = 1:length(Mdl_D.theta)  % theta can be a vector    
                    if abs(Mdl_D.theta(dim) - upbD(dim)) < 1e-10
                        upbD(dim) = upbD(dim) * 10;               % increase ten times
                    elseif abs(Mdl_D.theta(dim) - lobD(dim)) < 1e-10
                        lobD(dim) = lobD(dim) * 0.1;              % decrease ten times
                    else
                        optDfound(dim) = 1;               % optimum found
                    end
                end
                
                iterD = iterD + 1;
                
            end
            
            while any(optMfound == 0) && iterM <= options.maxIter
            
                [Mdl_M, ~] = dacefit(X, Y_M, regr, corr, theta0, lob, upb);
                
                for dim = 1:length(Mdl_M.theta)  % theta can be a vector    
                    if abs(Mdl_M.theta(dim) - upbM(dim)) < 1e-10
                        upbM(dim) = upbM(dim) * 10;               % increase ten times
                    elseif abs(Mdl_M.theta(dim) - lobM(dim)) < 1e-10
                        lobM(dim) = lobM(dim) * 0.1;              % decrease ten times
                    else
                        optMfound(dim) = 1;               % optimum found
                    end
                end
                
                iterM = iterM + 1;
                
            end
            
            while any(optFfound == 0) && iterF <= options.maxIter
            
                [Mdl_F, ~] = dacefit(X, Y_F, regr, corr, theta0, lob, upb);
                
                for dim = 1:length(Mdl_F.theta)  % theta can be a vector    
                    if abs(Mdl_F.theta(dim) - upbF(dim)) < 1e-10
                        upbF(dim) = upbF(dim) * 10;               % increase ten times
                    elseif abs(Mdl_F.theta(dim) - lobF(dim)) < 1e-10
                        lobF(dim) = lobF(dim) * 0.1;              % decrease ten times
                    else
                        optFfound(dim) = 1;               % optimum found
                    end
                end
                
                iterF = iterF + 1;
                
            end
            
            while any(optGfound == 0) && iterG <= options.maxIter
            
                [Mdl_G, ~] = dacefit(X, Y_G, regr, corr, theta0, lob, upb);
                
                for dim = 1:length(Mdl_G.theta)  % theta can be a vector    
                    if abs(Mdl_G.theta(dim) - upbG(dim)) < 1e-10
                        upbG(dim) = upbG(dim) * 10;               % increase ten times
                    elseif abs(Mdl_G.theta(dim) - lobG(dim)) < 1e-10
                        lobG(dim) = lobG(dim) * 0.1;              % decrease ten times
                    else
                        optGfound(dim) = 1;               % optimum found
                    end
                end
                
                iterG = iterG + 1;
                
            end
            
        else
            
            [Mdl_K, ~] = dacefit(X, Y_K, regr, corr, theta0);    
            [Mdl_D, ~] = dacefit(X, Y_D, regr, corr, theta0);
            [Mdl_M, ~] = dacefit(X, Y_M, regr, corr, theta0);
            [Mdl_F, ~] = dacefit(X, Y_F, regr, corr, theta0);
            [Mdl_G, ~] = dacefit(X, Y_G, regr, corr, theta0);
            
        end
        
    %% Neural Networks    
    case 'NN'
        
        % get additional arguments
        layers = options.layers;
        opts = options.NNoptions;
        
        % check if X has correct shape, should be number of samples x
        % number of input parameters
        
        numSamples = size(Y_K, 1);
        
        % determine size of the output layer
        n_K = size(Y_K, 2);
        n_F = size(Y_F, 2);
        n_G = size(Y_G, 2);
        
        layersK = [layers; fullyConnectedLayer(n_K); regressionLayer];
        layersF = [layers; fullyConnectedLayer(n_F); regressionLayer];
        layersG = [layers; fullyConnectedLayer(n_G); regressionLayer];

        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end
        
        % fit Neural Network models (can take high-dimensional output, so only one 
        % model per system matrix is returned)
        
        Mdl_K = trainNetwork(X, Y_K, layersK, opts);
        Mdl_D = trainNetwork(X, Y_D, layersK, opts);
        Mdl_M = trainNetwork(X, Y_M, layersK, opts);
        Mdl_F = trainNetwork(X, Y_F, layersF, opts);
        Mdl_G = trainNetwork(X, Y_G, layersG, opts);
        
    case 'Rnet'
        
        LayerSizes = options.LayerSizes;
        
        % check if X has correct shape, should be number of samples x
        % number of input parameters
        
        numSamples = size(Y_K, 1);
        
        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end

        % initialize number of models (amount of entries to be learned)

        n_K = size(Y_K, 2);
        n_D = size(Y_D, 2);
        n_M = size(Y_M, 2);
        n_F = size(Y_F, 2);
        n_G = size(Y_G, 2);

        Mdl_K = cell(1, n_K);                 % create one model for each entry
        Mdl_D = cell(1, n_D);                 % create one model for each entry
        Mdl_M = cell(1, n_M);                 % create one model for each entry
        Mdl_F = cell(1, n_F);                 % create one model for each entry
        Mdl_G = cell(1, n_G);                 % create one model for each entry

        % fit polynomial regression models

        for i = 1:n_K

            Mdl_K{i} = fitrnet(X, Y_K(:,i), 'LayerSizes', LayerSizes);        % fit model
            Mdl_D{i} = fitrnet(X, Y_D(:,i), 'LayerSizes', LayerSizes);        % fit model
            Mdl_M{i} = fitrnet(X, Y_M(:,i), 'LayerSizes', LayerSizes);        % fit model

        end

        for i = 1:n_F

            Mdl_F{i} = fitrnet(X, Y_F(:,i), 'LayerSizes', LayerSizes);        % fit model

        end

        for i = 1:n_G

            Mdl_G{i} = fitrnet(X, Y_G(:,i), 'LayerSizes', LayerSizes);        % fit model

        end
        
    %% Sparse Grid Interpolation
    case 'SparseGrid'
                
        % check if X has correct shape, should be number of samples x
        % number of input parameters
        
        numSamples = size(Y_K, 1);
        
        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end

        % get number of outputs (entries to be learned)
        n_K = size(Y_K, 2);
        n_F = size(Y_F, 2);
        n_G = size(Y_G, 2);
        
        % set options for sparse grid
        opts = spset('NumberOfOutputs', n_K, 'MinDepth', options.level, ...
            'MaxDepth', options.level, 'DimensionAdaptive', 'off', ...
            'FunctionArgType', 'vector');
                      
        % objective function to be evaluated by spvals
        getOutputK = @(x) findData(x, X, Y_K);
        
        % sparse grid interpolant for stiffness matrix
        Mdl_K = spvals(getOutputK, size(X,2), [], opts);
        
        % objective function to be evaluated by spvals
        getOutputD = @(x) findData(x, X, Y_D);
        
        % sparse grid interpolant for damping matrix
        Mdl_D = spvals(getOutputD, size(X,2), [], opts);
        
        % objective function to be evaluated by spvals
        getOutputM = @(x) findData(x, X, Y_M);
        
        % sparse grid interpolant for mass matrix
        Mdl_M = spvals(getOutputM, size(X,2), [], opts);
        
        % set options for sparse grid
        opts = spset('NumberOfOutputs', n_F, 'MinDepth', options.level, ...
            'MaxDepth', options.level, 'DimensionAdaptive', 'off', ...
            'FunctionArgType', 'vector');
                      
        % objective function to be evaluated by spvals
        getOutputF = @(x) findData(x, X, Y_F);
        
        % sparse grid interpolant for input matrix
        Mdl_F = spvals(getOutputF, size(X,2), [], opts);
        
        % set options for sparse grid
        opts = spset('NumberOfOutputs', n_G, 'MinDepth', options.level, ...
            'MaxDepth', options.level, 'DimensionAdaptive', 'off', ...
            'FunctionArgType', 'vector');
                      
        % objective function to be evaluated by spvals
        getOutputG = @(x) findData(x, X, Y_G);
        
        % sparse grid interpolant for output matrix
        Mdl_G = spvals(getOutputG, size(X,2), [], opts);
        
    %% Rational Approximation
    case 'RA'
        
        % get values stored in options
        p_max_p = options.p_max_p;
        p_max_q = options.p_max_q;
        q_trunc_p = options.q_trunc_p;
        q_trunc_q = options.q_trunc_q;
        r_max_p = options.r_max_p;
        r_max_q = options.r_max_q;
        
        % check if X has correct shape, should be number of samples x
        % number of input parameters
        
        numSamples = size(Y_K, 1);
        
        if size(X, 2) == numSamples && size(X, 1) ~= numSamples
            
            X = X';
            
        elseif size(X, 1) == numSamples && size(X, 2) == numSamples
            
            warning('SysMdls: X has same number of columns and rows, make sure that the definition of rows and columns is correct')
            
        end
        
        % get dimension of parameter space
        dim = size(X,2);

        % initialize number of models (amount of entries to be learned)

        n_K = size(Y_K, 2);
        n_D = size(Y_D, 2);
        n_M = size(Y_M, 2);
        n_F = size(Y_F, 2);
        n_G = size(Y_G, 2);

        Mdl_K = cell(1, n_K);                 % create one model for each entry
        Mdl_D = cell(1, n_D);                 % create one model for each entry
        Mdl_M = cell(1, n_M);                 % create one model for each entry
        Mdl_F = cell(1, n_F);                 % create one model for each entry
        Mdl_G = cell(1, n_G);                 % create one model for each entry

        % generate and fit rational approximation models

        for i = 1:n_K
            
            Mdl_K{i} = rationalApproximation(dim, p_max_p, p_max_q, 'qTruncP', q_trunc_p,...
                'qTruncQ', q_trunc_q, 'rMaxP', r_max_p, 'rMaxQ', r_max_q);
            Mdl_D{i} = rationalApproximation(dim, p_max_p, p_max_q, 'qTruncP', q_trunc_p,...
                'qTruncQ', q_trunc_q, 'rMaxP', r_max_p, 'rMaxQ', r_max_q);
            Mdl_M{i} = rationalApproximation(dim, p_max_p, p_max_q, 'qTruncP', q_trunc_p,...
                'qTruncQ', q_trunc_q, 'rMaxP', r_max_p, 'rMaxQ', r_max_q);

            Mdl_K{i}.train(X, Y_K(:,i),'trainingMethod','linLeastSquares'); % fit model
            Mdl_D{i}.train(X, Y_D(:,i),'trainingMethod','linLeastSquares'); % fit model
            Mdl_M{i}.train(X, Y_M(:,i),'trainingMethod','linLeastSquares'); % fit model

        end

        for i = 1:n_F

            Mdl_F{i} = rationalApproximation(dim, p_max_p, p_max_q, 'qTruncP', q_trunc_p,...
                'qTruncQ', q_trunc_q, 'rMaxP', r_max_p, 'rMaxQ', r_max_q);

            Mdl_F{i}.train(X, Y_F(:,i),'trainingMethod','linLeastSquares'); % fit model

        end

        for i = 1:n_G

            Mdl_G{i} = rationalApproximation(dim, p_max_p, p_max_q, 'qTruncP', q_trunc_p,...
                'qTruncQ', q_trunc_q, 'rMaxP', r_max_p, 'rMaxQ', r_max_q);

            Mdl_G{i}.train(X, Y_F(:,i),'trainingMethod','linLeastSquares'); % fit model

        end

end % switch

end % function

