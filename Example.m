% example for running the adaptive sampling and clustering
% algorithm
%
% refers to the example in section 5.1 of
% Resch-Schopper, Sebastian, Romain Rumpler, and Gerhard Müller. 
% "Inconsistency Removal of Reduced Bases in Parametric Model Order 
% Reduction by Matrix Interpolation using Adaptive Sampling and Clustering." 
% arXiv preprint arXiv:2408.10868 (2024).
%
% https://arxiv.org/abs/2408.10868

addpath(genpath('core'))

%% Initial samples

% Definition of the bounds of the parameter space: 2 cm - 5 cm
Bounds = [0.02; 0.05];

% As initial samples, the bounds of the parameter space are used
S = [0.02; 0.05];

% transform to unit space for the sampling
S_unit = transformToUnitSpace(S, Bounds);

% get the number of samples
numSamples = size(S, 1);

% define the reduced size
r = 16;

% initialize reduced matrices
Kr = cell(1, numSamples);   Dr = cell(1, numSamples);   Mr = cell(1, numSamples);
Fr = cell(1, numSamples);   Gr = cell(1, numSamples);   V = cell(1, numSamples);

for i = 1:numSamples

    % obtain full-order model
    [K, D, M, F, G] = TimoshenkoBeamTiltedLoad(S(i,:));

    % compute reduced model
    [Kr{i}, Dr{i}, Mr{i}, Fr{i}, Gr{i}, V{i}] = MT_dominance(K, D, M, F, G, r);

end

%% perform adaptive sampling and clustering

% define values for hyperparameters
theta_lT = 10;  theta_uT = 85;
d_lT = 0.1;     d_uT = 0.2;
d_C = 0.3;      d_N = 0;
minAmt = 4;     % minimum amount of samples each cluster should have
visualize = false;  % visualize the steps of the adaptive sampling, only 
                    % implemented for 2D and 3D parameter spaces so far
iterationsFindBorders = 100;     % number of times the algorithm to find the 
                                % borders is allowed to be called

% store hyperparameter values in a structure
options = struct('theta_lT', theta_lT, 'theta_uT', theta_uT, 'd_lT', d_lT, ...
    'd_uT', d_uT, 'd_C', d_C, 'd_N', d_N, 'minAmt', minAmt, 'visualize', ...
    visualize, 'iterationsFindBorders', iterationsFindBorders);

% function handle to full-order model
modelFun = @TimoshenkoBeamTiltedLoad;

% MOR method used
MORmethod = 'MT_dominance';

% perform adaptive sampling and clustering
[K, D, M, F, G, S, S_unit_classes, classificationModel] = ...
    AdaptiveSamplingClustering(Kr, Dr, Mr, Fr, Gr, V, S, ...
    Bounds, modelFun, MORmethod, options);


%% perform matrix interpolation
               
% get number of classes
numClasses = length(K);

% initialize models for matrix entries
Mdl_K = cell(1,numClasses); Mdl_D = cell(1,numClasses);
Mdl_M = cell(1,numClasses); Mdl_F = cell(1,numClasses);
Mdl_G = cell(1,numClasses); 

% initialize values for normalization of entries
Y_K_MinMax = cell(1,numClasses); Y_D_MinMax = cell(1,numClasses);
Y_M_MinMax = cell(1,numClasses); Y_F_MinMax = cell(1,numClasses);
Y_G_MinMax = cell(1,numClasses);

for cl = 1:numClasses
    
    % build interpolation/regression models
    [Mdl_K{cl}, Mdl_D{cl}, Mdl_M{cl}, Mdl_F{cl}, Mdl_G{cl}, ...
        Y_K_MinMax{cl}, Y_D_MinMax{cl}, Y_M_MinMax{cl}, ...
        Y_F_MinMax{cl}, Y_G_MinMax{cl}] = SysMdls(S_unit_classes{cl}, K{cl}, ...
        D{cl}, M{cl}, F{cl}, G{cl}, 'Spline', [], true);
    
end
  
%% predict system matrices and solve the system

% frequency range of interest in rad/s
omega = linspace(1*2*pi, 1000*2*pi, 1000);

% define test points in the normalized parameter space
S_Te = linspace(0, 1, 101)';

% initialize storage for result
yred = zeros(size(S_Te, 1), length(omega));

% loop over samples
for p = 1:size(S_Te, 1)
                                    
    % find class the requested point belongs to
    class = predict(classificationModel, S_Te(p, :));
    
    % predict using the corresponding model
    [Kp, Dp, Mp, Fp, Gp] = predictSys(S_Te(p, :), Mdl_K{class}, ...
        Mdl_D{class}, Mdl_M{class}, Mdl_F{class}, Mdl_G{class}, 'Spline', ...
        Y_K_MinMax{class}, Y_D_MinMax{class}, Y_M_MinMax{class}, ...
        Y_F_MinMax{class}, Y_G_MinMax{class});

    % solve predicted system
    yred(p,:) = solveSystem(Kp, Dp, Mp, Fp, Gp, omega, 'triu');

end
        

