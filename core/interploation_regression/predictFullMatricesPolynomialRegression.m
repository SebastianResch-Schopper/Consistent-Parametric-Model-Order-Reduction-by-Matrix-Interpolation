function FOM = predictFullMatricesPolynomialRegression(s, Kmodel, Dmodel, Mmodel, Fmodel, Gmodel, indicesK, indicesD, indicesM, indicesF, indicesG, nDOFs)

%--% Input
% s: queried parameter point (in unit space)
% K-Gmodel: polynomial regression model of the entries of the full
% operators
% indicesK-G: indices of the entries in the sparse matrix
% nDOFs: number of DOFs

%% Stiffness matrix K:

% compute the row and column indices of the sparse entries
row = mod(indicesK, nDOFs);
col = ceil(indicesK./nDOFs);

% adjust 0 row indices
row0 = find(row == 0);
row(row0) = nDOFs * ones(length(row0), 1);

% predict entries
entries = ridgeRegressionPrediction(s, Kmodel);

% set up sparse matrix
K = sparse(row, col, entries, nDOFs, nDOFs);

% make sure K is symmetric 
K = 0.5 * (K + K');

%% Damping Matrix D:

% compute the row and column indices of the sparse entries
row = mod(indicesD, nDOFs);
col = ceil(indicesD./nDOFs);

% adjust 0 row indices
row0 = find(row == 0);
row(row0) = nDOFs * ones(length(row0), 1);

% predict entries
entries = ridgeRegressionPrediction(s, Dmodel);

% set up sparse matrix
D = sparse(row, col, entries, nDOFs, nDOFs);

% make sure D is symmetric 
D = 0.5 * (D + D');

%% Mass Matrix M:

% compute the row and column indices of the sparse entries
row = mod(indicesM, nDOFs);
col = ceil(indicesM./nDOFs);

% adjust 0 row indices
row0 = find(row == 0);
row(row0) = nDOFs * ones(length(row0), 1);

% predict entries
entries = ridgeRegressionPrediction(s, Mmodel);

% set up sparse matrix
M = sparse(row, col, entries, nDOFs, nDOFs);

% make sure K is symmetric 
M = 0.5 * (M + M');

%% Force Vector F:

% compute the row and column indices of the sparse entries
row = mod(indicesF, nDOFs);
col = ones(length(row), 1);

% adjust 0 row indices
row0 = find(row == 0);
row(row0) = nDOFs * ones(length(row0), 1);

% predict entries
entries = ridgeRegressionPrediction(s, Fmodel);

% set up sparse matrix
F = sparse(row, col, entries, nDOFs, 1);

%% Output Vector G:

% compute the row and column indices of the sparse entries
col = mod(indicesG, nDOFs);
row = ones(length(col), 1);

% adjust 0 row indices
col0 = find(col == 0);
col(col0) = nDOFs * ones(length(col0), 1);

% predict entries
entries = ridgeRegressionPrediction(s, Gmodel);

% set up sparse matrix
G = sparse(row, col, entries, 1, nDOFs);

%% store FOM as structure

FOM = struct('K', K, 'D', D, 'M', M, 'F', F, 'G', G);



