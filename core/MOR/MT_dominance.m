function [Kred, Dred, Mred, Fred, Gred, V] = MT_dominance(K, D, M, F, G, r)

% MT_SISO Modal Truncation with dominancy criterion for SISO systems
% implemented according to eq. (3.16) in dissertation
% "Efficient and robust interpolation-based model order reduction of
% vibro-acoustic problems" of Quirin Aumann

%--% Inputs: 
% K: stiffness matrix
% D: damping matrix
% M: mass matrix
% F: force vector
% G: output vector
% sampling: sampling frequencies

%--% Outputs:
% Kred: reduced stiffness matrix
% Dred: reduced damping matrix
% Mred: reduced mass matrix
% fred: reduced load vector
% Gred: reduced output vector
% V: reduced basis

%% solve undamped eigenvalue problem

% solve eigenvalue problem
[X, Lambda] = eig(full(K), full(M));

% number of computed eigenvectors
n = size(Lambda,2);

% mass-normalize eigenvectors
for i=1:size(X,2)
    X(:,i) = X(:,i) / sqrt(X(:,i)' * M * X(:,i));
end

%% compute generalized damping matrix

Xi = X' * D * X;

% get fraction of critical damping: Xi = diag(2*omega_i*xi_i) ...
% ... and compute damped eigenfrequencies ...
omega_d = zeros(n, 2);

% ... in this loop:
for i = 1:n
    
    xi = Xi(i,i) * 0.5 / sqrt(Lambda(i,i));
    omega = sqrt(Lambda(i,i));                  % undamped eigenfrequency
    
    omega_d(i, 1) = - omega * xi + omega * sqrt(xi - 1);
    omega_d(i, 2) = - omega * xi - omega * sqrt(xi - 1);
    
end

%% compute dominancy

dominancy = zeros(n, 1);

% iterate over all eigenvectors
for i = 1:n
    
    dominancy(i) = norm(G * X(:,i) * X(:,i)' * F, 2) / ...
        (real(omega_d(i,1)) * real(omega_d(i,2)));
    
end

% sort dominancy in descending order and store order
[~, indSort] = sort(dominancy, 'descend');

% basis are r most dominant vectors
V = X(:,indSort(1:r));

% orthogonalize basis
[V, ~] = qr(V,0);

%% apply projection

Mred = V' * M * V;
Dred = V' * D * V;
Kred = V' * K * V;
Fred = V' * F;
Gred = G * V;


end % function

