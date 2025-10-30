function [Kred, Dred, Mred, Fred, Gred, V] = MT_smallestAbs(K, D, M, F, G, r)

% MT_SISO Modal Truncation

%--% Inputs: 
% K: stiffness matrix
% D: damping matrix
% M: mass matrix
% F: force vector
% G: output vector
% r: reduced size

%--% Outputs:
% Kred: reduced stiffness matrix
% Dred: reduced damping matrix
% Mred: reduced mass matrix
% fred: reduced load vector
% Gred: reduced output vector
% V: reduced basis

%% basis computation

% solve undamped eigenvalue problem
[V, ~] = eigs(K, M, r, 'smallestabs');

% orthogonalize basis
[V, ~] = qr(V,0);

%% apply projection

Mred = V' * M * V;
Dred = V' * D * V;
Kred = V' * K * V;
Fred = V' * F;
Gred = G * V;


end % function

