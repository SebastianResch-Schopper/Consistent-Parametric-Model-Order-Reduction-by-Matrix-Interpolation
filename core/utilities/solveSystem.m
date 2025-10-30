function y = solveSystem(K, D, M, F, G, omega, type, varargin)

% SOLVESYSTEM solve the equation system
%   (-omega^2 M + i omega D + K) u = F
%                                y = G u

%--% Input:
% K: stiffness matrices (or Cholesky decomposition or exponential map of
% it): one matrix per layer (in case of multiple parameters)
% D: damping matrices (or Cholesky decomposition or exponential map of
% it): one matrix per layer (in case of multiple parameters)
% M: mass matrices (or Cholesky decomposition or exponential map of
% it): one matrix per layer (in case of multiple parameters)
% F: input matrix (or exponential map of it), one matrix per layer
% G: output matrix (or exponential map of it), one matrix per layer
% omega: frequencies for which the equation of motion shall be solved
% type: form of the matrix
%   - full: fully populated matrix
%   - triu: upper triangle of symmetric matrix
%   - chol: Cholesky decomposition of SPD matrix
%   - exp: exponential map of matrices, in this case the reference is
%          required as additional argument!
% varargin: matrix square root of SPD reference matrices and reference 
% input/output matrix in case the given matrices are the exponential map

%% initializations

r = size(K, 1);                 % reduced size
n_p = size(K, 3);               % number of parameters
n_o = size(G, 1);               % number of outputs
u = zeros(r, length(omega));    % initialize displacement for one parameter
y = zeros(n_o, length(omega), n_p);     % initialize output

%% check if reference matrices for exponential map are given

if nargin > 7

    K_ref_sqrtm = varargin{1};
    D_ref_sqrtm = varargin{2};
    M_ref_sqrtm = varargin{3};
    F_ref = varargin{4};
    G_ref = varargin{5};
    
end

%% iterate over parameter points
for p = 1:n_p
    
    % switch types of input matrices
    switch type
       
        case 'full'
            % matrices do not need to be adjusted
            K_p = K(:,:,p);
            D_p = D(:,:,p);
            M_p = M(:,:,p);
            F_p = F(:,:,p);
            G_p = G(:,:,p);
            
        case 'triu'
            % upper triangle of the matrices is given
            K_p = K(:,:,p) + tril(K(:,:,p).', -1);  % tril(., -1) returns values below diagonal only
            D_p = D(:,:,p) + tril(D(:,:,p).', -1); 
            M_p = M(:,:,p) + tril(M(:,:,p).', -1);
            F_p = F(:,:,p);
            G_p = G(:,:,p);
            
        case 'chol'
            % Cholesky decomposition of matrices is given
            % we could probably use this information already to solve the
            % system more efficiently, but I did not manage to implement
            % this yet
            K_p = K(:,:,p)'*K(:,:,p);
            D_p = D(:,:,p)'*D(:,:,p);
            M_p = M(:,:,p)'*M(:,:,p);
            F_p = F(:,:,p);
            G_p = G(:,:,p);
            
        case 'exp'
            % given matrices are the upper triangle of the exponential
            % mapping of the real matrices

            K_p = K(:,:,p) + tril(K(:,:,p).', -1);  % tril(., -1) returns values below diagonal only
            D_p = D(:,:,p) + tril(D(:,:,p).', -1); 
            M_p = M(:,:,p) + tril(M(:,:,p).', -1);
            
            K_p = K_ref_sqrtm * expm(K_p) * K_ref_sqrtm;
            D_p = D_ref_sqrtm * expm(D_p) * D_ref_sqrtm;
            M_p = M_ref_sqrtm * expm(M_p) * M_ref_sqrtm;
            F_p = F_ref + F(:,:,p);
            G_p = G_ref + G(:,:,p);
                      
    end
    
%     f = waitbar(0, 'Solving System ...');
    
    parfor j = 1:length(omega)
        
        om = omega(j);
        u(:,j) = (K_p + 1i * om * D_p - om^2 * M_p) \ F_p;
        
%         waitbar(j/length(omega), f, 'Solving System ...')
        
    end
    
    y(:,:,p) = G_p * u;
    
%     close(f)
    
end

end % function



        



