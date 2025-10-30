function A = Vector2symmMatrix(Y, varargin)

% VECTOR2SYMMMATRIX convert the entris in Y into the uppper triangle of a
% symmetric matrix (counterpart to symmMatrix2Vector)

%--% Input
% Y: Vector with entries of A
% varargin:
%   - Y_MinMax: matrix that contains the minimal (first row) and maximal
%   (second row) value of the entries in Y to scale back from unit interval
%   to the real values

%--% Output
% A: upper triangular matrix

%% initialize A

ntr = length(Y);      % number of learned entries (upper triangle)
n = -0.5 + sqrt(0.25 + 2 * ntr);        % inverted formula ntr = n*(n+1)/2

A = zeros(n,n);

%% make predictions

cnt = 1;
    
for i = 1:n             % iterate over columns in A
    for j = 1:i         % iterate over rows in A up to diagonal
        
        if nargin > 1
            % revert normalization
            Y_MinMax = varargin{1};
            Y(cnt) = Y_MinMax(1,cnt) + Y(cnt) * (Y_MinMax(2,cnt) - Y_MinMax(1,cnt));
        end
        
        A(j,i) = Y(cnt);   
  
        cnt = cnt + 1;
        
    end
end


