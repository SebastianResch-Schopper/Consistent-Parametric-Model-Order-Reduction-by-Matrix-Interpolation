function G = Vector2OutputMatrix(Y, r, varargin)

% VECTOR2INPUTMATRIX resort the entries in Y to input matrix G

%--% Input
% Y: 1D-Vector with entries of G
% r: reduced size
% varargin
%   - Y_MinMax: matrix containing minimal (1st row) and maximal (2nd
%                 row)value in Y_G before normalization

%--% Output
% G: output matrix (number of outputs x r)

%% resort entries in Y to required structure

n_o = length(Y) / r;        % number of outputs

G = zeros(n_o, r);          

cnt = 1;            % counter to take entries from Y while iterating over G

for i = 1:n_o    % iterate over entries in G
    for j = 1:r
    
        if nargin > 2
            % revert normalization
            Y_MinMax = varargin{1};
            Y(cnt) = Y_MinMax(1,cnt) + Y(cnt) * (Y_MinMax(2,j) - Y_MinMax(1,j));
        end
        
        G(i,j) = Y(cnt);
        cnt = cnt + 1;
        
    end
end

