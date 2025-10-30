function F = Vector2InputMatrix(Y, r, varargin)

% VECTOR2INPUTMATRIX resort the entries in Y to input matrix F

%--% Input
% Y: 1D-Vector with entries of F
% r: reduced size
% varargin
%   - Y_MinMax: matrix containing minimal (1st row) and maximal (2nd
%                 row)value in Y_F before normalization

%--% Output
% F: input matrix (r x number of inputs)

%% resort entries in Y to required structure

n_i = length(Y) / r;        % number of inputs

F = zeros(r, n_i);          

cnt = 1;            % counter to take entries from Y while iterating over F

for i = 1:n_i    % iterate over entries in F
    for j = 1:r
    
        if nargin > 2
            % revert normalization
            Y_MinMax = varargin{1};
            Y(cnt) = Y_MinMax(1,cnt) + Y(cnt) * (Y_MinMax(2,j) - Y_MinMax(1,j));
        end
            
        F(j,i) = Y(cnt);
        cnt = cnt + 1;
        
    end
end

