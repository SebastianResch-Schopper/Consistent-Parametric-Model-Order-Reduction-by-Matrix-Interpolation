function Y = symmMatrix2Vector(A)

% SYMMMATRIX2VECTOR resort the entries in the upper diagonal of A into a
% vector

%--% Input
% A: matrix of symmetric matrices, in each layer a symmetric matrix is
% stored

%--% Output
% Y: Vector with entries of A

%% resort entries in A to required structure

% entries in A are copied to Y in the following order:
% 1 - 2 - 4 - 7
%     |   |   |
%     3   5   8
%         |   |
%         6   9
%             |
%            10

numSamples = size(A, 3);
n = size(A, 1);             % size of matrices in A
ntr = n * (n + 1) / 2;      % number of entries in upper triangle

Y = zeros(numSamples, ntr);

for i = 1:numSamples    % iterate over samples
    
    cnt = 1;            % counter to fill Y while iterating over size of A

    for j = 1:n         % iterate over columns in A
        for k = 1:j     % iterate over rows in A up to diagonal
            
            Y(i, cnt) = A(k,j,i);
            cnt = cnt + 1;
            
        end
    end
    
end
