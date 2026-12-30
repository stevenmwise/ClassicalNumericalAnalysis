function [Q, R, err] = ModifiedGramSchmidt( A )
% The modified Gram-Schmidt orthogonalization process.
%
% Input
%   A(1:m,1:n) : a matrix representing a collection of n column 
%                vectors of dimension m
%
% Output
%   Q(1:m,1:n) : a collection of n orthonormal vectors of
%                dimension m
%   R(1:n,1:n) : an upper triangular square matrix such that 
%                A = QR
%   err : = 0, if the columns of A are numerically independent
%         = 1, if an error has occurred
  m = size(A,1);
  n = size(A,2);
  Q = zeros(m,n);
  R = zeros(n,n);
  err = 0;
  if n>m
    err = 1;
    return;
  end
  V = A;
  for i=1:n
    R(i,i) = norm( V(:,i) );
    % Test dependence relative to the original column.
    if R(i,i) <= m*eps(norm(A(:,i)))
      err = 1;
      return;
    end
    Q(:,i) = V(:,i)/R(i,i);
    for j = i+1:n
      R(i,j) = Q(:,i)'*V(:,j);
      V(:,j) = V(:,j) - R(i,j)*Q(:,i);
    end
  end
end
