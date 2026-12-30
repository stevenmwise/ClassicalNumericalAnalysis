function [R, err] = CholeskyDecomposition( A )
% Cholesky factorization of the HPD matrix A:
%   A = R'*R
%
% Input:
%   A(1:n,1:n) : an HPD matrix
%
% Output:
%   R(1:n,1:n) : The upper triangular matrix satisfying A = R'*R
%   err : = 0 if the decomposition finished successfully
%         = 1 if an error occurred
  err = 0;
  n = size(A,1);
  R = zeros(n,n);
  for i=1:n
    for j=1:i-1
      sum = A(j,i);
      for k=1:j-1
        sum = sum - R(k,i)* conj( R(k,j) );
      end
      R(j,i) = sum/R(j,j);
    end
    sum = real(A(i,i));
    for k=1:i-1
      sum = sum - abs(R(k,i))^2;
    end
    if sum <= 0
      err = 1;
      return;
    end
    R(i,i) = sqrt( sum );
  end
end
