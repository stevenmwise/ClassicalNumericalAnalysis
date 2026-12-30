function [Q, err] = ClassicalGramSchmidt( W )
% The classical Gram-Schmidt orthogonalization process.
%
% Input
%   W(1:n,1:k) : a matrix representing a collection of k column 
%                vectors of dimension n
%
% Output
%   Q(1:n,1:k) : a collection of k orthonormal vectors of 
%                dimension n
%   err : = 0, if the columns of W are numerically independent
%         = 1, if an error has occurred
%
% WARNING: DO NOT USE THIS CODE!!
% The classical Gram-Schmidt process is numerically unstable
  n = size(W,1);
  k = size(W,2);
  Q = zeros(n,k);
  err = 0;
  if k > n
    err = 1;
    return;
  end
  for m=1:k
    r = W(:,m);
    for j = 1:m-1
      r = r - (Q(:,j)'*W(:,m))*Q(:,j);
    end
    norm_q = norm(r);
    % Test dependence relative to the original column, not its residual.
    if norm_q <= n*eps(norm(W(:,m)))
      err = 1;
      return;
    end
    Q(:,m) = r/norm_q;
  end
end
