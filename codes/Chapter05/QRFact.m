function [Q, R, err] = QRFact( A, computeQ )
% The QR factorization using Householder reflectors.
%
% Input
%   A(1:m,1:n) : a rectangular matrix representing a collection 
%                of n column vectors of dimension m
%   computeQ : = 1, the matrix Q is computed
%              = 0, the matrix Q is not computed. The algorithm 
%                returns the identity
%
% Output
%   Q(1:m,1:m) : a unitary matrix if computeQ = 1, identity otherwise
%   R(1:m,1:n) : upper triangular, with A = QR when computeQ = 1
%   err : = 0, if the columns of A are numerically independent
%         = 1, if an error has occurred
  m = size(A,1);
  n = size(A,2);
  Q = eye(m,m);
  R = A;
  err = 0;
  if n>m
    err = 1;
    return;
  end
  for k=1:n
    x = R(k:m,k);
    nn = norm(x);
    if nn <= m*eps(norm(A(:,k)))
      err = 1;
      return;
    end
    % Choose a unit phase even when the first component vanishes.
    eta = 1;
    if x(1) ~= 0
      eta = x(1)/abs(x(1));
    end
    v = x;
    v(1) = x(1) + eta*nn;
    w = v/norm(v);
    R(k:m,k:n) = R(k:m,k:n) - 2*w*(w'*R(k:m,k:n));
    R(k+1:m,k) = 0;
    if computeQ > 0
      Q(k:m,:) = Q(k:m,:) - 2*w*(w'*Q(k:m,:));
    end
  end
  if computeQ > 0
    Q = Q';
  end
end
