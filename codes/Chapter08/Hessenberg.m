function [M, Q, err] = Hessenberg(A)
% The following algorithm reduces the matrix A to Hessenberg 
% form
%
% M = Q'AQ
%
% Input
%   A(1:n,1:n) : a square matrix
%
% Output
%  M(1:n,1:n) : an upper Hessenberg matrix that is similar to A
%  Q(1:n,1:n) : the unitary matrix that realizes the 
%               transformation
%  err : = 0, if no error was encountered
%        = 1, if there was an error
  [m,n] = size(A);
  M = A;
  Q = eye(n);
  err = 0;
  if m ~= n
    err = 1;
    return;
  end
  for k=1:n-2
    x = M(k+1:n,k);
    nn = norm(x);
    if nn == 0
      continue;
    end
    eta = 1;
    if x(1) ~= 0
      eta = x(1)/abs(x(1));
    end
    v = x;
    v(1) = x(1) + eta*nn;
    v = v/norm(v);
    M(k+1:n,k:n) = M(k+1:n,k:n) - 2*v*(v'*M(k+1:n,k:n));
    M(k+2:n,k) = 0;
    M(:,k+1:n) = M(:,k+1:n) - 2*(M(:,k+1:n)*v)*v';
    Q(:,k+1:n) = Q(:,k+1:n) - 2*(Q(:,k+1:n)*v)*v';
  end
end
