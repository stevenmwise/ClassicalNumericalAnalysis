function [U, EigVecs, err] = QRIter( A, maxits )
% The QR iteration method to find eigenvalues.
%
% Input
%   A(1:n,1:n) : a square matrix
%   maxits : the maximal number of iterations
%
% Output
%  U(1:n,1:n) : a matrix unitarily similar to A
%  EigVecs(1:n,1:n) : unitary matrix with U = EigVecs'*A*EigVecs.
%                     Its columns approximate Schur vectors as U
%                     approaches triangular form.
%  err : = 0, if no error was encountered
%        = 1, if there was an error
  [U, EigVecs, err] = Hessenberg(A);
  if err == 1
    return;
  end
  for i=1:maxits
    [Q, R] = HessenbergQR( U );
    U = R*Q;
    EigVecs = EigVecs*Q;
  end
end
