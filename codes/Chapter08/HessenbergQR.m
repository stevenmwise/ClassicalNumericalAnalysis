function [Q, R] = HessenbergQR( H )
% QR factorization of a square upper Hessenberg matrix by adjacent
% Givens rotations. The matrix may be singular after an eigenvalue shift.
  n = size(H,1);
  Q = eye(n);
  R = H;
  for k=1:n-1
    if R(k+1,k) == 0
      continue;
    end
    rows = k:k+1;
    x = R(rows,k);
    x = x/norm(x);
    G = [conj(x(1)), conj(x(2)); -x(2), x(1)];
    R(rows,k:n) = G*R(rows,k:n);
    R(k+1,k) = 0;
    Q(:,rows) = Q(:,rows)*G';
  end
end
