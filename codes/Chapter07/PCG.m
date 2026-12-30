function [x, its, err] = PCG( A, x0, f, Binv, maxit, tol )
% The preconditioned conjugate gradient method to approximate 
% the solution to
%
%   Ax = f
%
% with A HPD.
%
% Input
%   A(1:n,1:n) : the system matrix
%   x0(1:n) : the initial guess 
%   f(1:n) : the right hand side vector
%   Binv(1:n,1:n) : the inverse of the HPD preconditioner
%   maxit : the maximal number of iterations
%   tol : relative tolerance in the Binv-norm of the residual
%
% Output
%   x(1:n) : the approximate solution to the linear system of 
%            equations
%   its : the number of completed updates
%   err : = 0, if the tolerance is reached within maxit updates
%         = 1, if the method breaks down or the tolerance is not reached
  err = 1;
  its = 0;
  x = x0;
  r = f - A*x;
  if norm(r) == 0
    err = 0;
    return;
  end
  z = Binv*r;
  p = z;
  rho = real(r'*z);
  if rho <= 0 || ~isfinite(rho)
    return;
  end
  initerror = sqrt(rho);
  for k=1:maxit
     Ap = A*p;
     denom = real(p'*Ap);
     if denom <= 0 || ~isfinite(denom)
       return;
     end
     theta = rho/denom;
     x = x + theta*p;
     its = k;
     r = r - theta*Ap;
     z = Binv*r;
     rho_new = real(r'*z);
     if rho_new <= 0 || ~isfinite(rho_new)
       if norm(r) == 0
         err = 0;
       end
       return;
     end
     if sqrt(rho_new)/initerror < tol
       err = 0;
       return;
     end
     nu = rho_new/rho;
     p = z + nu*p;
     rho = rho_new;
  end
end
