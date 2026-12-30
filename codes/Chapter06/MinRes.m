function [x, its, err] = MinRes( A, x0, f, maxit, tol )
% The method of minimal residuals to approximate the solution to
%
%   Ax = f
%
% with A HPD.
%
% Input
%   A(1:n,1:n) : the system matrix,
%   x0(1:n) : the initial guess 
%   f(1:n) : the right hand side vector
%   maxit : the maximal number of iterations
%   tol : absolute tolerance on norm(A*r), where r = f - A*x
%
% Output
%   x(1:n) : the approximate solution to the linear system of 
%            equations
%   its : the number of completed updates
%   err : = 0, if the tolerance is reached within maxit updates
%         = 1, otherwise
  err = 1;
  x = x0;

  % Test the initial guess and every iterate, including the last.
  for its=0:maxit
     r = f - A*x;
     p = A*r;
     p_norm = norm( p );
     if p_norm < tol || p_norm == 0
       err = 0;
       return;
     end
     if its == maxit
       return;
     end
     alpha = real(r'*p)/(p_norm*p_norm);
     x = x + alpha*r;
  end
end
