function [root,count,err] = NewtonRoot(xin, p, q, tol, maxits)
%
% This function calculates the pth root of q ,
%
%   q^(1/p)
%
% using Newton's method. For simplicity, we assume that p is a 
% positive integer and q is a positive real number
%
% Input:
%   xin : positive initial guess
%   p : the positive integer degree of the root
%   q : the positive number whose pth root is to be estimated
%   tol : stopping tolerance
%   maxits : the maximal number of iterations
%
% Output:
%   root : approximation of the root
%   count : number of newton iterations required to compute the 
%           root
%   err: = 0, if the algorithm proceeded to completion
%        = 1, if an error was encountered
%
  root = NaN;
  count = 0;
  err = 0;
  if ~isscalar(p) || ~isreal(p) || ~isfinite(p) || p <= 0 || fix(p) ~= p
    disp('Error: p must be a positive integer'); 
    err = 1;
    return
  end
  if ~isscalar(q) || ~isreal(q) || ~isfinite(q) || q <= 0
    disp('Error: q must be positive');
    err = 1;
    return
  end
  if ~isscalar(xin) || ~isreal(xin) || ~isfinite(xin) || xin <= 0
    disp('Error: xin must be positive');
    err = 1;
    return
  end
  if ~isscalar(tol) || ~isreal(tol) || ~isfinite(tol) || tol < 0 || ...
     ~isscalar(maxits) || ~isreal(maxits) || ~isfinite(maxits) || ...
     maxits < 0 || fix(maxits) ~= maxits
    disp('Error: use a nonnegative tolerance and iteration limit');
    err = 1;
    return
  end
  diff = Inf;
  x = xin;
  while diff > tol && count < maxits
    xo = x;
    slope = dfn(xo,p,q);
    if slope == 0 || ~isfinite(slope)
      err = 1;
      return
    end
    x = xo - fn(xo,p,q)/slope;
    if ~isfinite(x) || x <= 0
      err = 1;
      return
    end
    diff = abs(x-xo);
    count = count+1;
  end
  if ~isfinite(diff) || diff > tol
    err = 1;
  end
  root = x;
end

function y = fn(x,p,q)
  y = x^p-q;
end

function y = dfn(x,p,q)
  y = p*x^(p-1);
end
