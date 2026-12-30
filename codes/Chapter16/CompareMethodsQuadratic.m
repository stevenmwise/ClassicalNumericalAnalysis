% This code defines a strongly convex and globally Lipschitz 
% smooth quadratic objective and uses it to compare the 
% performance of PSD and AGD for its minimization:
clear all
clc

% We begin by defining the space dimension and the parameters 
% that are used to define the objective function:
dim = 100000; % the dimension: the number of variables
mu = 1.; % the strong convexity constant
L = 1000.; % the global Lipschitz constant

% Since the objective is quadratic, part of it is defined as
%
% v'*AA*v
%
% where AA is a tridiagonal matrix that we now define.
mult = 0.25*( L - mu );
ii = zeros(dim + 2*( dim - 1 ), 1 );
jj = ii;
vv = ii;
vvEuler = ii;
for i = 1:dim
  ii(i) = i;
  jj(i) = i;
  vv(i) = 2;
  vvEuler(i) = mult*vv(i) + mu;
  if i<dim
    ii(i+dim) = i;
    jj(i+dim) = i+1;
    vv(i+dim) = -1;
    vvEuler(i+dim) = mult*vv(i+dim);
  end
  
  if i>1
    ii(i+2*(dim-1)) = i;
    jj(i+2*(dim-1)) = i-1;
    vv(i+2*(dim-1)) = -1;
    vvEuler(i+2*(dim-1)) = mult*vv(i+2*(dim-1));
  end
end

AA = sparse(ii,jj, vv );
AAEuler = sparse( ii, jj, vvEuler );

e1 = zeros(dim,1);
e1(1,1) = 1;

% The minimum of the objective can be found by solving the 
% Euler equations. Since the objective is quadratic these turn 
% out to be a linear system of equations:
uexact = AA*e1;
uexact = AAEuler\uexact;
uexact = 0.25*( L - mu )*uexact;

% Measure the objective error directly. For a quadratic with Hessian
% AAEuler, E(u)-E(uexact) = (u-uexact)'*AAEuler*(u-uexact)/2.
% Subtracting two objective values loses accuracy near the minimum.
gap = @(u) ObjectiveGap( u, uexact, AAEuler );
Ep = @(u) ObjectivePrime( u, mu, L, AA, e1 );

% We now can start with the optimization schemes. Maximum 
% number of iterations and initial guess:
MaxIts = 1000; % Maximum number of iterations
uinit = zeros( dim, 1 ); % Initial guess

% We run the methods
[energyPSD, energyAGD, upsd, uagd] = RunMethods( gap, Ep, mu, ...
  L, MaxIts, uinit );

% We plot to compare
its = 0:MaxIts;
hf = figure();
clf;
plot( its, log10( energyPSD ), its, log10( energyAGD ) );
grid on;
xlabel('k');
ylabel('log_{10}( E(u_k) - E(u) )');
title('Comparison of PSD and AGD for a quadratic objective');
legend('PSD', 'AGD');
exportgraphics( gca, 'ComparisonQuadratic.pdf');

% Compare the decay of the AGD error to the geometric factor
% in the lower bound of Theorem 16.92, omitting its prefactor.
hff = figure(2);
clf;
kappa = sqrt( L/mu );
rate = 2.*log10((kappa-1)/(kappa+1)).*its;

plot( its, log10( energyAGD ), its, rate );
grid on;
xlabel('k');
ylabel('log_{10}( E(u_k) - E(u) )');
legend('AGD','Geometric factor in Theorem 16.92')
title('AGD error and lower-bound rate');
exportgraphics( gca,'ComparisonAGDandOptimal.pdf');

%%%%%%%%%%%%%%%%%%%%%%%

function gap = ObjectiveGap( u, uexact, AAEuler )
  e = u - uexact;
  gap = 0.5*( e'*(AAEuler*e) );
end

function Ep = ObjectivePrime( u, mu, L, AA, e1 )
% This function defines the derivative of a quadratic objective
%
% Input
%   u : the argument of the Objective function
%   mu : the strong convexity constant of the objective
%   L : the Lipschitz smoothness constant of the objective
%   AA : an SPD matrix used to define the objective
%   e1 : A fixed vector to define the objective
%
% Output
%   Ep : the value of the derivative of the objective function
%
  Ep = 0.25*(L-mu)*AA*(u - e1) + mu*u;
end
