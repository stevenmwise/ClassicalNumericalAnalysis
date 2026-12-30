function testErrata()
% Run testErrata from the codes folder to check the corrected solvers.
% The tests use no toolboxes and produce no figures or output files.
  root = fileparts(mfilename('fullpath'));
  savedPath = path;
  restorePath = onCleanup(@() path(savedPath)); %#ok<NASGU>
  tol = 1e-11;

  % Check both copies of the tridiagonal solver, including error exits.
  for folder = {'Chapter28','Chapter03'}
    addpath(fullfile(root,folder{1}));
    clear TriDiagonal
    [x,err] = TriDiagonal(0,4,0,10);
    assert(err == 0 && x == 2.5);
    [x,err] = TriDiagonal([0 1],[1 1],[1 0],[1 2]);
    assert(err == 1 && isempty(x));
  end
  [x,err] = CyclicallyTriDiagonal([1 2],[8 9],[3 4],[2;5]);
  assert(err == 0 && norm([8 4;6 9]*x-[2;5]) < tol);
  [x,err] = CyclicallyTriDiagonal([0 1 1],[2 0 3],[1 1 0],[1 2 3]);
  assert(err == 1 && isempty(x));

  % The second pivot must reflect the first row interchange.
  A = [0 1 0;0 0 1;1 0 0];
  b = [1;2;3];
  [x,err] = Solve(A,b);
  assert(err == 0 && norm(A*x-b) < tol);
  [x,err] = Solve([0 1;0 2],[1;2]);
  assert(err == 1 && isempty(x));
  H = [5 1+1i 0;1-1i 4 1i;0 -1i 3];
  [R,err] = CholeskyDecomposition(H);
  assert(err == 0 && norm(R'*R-H) < tol);

  % Complex columns and a vanishing leading Householder component.
  A = [0 1i 3;1+2i 4 0;2 5i 1;1 0 2i];
  for folder = {'Appendix01','Chapter05'}
    addpath(fullfile(root,folder{1}));
    clear ClassicalGramSchmidt
    [Q,err] = ClassicalGramSchmidt(A);
    assert(err == 0 && norm(Q'*Q-eye(3)) < tol);
  end
  [Q,R,err] = ModifiedGramSchmidt(A);
  assert(err == 0 && norm(Q'*Q-eye(3)) < tol && norm(Q*R-A) < tol);
  for folder = {'Chapter05','Chapter08'}
    addpath(fullfile(root,folder{1}));
    clear QRFact
    [Q,R,err] = QRFact(A,1);
    assert(err == 0 && istriu(R) && norm(Q'*Q-eye(4)) < tol);
    assert(norm(Q*R-A) < tol);
    [~,~,err] = QRFact(A(:,[2 2]),1);
    assert(err == 1);
  end

  % Already triangular and singular matrices allow zero subdiagonals.
  for sample = {diag([1 2 3]),[0 0 0;1 0 0;0 1 0],H}
    A = sample{1};
    [U,V,err] = QRIterShifts(A,5);
    assert(err == 0 && norm(V'*V-eye(3)) < tol);
    assert(norm(V'*A*V-U) < tol && norm(tril(U,-2)) < tol);
  end

  addpath(fullfile(root,'Chapter06'),fullfile(root,'Chapter07'));
  [x,k,err] = MinRes(1,1,1,2,tol);
  assert(err == 0 && k == 0 && x == 1);
  [x,k,err] = MinRes(1,0,1,1,tol);
  assert(err == 0 && k == 1 && x == 1);
  z = zeros(3,1);
  [~,k,err] = PCG(H,b,H*b,eye(3),3,tol);
  assert(err == 0 && k == 0);
  [x,k,err] = PCG(H,z,H*b,diag([1 2 3]),3,tol);
  assert(err == 0 && k <= 3 && norm(x-b) < tol);
  [~,k,err] = PCG(-eye(3),z,b,eye(3),3,tol);
  assert(err == 1 && k == 0);
  [Q,R,err] = ArnoldiGMRES(H,b,3);
  assert(err == 0 && norm(Q'*Q-eye(3)) < tol);
  assert(norm(H*Q(:,1:2)-Q*R) < tol);

  % Convergence on the last permitted update counts as success.
  addpath(fullfile(root,'Chapter15'));
  [x,k,err] = NewtonRoot(2,2,4,tol,1);
  assert(err == 0 && k == 1 && x == 2);
  [x,~,err] = NewtonRoot(1,3,2,tol,20);
  assert(err == 0 && abs(x^3-2) < tol);
  disp('All solver regression tests passed.');
end
