function test_mnist_inductive_helpers
%TEST_MNIST_INDUCTIVE_HELPERS Tiny synthetic tests; no MNIST downloads or solves.
% Run in MATLAB after adding the patch directory to the path.
% Checks column scaling/zero columns, reconstruction invariance, held-out
% coding KKT and scale invariance. No Statistics or Tensorlab/MEX needed.
old=rng; restore=onCleanup(@()rng(old)); %#ok<NASGU>
rng(19,'twister');
A=rand(4,3); B=rand(5,3); C=rand(6,3); A(:,3)=0;
[D,H,active]=r4u_mnist_frozen_dictionary({A,B,C});
assert(isequal(active,[true true false]));
original=zeros(20,6);
for j=1:6
    mat=A*diag(C(j,:))*B.';
    original(:,j)=mat(:);
end
assert(norm(original-D*H(:,active).','fro')<1e-12*max(1,norm(original,'fro')));
% Equivalent CP rescaling must preserve the standardized feature codes
% and dictionary, rather than changing classifier results arbitrarily.
s=[0.2 10 1]; w=[6 0.4 1];
[D2,H2,active2]=r4u_mnist_frozen_dictionary( ...
    {A.*s,B.*w,C./(s.*w)});
assert(isequal(active,active2) && norm(D-D2,'fro')<1e-12 ...
    && norm(H-H2,'fro')<1e-12*max(1,norm(H,'fro')));
Ztrue=rand(nnz(active),13); X=D*Ztrue; X(:,1)=0;
opts=struct('encoding_tol',1e-8,'encoding_max_iters',3000,'encoding_batch_size',4);
[Z,info]=r4u_mnist_encode_nnls(D,X,opts);
assert(all(Z(:)>=0)&&info.unconverged_count==0&&info.max_kkt<=opts.encoding_tol);
assert(norm(D*Z-X,'fro')<1e-6*max(1,norm(X,'fro')));
assert(all(Z(:,1)==0));
% A nonunique NNLS case: duplicate atoms. Check residual, not coefficients.
Ddup=[D D(:,1)];
[Z,info]=r4u_mnist_encode_nnls(Ddup,X,opts);
assert(info.unconverged_count==0&&all(Z(:)>=0) && ...
    norm(Ddup*Z-X,'fro')<1e-6*max(1,norm(X,'fro')));
fprintf('MNIST inductive helper checks passed. No native solver or MNIST dataset used.\n');
end
