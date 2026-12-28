function report = r4_check_gradients()
%R4_CHECK_GRADIENTS Small dependency-free numerical check of shared kernels.
% Run after adding revision/shared to the path. Does not run a benchmark.
saved_rng = rng; restore_rng = onCleanup(@() rng(saved_rng)); %#ok<NASGU>
rng(81273,'twister');
Utrue = {rand(4,2),rand(5,2),rand(3,2)};
Y = r4_reconstruct(Utrue)+0.01*randn(4,5,3);
p = r4_problem(Y,2,1e-3);
U = {rand(4,2),rand(5,2),rand(3,2)};
x = r4_pack(U);
assert(isequal(r4_pack(r4_unpack(x,p)),x),'Pack/unpack mismatch.');
[F,g] = r4_objective(x,p);
m = r4_metrics(U,p);
assert(abs(F-m.objective) <= 1e-11*max(1,abs(F)), ...
    'Gram objective disagrees with direct residual.');
h = 1e-6;
gfd = zeros(size(x));
for j = 1:numel(x)
    ej = zeros(size(x)); ej(j) = h;
    gfd(j) = (r4_objective(x+ej,p)-r4_objective(x-ej,p))/(2*h);
end
relative_gradient_error = norm(g-gfd)/max(1,norm(g));
assert(relative_gradient_error < 1e-6,'Finite difference gradient check failed.');
p0 = r4_problem(r4_reconstruct(Utrue),2,0);
[F0,g0,aux0] = r4_objective(r4_pack(Utrue),p0);
assert(F0 < 1e-25 && norm(g0) < 1e-12 && aux0.direct_residual, ...
    'Exact-reconstruction cancellation check failed.');
report = struct('passed',true,'relative_gradient_error',relative_gradient_error, ...
    'exact_fit',F0,'exact_gradient_norm',norm(g0));
disp(report);
end
