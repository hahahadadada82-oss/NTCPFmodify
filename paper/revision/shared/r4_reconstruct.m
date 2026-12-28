function Yhat = r4_reconstruct(U, problem)
%R4_RECONSTRUCT Explicit CP tensor, for final accuracy validation.
if nargin < 2
    dims = cellfun(@(A) size(A,1), U);
    N = numel(U);
else
    dims = problem.dims;
    N = problem.order;
end
K = r4_khatri_rao(U, N:-1:2);
Yhat = reshape(U{1}*K.', dims);
end
