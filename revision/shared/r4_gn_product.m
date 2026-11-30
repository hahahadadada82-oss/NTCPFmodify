function y = r4_gn_product(U, v, xi, grams)
%R4_GN_PRODUCT Analytic matrix-free CP Gauss-Newton product (J.'*J+xi*I)*v.
% U contains real factors; v uses r4_pack's mode/column order and may be
% complex. J is the Jacobian of the reconstructed tensor, not the Hessian
% of the least-squares objective. Optional grams must correspond to U.
% No division by a Gram entry is used, so zero columns remain admissible.
if nargin < 3, xi = 0; end
if nargin < 4 || isempty(grams)
    grams = cellfun(@(A)A.'*A,U,'UniformOutput',false);
end
N = numel(U); R = size(U{1},2);
offsets = [0,cumsum(cellfun(@numel,U(:).'))];
v = v(:);
V = cell(1,N); cross = cell(1,N); Y = cell(1,N);
for n = 1:N
    idx = offsets(n)+1:offsets(n+1);
    V{n} = reshape(v(idx),size(U{n}));
    % Nonconjugating transpose preserves complex-linearity in v for the
    % real CP Jacobian, including Tensorlab's complex-typed CG directions.
    cross{n} = V{n}.'*U{n};
    H = ones(R);
    for m = [1:n-1,n+1:N], H = H.*grams{m}; end
    Y{n} = V{n}*H+xi*V{n};
end
for n = 1:N-1
    for m = n+1:N
        H = ones(R);
        for k = [1:n-1,n+1:m-1,m+1:N], H = H.*grams{k}; end
        Y{n} = Y{n}+U{n}*(H.*cross{m});
        Y{m} = Y{m}+U{m}*(H.*cross{n});
    end
end
parts = cellfun(@(A)A(:),Y,'UniformOutput',false);
y = vertcat(parts{:});
end
