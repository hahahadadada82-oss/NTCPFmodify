function problem = r4_problem(Y, rank_value, xi)
%R4_PROBLEM Dense real CP least-squares problem shared by every solver.
% F = 0.5*||Y-CP(U)||_F^2 + 0.5*xi*sum_n ||U{n}||_F^2.
% A two-dimensional input is treated as a third-order tensor with I3=1.
if nargin < 3, xi = 0; end
if ~isnumeric(Y) || ~isreal(Y) || isempty(Y) || issparse(Y) || ...
        any(~isfinite(Y(:)))
    error('R4:InvalidTensor', 'Y must be a finite, real, dense numeric array.');
end
if ~isnumeric(rank_value) || ~isreal(rank_value) || ~isscalar(rank_value) || ...
        ~isfinite(rank_value) || rank_value < 1 || ...
        rank_value ~= floor(rank_value)
    error('R4:InvalidRank', 'rank must be a positive integer.');
end
if ~isnumeric(xi) || ~isscalar(xi) || ~isreal(xi) || ~isfinite(xi) || xi < 0
    error('R4:InvalidRegularization', 'xi must be a finite nonnegative scalar.');
end
Y = double(Y);
dims = size(Y);
if numel(dims) < 3, dims(end+1:3) = 1; end
order = numel(dims);
Y = reshape(Y, dims);
normY2 = sum(Y(:).^2);
if ~isfinite(normY2)
    error('R4:TensorScale', 'The squared tensor norm overflowed; rescale Y.');
end
Ymode = cell(1, order);
for n = 1:order
    mode_order = [n, 1:n-1, n+1:order];
    Ymode{n} = reshape(permute(Y, mode_order), dims(n), []);
end
problem = struct('Y', Y, 'Ymode', {Ymode}, 'normY2', normY2, ...
    'xi', double(xi), 'dims', dims, 'rank', double(rank_value), ...
    'order', order, 'offsets', [0, cumsum(dims*rank_value)], ...
    'nvars', sum(dims)*rank_value);
end
