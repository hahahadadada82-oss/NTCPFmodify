function U = r4_unpack(x, problem)
%R4_UNPACK Inverse of R4_PACK for the prescribed CP dimensions and rank.
if ~isnumeric(x) || ~isreal(x) || numel(x) ~= problem.nvars || ...
        any(~isfinite(x(:)))
    error('R4:InvalidVector', 'x must contain exactly problem.nvars finite real entries.');
end
x = double(x(:));
U = cell(1, problem.order);
for n = 1:problem.order
    idx = problem.offsets(n)+1:problem.offsets(n+1);
    U{n} = reshape(x(idx), problem.dims(n), problem.rank);
end
end
