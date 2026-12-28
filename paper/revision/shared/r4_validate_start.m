function x0 = r4_validate_start(U0, problem)
%R4_VALIDATE_START Require the supplied common, feasible initial factors.
if ~iscell(U0) || numel(U0) ~= problem.order
    error('R4:InitialFactors','One initial factor is required per tensor mode.');
end
for n = 1:problem.order
    if ~isequal(size(U0{n}),[problem.dims(n),problem.rank])
        error('R4:InitialFactors','Initial factor %d has the wrong shape.',n);
    end
end
x0 = r4_pack(U0);
if any(x0 < 0)
    error('R4:InitialFactors','The common initial factors must be nonnegative.');
end
end
