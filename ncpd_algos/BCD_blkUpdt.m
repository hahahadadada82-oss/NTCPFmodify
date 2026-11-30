function [A,info] = BCD_blkUpdt(xi,A,Q,P,itermax,inner_tolerance)
% Based on the repository's HALS routine by Andersen Man Shun Ang.
% Ridge HALS for 0.5*||M-A*K'||_F^2 + 0.5*xi*||A||_F^2.
% Q=K'*K and P=M*K are formed ONCE outside this routine. Each sweep
% updates every column once, in order. A zero column is not revived.
% inner_tolerance is a RELATIVE NORM tolerance (default 0.1):
% ||A_m-A_{m-1}||_F <= tol*||A_1-A_0||_F. If squared norms are
% compared instead, the multiplier must be tol^2, not tol.
% itermax=1 always performs exactly one full column sweep. This is the
% fixed reference map; it does not solve the entire factor NNLS exactly.

if nargin < 5 || isempty(itermax), itermax = 500; end
if nargin < 6 || isempty(inner_tolerance), inner_tolerance = 0.1; end
if ~isscalar(xi) || ~isfinite(xi) || xi < 0
    error('BCD_blkUpdt:InvalidXi','xi must be finite and nonnegative.');
end
if ~isscalar(itermax) || ~isfinite(itermax) || itermax < 1 || itermax ~= floor(itermax)
    error('BCD_blkUpdt:InvalidIterations','itermax must be a positive integer.');
end
if ~isscalar(inner_tolerance) || ~isfinite(inner_tolerance) || ...
        inner_tolerance < 0 || inner_tolerance >= 1
    error('BCD_blkUpdt:InvalidTolerance','inner_tolerance must lie in [0,1).');
end
r = size(A,2);
if ~isequal(size(Q),[r,r]) || ~isequal(size(P),size(A)) || ...
        ~isreal(A) || ~isreal(Q) || ~isreal(P)
    error('BCD_blkUpdt:InvalidDimensions','Incompatible real HALS arrays.');
end
if any(~isfinite(A(:))) || any(~isfinite(Q(:))) || any(~isfinite(P(:)))
    error('BCD_blkUpdt:NonfiniteInput','HALS input contains a nonfinite value.');
end
A = max(A,0);
first_change = 0;
change = 0;
stopped = false;
for sweep = 1:itermax
    previous = A;
    for col = 1:r
        denominator = Q(col,col) + xi;
        if denominator <= 0
            % With xi=0 a genuinely zero K column makes this block flat.
            % Positive xi, required by the coercivity result, avoids this case.
            if denominator == 0 && all(Q(:,col)==0) && all(P(:,col)==0)
                A(:,col) = 0;
                continue;
            end
            error('BCD_blkUpdt:InvalidDiagonal','Nonpositive HALS curvature.');
        end
        % The xi*A term is essential. Adding xi ONLY to the denominator
        % produces a damped unregularized update and has different fixed points.
        negative_gradient = P(:,col) - A*Q(:,col) - xi*A(:,col);
        updated = max(0,A(:,col) + negative_gradient/denominator);
        if any(~isfinite(updated))
            error('BCD_blkUpdt:NonfiniteUpdate','HALS produced a nonfinite column.');
        end
        A(:,col) = updated;
    end
    change = norm(A-previous,'fro');
    if ~isfinite(change)
        error('BCD_blkUpdt:NonfiniteUpdate','HALS step norm is nonfinite.');
    end
    if sweep == 1, first_change = change; end
    if change == 0 || (sweep > 1 && change <= inner_tolerance*first_change)
        stopped = true;
        break;
    end
end
info.sweeps = sweep;
info.column_updates = sweep*r;
info.inner_tolerance = inner_tolerance;
info.first_change_norm = first_change;
info.last_change_norm = change;
info.stopping_test_met = stopped;
end
