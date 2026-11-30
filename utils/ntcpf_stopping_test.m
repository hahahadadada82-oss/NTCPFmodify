function [yes,info] = ntcpf_stopping_test(U,previous,fit,previous_fit,tolerance)
%NTCPF_STOPPING_TEST Common outer stopping criterion from paper Eq. (51).
% fit is the UNREGULARIZED squared residual (or half squared residual,
% consistently for both points). Compare consecutive accepted outer points.
% Each ratio uses its CURRENT value in the denominator, as in the paper.
% A zero denominator gives zero for zero change and Inf otherwise. This
% makes the criterion defined at exact fits and zero factors without adding
% an absolute scale such as max(1,denominator).
% tolerance=0 explicitly disables accuracy stopping for ALL methods in a
% fixed-budget diagnostic. An empty previous point is not an iteration.
if ~isnumeric(tolerance) || ~isscalar(tolerance) || ~isreal(tolerance) || ...
        ~isfinite(tolerance) || tolerance < 0
    error('NTCPF:StoppingTolerance','Stopping tolerance must be finite and nonnegative.');
end
if ~iscell(U) || isempty(U)
    error('NTCPF:StoppingFactors','Supply a nonempty cell array of factors.');
end
info = struct('rule','paper_relative_changes_v1','tolerance',tolerance, ...
    'enabled',tolerance>0,'checked',false,'relative_fit_change',Inf, ...
    'relative_factor_changes',Inf(1,numel(U)),'max_change',Inf,'satisfied',false);
yes = false;
if isempty(previous) || isempty(previous_fit), return; end
if ~iscell(previous) || numel(previous) ~= numel(U)
    error('NTCPF:StoppingFactors','Current and previous factor structures must agree.');
end
if ~isscalar(fit) || ~isscalar(previous_fit) || ~isreal(fit) || ~isreal(previous_fit)
    error('NTCPF:StoppingFit','Data fits must be real scalars.');
end
info.checked = true;
if ~isfinite(fit) || ~isfinite(previous_fit) || fit < 0 || previous_fit < 0
    return;
end
info.relative_fit_change = ratio(abs(fit-previous_fit),abs(fit));
for n = 1:numel(U)
    if ~isequal(size(U{n}),size(previous{n}))
        error('NTCPF:StoppingFactors','Current and previous factor dimensions must agree.');
    end
    if any(~isfinite(U{n}(:))) || any(~isfinite(previous{n}(:)))
        info.relative_factor_changes(n) = Inf;
    else
        info.relative_factor_changes(n) = ratio( ...
            norm(U{n}-previous{n},'fro'),norm(U{n},'fro'));
    end
end
info.max_change = max([info.relative_fit_change,info.relative_factor_changes]);
yes = info.enabled && isfinite(info.max_change) && info.max_change <= tolerance;
info.satisfied = yes;
end

function value = ratio(numerator,denominator)
if ~isfinite(numerator) || ~isfinite(denominator)
    value = Inf;
elseif denominator == 0
    if numerator == 0, value = 0; else, value = Inf; end
else
    value = numerator/denominator;
end
end
