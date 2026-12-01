function [yes,info] = ntcpf_kkt_test(x,g,tolerance)
%NTCPF_KKT_TEST Common unit-step projected-gradient termination test.
% eta=||x-P_+(x-grad F)||_2/max(1,||x||_2), for the SAME smooth ridge
% objective F and nonnegative factors in every solver. Inputs may be vectors
% or matching factor cells. min(x,g) is the algebraically identical mapping
% and avoids subtracting nearly equal large numbers in x-max(0,x-g).
% A zero tolerance explicitly disables accuracy termination, not monitoring.
if ~isnumeric(tolerance) || ~isscalar(tolerance) || ~isreal(tolerance) || ...
        ~isfinite(tolerance) || tolerance < 0
    error('NTCPF:KKTTolerance','KKT tolerance must be finite and nonnegative.');
end
if iscell(x)
    if ~iscell(g) || numel(g)~=numel(x) || isempty(x)
        error('NTCPF:KKTDimensions','Supply matching nonempty factor/gradient cells.');
    end
    for n=1:numel(x)
        if ~isequal(size(x{n}),size(g{n}))
            error('NTCPF:KKTDimensions','Factor and gradient dimensions differ.');
        end
    end
    x=cellfun(@(v)v(:),x,'UniformOutput',false); x=vertcat(x{:});
    g=cellfun(@(v)v(:),g,'UniformOutput',false); g=vertcat(g{:});
end
if ~isnumeric(x) || ~isnumeric(g) || ~isreal(x) || ~isreal(g) || ...
        numel(x)~=numel(g) || isempty(x)
    error('NTCPF:KKTDimensions','Supply matching real factor and gradient arrays.');
end
x=x(:); g=g(:);
info=struct('rule','projected_kkt_relative_v1','tolerance',tolerance, ...
    'enabled',tolerance>0,'checked',true,'residual_norm',Inf, ...
    'relative_residual',Inf,'kkt_abs',Inf,'kkt_rel',Inf, ...
    'factor_norm',Inf,'feasible',all(x>=0), ...
    'finite',all(isfinite(x)) && all(isfinite(g)),'satisfied',false);
yes=false;
if ~info.finite, return; end
residual=min(x,g);
info.factor_norm=norm(x);
info.residual_norm=norm(residual);
info.relative_residual=info.residual_norm/max(1,info.factor_norm);
info.kkt_abs=info.residual_norm; info.kkt_rel=info.relative_residual;
info.finite=all(isfinite([info.factor_norm,info.residual_norm,info.relative_residual]));
yes=info.enabled && info.feasible && info.finite && info.relative_residual<=tolerance;
info.satisfied=yes;
end
