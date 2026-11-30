function [beta,U_newproj,info] = halpernstep(i,U0,U_old,U_oldproj,U_new,stepmethod,modify,reference_history)
% Halpern coefficient from a feasible HALS output; no E/R modification.
% reference_history='OPERATOR' (legacy BF) uses the preceding HALS output;
% reference_history='ITERATE'  (legacy AF) uses the preceding final iterate.
% These names describe HISTORY, not different current-point projections.
% The old modify argument accepts only N/NONE. E/R now produce an explicit
% error rather than silently relabelling a removed published variant.
% BASE returns beta=0. HC/HA/HFA/HFB are the four formal coefficient choices.
% HC follows a prescribed iteration-dependent sequence independent of history.
% Numerically singular or nonfinite coefficient calculations fall back to
% beta=0 (the feasible HALS step). No [0,1] clipping is otherwise applied.

if nargin < 7 || isempty(modify), modify = 'N'; end
if nargin < 8 || isempty(reference_history), reference_history = 'OPERATOR'; end
if ~isscalar(i) || ~isfinite(i) || i < 1 || i ~= floor(i)
    error('halpernstep:InvalidIteration','The iteration index must be a positive integer.');
end
modification = upper(char(modify));
if ~any(strcmp(modification,{'N','NONE'}))
    error('halpernstep:RemovedModification', ...
        'E/R modification has been removed. Omit modify or use N for the revised algorithm.');
end
choice = upper(char(reference_history));
if any(strcmp(choice,{'BF','BEFORE','OPERATOR','OPERATOR_OUTPUT'}))
    reference = U_old;
    history_name = 'operator';
elseif any(strcmp(choice,{'AF','AFTER','ITERATE','ACCEPTED_ITERATE'}))
    reference = U_oldproj;
    history_name = 'iterate';
else
    error('halpernstep:InvalidHistory','Unknown coefficient reference history.');
end
if ~isequal(size(U0),size(U_new),size(reference))
    error('halpernstep:InvalidDimensions','Coefficient reference dimensions differ.');
end
if ~isreal(U_new) || any(~isfinite(U_new(:)))
    error('halpernstep:InvalidBaseOutput','HALS output must be finite and real.');
end
U_newproj = max(U_new,0);
beta = 0;
info = struct('fallback',false,'reason','none','phi',NaN, ...
    'reference_history',history_name,'outside_unit_interval',false);
method = upper(char(stepmethod));
if strcmp(method,'BASE') || strcmp(method,'AHALS')
    info.phi = Inf;
    return;
elseif strcmp(method,'HC') || strcmp(method,'COMMON')
    % Preserve the submitted HC convention phi_k=k+1, lambda_k=1/(k+2).
    info.phi = i+1;
    beta = 1/(i+2);
    return;
elseif ~any(strcmp(method,{'HA','HFA','HFB'}))
    error('halpernstep:InvalidMethod','Use BASE, HC, HA, HFA, or HFB.');
end
if any(~isfinite(U0(:))) || any(~isfinite(reference(:)))
    info.fallback = true; info.reason = 'nonfinite_reference'; return;
end
a = U_newproj-U0;
g = reference-U0;
scale = max([abs(a(:));abs(g(:))]);
if isempty(scale) || scale == 0
    info.fallback = true; info.reason = 'zero_displacements'; return;
end
if ~isfinite(scale)
    info.fallback = true; info.reason = 'nonfinite_displacements'; return;
end
% Common scaling leaves every quotient unchanged and avoids large squares.
a = a/scale;
g = g/scale;
d = a-g;
p = a+g;
aa = sum(a(:).*a(:));
gg = sum(g(:).*g(:));
dd = sum(d(:).*d(:));
pp = sum(p(:).*p(:));
guard = 64*eps(class(U_newproj));
switch method
    case 'HA'
        denominator = dd;
        denominator_scale = aa+gg;
        numerator = 2*sum(g(:).*d(:));
        offset = 1;
    case 'HFA'
        denominator = sum(a(:).*d(:));
        denominator_scale = sqrt(aa)*sqrt(dd);
        numerator = 2*aa;
        offset = -1;
    case 'HFB'
        denominator = sum(p(:).*d(:));
        denominator_scale = sqrt(pp)*sqrt(dd);
        numerator = pp;
        offset = 0;
end
if ~isfinite(denominator) || ~isfinite(denominator_scale) || ...
        denominator_scale == 0 || abs(denominator) <= guard*denominator_scale
    info.fallback = true; info.reason = 'singular_phi_denominator'; return;
end
phi = numerator/denominator + offset;
info.phi = phi;
if ~isfinite(phi)
    info.fallback = true; info.reason = 'nonfinite_phi'; return;
end
if abs(1+phi) <= guard*max(1,abs(phi))
    info.fallback = true; info.reason = 'singular_lambda_denominator'; return;
end
beta = 1/(1+phi);
if ~isfinite(beta)
    beta = 0; info.fallback = true; info.reason = 'nonfinite_lambda'; return;
end
info.outside_unit_interval = beta < 0 || beta > 1;
end
