function [beta,U_newproj,info] = halpernstep(i,U0,U_old,U_oldproj,U_new,stepmethod,modify,reference_history)
% Halpern coefficient from a feasible HALS output and an N/E/R reference.
% reference_history='OPERATOR' (legacy BF) uses the preceding HALS output;
% reference_history='ITERATE'  (legacy AF) uses the preceding final iterate.
% BF uses the unprojected adjusted coefficient reference; AF projects it.
% With W=projected current HALS output, Xprev=U_oldproj, Wprev=U_old,
% h=Xprev-Wprev, s=W-Xprev, gamma=||h||/(||h||+||s||).
% E/R change the coefficient reference to W +/- gamma*s; N keeps W.
% The returned U_newproj ALWAYS remains W: reference modification never
% replaces the actual base in the final anchored Halpern combination.
% gamma is computed by shared norm scaling to avoid overflowing norm sums.
% BASE returns beta=0. HC/HA/HFA/HFB are the four formal coefficient choices.
% HC is independent of modification and history; its six labels give the
% same mathematical trajectory under the same stopping/acceptance protocol.
% Numerically singular or nonfinite coefficient calculations fall back to
% beta=0 (the feasible HALS step). No [0,1] clipping is otherwise applied.

if nargin < 7 || isempty(modify), modify = 'N'; end
if nargin < 8 || isempty(reference_history), reference_history = 'OPERATOR'; end
if ~isscalar(i) || ~isfinite(i) || i < 1 || i ~= floor(i)
    error('halpernstep:InvalidIteration','The iteration index must be a positive integer.');
end
modification = upper(strtrim(char(modify)));
if strcmp(modification,'NONE'), modification='N'; end
if ~any(strcmp(modification,{'N','E','R'}))
    error('halpernstep:InvalidModification','Use N, E, or R for the coefficient reference.');
end
choice = upper(char(reference_history));
if any(strcmp(choice,{'BF','BEFORE','OPERATOR','OPERATOR_OUTPUT'}))
    reference = U_old;
    history_name = 'operator';
    project_reference = false;
elseif any(strcmp(choice,{'AF','AFTER','ITERATE','ACCEPTED_ITERATE'}))
    reference = U_oldproj;
    history_name = 'iterate';
    project_reference = true;
else
    error('halpernstep:InvalidHistory','Unknown coefficient reference history.');
end
if ~isequal(size(U0),size(U_new),size(U_old),size(U_oldproj))
    error('halpernstep:InvalidDimensions','Coefficient reference dimensions differ.');
end
if ~isreal(U_new) || any(~isfinite(U_new(:)))
    error('halpernstep:InvalidBaseOutput','HALS output must be finite and real.');
end
U_newproj = max(U_new,0);
beta = 0;
info = struct('fallback',false,'reason','none','phi',NaN, ...
    'reference_history',history_name,'outside_unit_interval',false, ...
    'modification',modification,'modify',modification, ...
    'gamma_rule','previous_correction_budget_v1','gamma',0, ...
    'previous_correction_norm',0,'current_step_norm',0, ...
    'raw_adjustment_norm',0,'adjustment_norm',0, ...
    'coefficient_reference_used',false);
method = upper(char(stepmethod));
if ~any(strcmp(method,{'BASE','AHALS','HC','COMMON','HA','HFA','HFB'}))
    error('halpernstep:InvalidMethod','Use BASE, HC, HA, HFA, or HFB.');
end
if ~isreal(U_old) || ~isreal(U_oldproj) || ...
        any(~isfinite(U_old(:))) || any(~isfinite(U_oldproj(:)))
    info.fallback = true; info.reason = 'nonfinite_reference'; return;
end
h = U_oldproj-U_old;
s = U_newproj-U_oldproj;
pair_scale = max([abs(h(:));abs(s(:))]);
if ~isfinite(pair_scale)
    info.fallback = true; info.reason = 'nonfinite_displacements'; return;
elseif ~isempty(pair_scale) && pair_scale>0
    nh = norm(h(:)/pair_scale);
    ns = norm(s(:)/pair_scale);
    info.previous_correction_norm = pair_scale*nh;
    info.current_step_norm = pair_scale*ns;
    info.gamma = nh/(nh+ns);
end
% If both differences vanish gamma=0. If s=0 alone gamma may equal 1,
% but its reference adjustment is exactly zero. Neither requires epsilon.
if strcmp(method,'BASE') || strcmp(method,'AHALS')
    info.phi = Inf;
    return;
elseif strcmp(method,'HC') || strcmp(method,'COMMON')
    % Preserve the submitted HC convention phi_k=k+1, lambda_k=1/(k+2).
    info.phi = i+1;
    beta = 1/(i+2);
    return;
end
if ~isreal(U0) || any(~isfinite(U0(:))) || any(~isfinite(reference(:)))
    info.fallback = true; info.reason = 'nonfinite_reference'; return;
end
adjusted = U_newproj;
if ~strcmp(modification,'N')
    delta = info.gamma*s;
    info.raw_adjustment_norm = stable_norm(delta);
    if strcmp(modification,'E'), adjusted=U_newproj+delta;
    else, adjusted=U_newproj-delta; end
    if any(~isfinite(adjusted(:)))
        info.fallback = true; info.reason = 'nonfinite_adjusted_reference'; return;
    end
    if project_reference, adjusted=max(0,adjusted); end
end
info.adjustment_norm = stable_norm(adjusted-U_newproj);
info.coefficient_reference_used = true;
a = adjusted-U0;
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

function value=stable_norm(A)
scale=max(abs(A(:)));
if isempty(scale) || scale==0, value=0; return; end
value=scale*norm(A(:)/scale);
end
