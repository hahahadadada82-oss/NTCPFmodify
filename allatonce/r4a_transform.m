function [xnew,info] = r4a_transform(k,anchor,xprev,base,previous_base,spec)
%R4A_TRANSFORM One Halpern correction of the complete stacked factor tuple.
% base is one native accepted GN/L-BFGS-B step from xprev with its retained
% engine state. previous_base is the preceding raw native accepted point,
% NOT the preceding transformed iterate. At initialization both histories
% equal anchor. All factor blocks share one scalar beta and gamma.
% Reuses the submitted coefficient formulas without changing halpernstep.m.
if ischar(spec) || isstring(spec), spec=r4a_method_spec(spec); end
if ~isstruct(spec) || ~isscalar(spec) || ~isfield(spec,'halpern_method')
    error('R4A:Specification','Pass a result of r4a_method_spec.');
end
arrays={anchor,xprev,base,previous_base};
for j=1:numel(arrays)
    value=arrays{j};
    if ~isnumeric(value) || ~isreal(value) || ~isvector(value) || ...
            isempty(value) || any(~isfinite(value(:))) || any(value(:)<0)
        error('R4A:TransformInput','All four point vectors must be real, finite, and nonnegative.');
    end
end
anchor=anchor(:); xprev=xprev(:); base=base(:); previous_base=previous_base(:);
if ~isequal(size(anchor),size(xprev),size(base),size(previous_base))
    error('R4A:TransformInput','All four stacked vectors must have equal length.');
end
% Parse from halpern_method as well, keeping this public contract stable for
% adapters whose metadata structure only carries the essential fields.
if strcmp(spec.halpern_method,'BASE')
    family='BASE'; modification='N'; history='BF';
else
    hs=r4_method_spec(spec.halpern_method);
    family=hs.family; modification=hs.modification; history=hs.history;
end
[beta,base,info]=halpernstep(k,anchor,previous_base,xprev,base, ...
    family,modification,history);
xnew=base+beta*(anchor-base);
if any(~isfinite(xnew))
    xnew=base; beta=0;
    info.fallback=true; info.reason='nonfinite_full_variable_candidate';
end
xnew=max(0,xnew);
info.beta=beta; info.lambda=beta;
info.is_halpern=~strcmp(family,'BASE');
info.changed=~isequal(xnew,base);
info.projection_applied=any(base+beta*(anchor-base)<0);
info.correction_norm=norm(xnew-base);
info.scope='whole_factor_tuple';
info.acceptance='always';
end
