function [P,Q,reused] = ntcpf_first_products(Y_mode,X,cache)
% Reuse a previous final-point mode-1 MTTKRP in the next sweep ONLY when
% its other factors V,W are unchanged. U is deliberately not a cache key.
if nargin<3, cache=[]; end
reused=isstruct(cache) && all(isfield(cache,{'mode','P','Q','V','W'})) && ...
    cache.mode==1 && isequal(cache.V,X{2}) && isequal(cache.W,X{3});
if reused
    P=cache.P; Q=cache.Q;
else
    Q=(X{2}'*X{2}).*(X{3}'*X{3});
    P=ntcpf_mode_rhs(1,Y_mode,X{1},X{2},X{3});
end
end
