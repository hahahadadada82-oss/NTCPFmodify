function [F,f,cache,info] = ntcpf_regobjective(normY2,Y_mode,U,V,W,xi,cache)
% Half-squared CP residual plus xi/2 times all three squared factor norms.
% Optional mode-3 cache contains P,Q,U,V and is valid for ANY W, including
% a projected accelerated W. It is INVALID if either U or V has changed.
% Without a cache, exactly one MTTKRP is formed; info.extra_mttkrp records it.
% Near cancellation, directly evaluate the residual rather than clamping a
% small negative value to zero. This costs one full reconstruction, recorded
% separately from MTTKRP and included in elapsed_time.
% Extra outputs are optional, preserving the original one-output interface.

clock_start = tic;
if nargin < 7, cache = []; end
if ~isscalar(xi) || ~isfinite(xi) || xi < 0 || ...
        ~isscalar(normY2) || ~isfinite(normY2) || normY2 < 0
    error('ntcpf_regobjective:InvalidScalar','Invalid normY2 or ridge coefficient.');
end
if any(~isfinite(U(:))) || any(~isfinite(V(:))) || any(~isfinite(W(:)))
    error('ntcpf_regobjective:NonfiniteFactors','Objective factors are nonfinite.');
end
extra = 0;
if isempty(cache)
    GU=U'*U; GV=V'*V;
    Q = GU.*GV;
    P = ntcpf_mode_rhs(3,Y_mode,U,V,W);
    cache = struct('mode',3,'P',P,'Q',Q,'U',U,'V',V,'Ugram',GU,'Vgram',GV);
    extra = 1;
else
    required = {'mode','P','Q','U','V'};
    if ~isstruct(cache) || ~all(isfield(cache,required)) || cache.mode ~= 3
        error('ntcpf_regobjective:InvalidCache','A mode-3 cache with P,Q,U,V is required.');
    end
    if ~isequal(cache.U,U) || ~isequal(cache.V,V)
        error('ntcpf_regobjective:StaleCache','The cached U or V differs from the evaluation point.');
    end
    P = cache.P;
    Q = cache.Q;
end
if ~isequal(size(P),size(W)) || ~isequal(size(Q),[size(W,2),size(W,2)])
    error('ntcpf_regobjective:InvalidCacheDimensions','Invalid objective cache dimensions.');
end
if ~isfield(cache,'Ugram'), cache.Ugram=U'*U; end
if ~isfield(cache,'Vgram'), cache.Vgram=V'*V; end
if ~isfield(cache,'current_W') || ~isequal(cache.current_W,W) || ~isfield(cache,'Wgram')
    cache.Wgram=W'*W;
end
cache.current_W=W;
cross_term = sum(W(:).*P(:));
model_norm2 = sum(sum(cache.Wgram.*Q));
f = 0.5*normY2-cross_term+0.5*model_norm2;
roundoff_scale = 0.5*normY2+abs(cross_term)+0.5*abs(model_norm2);
roundoff_bound = 128*eps(class(W))*max(1,roundoff_scale);
raw_f = f;
direct_residual = false;
cache.residual3=[];
if f <= roundoff_bound
    residual = Y_mode{3}-W*kr(U,V)';
    f = 0.5*sum(residual(:).*residual(:));
    direct_residual = true;
    cache.residual3=residual;
end
penalty = 0.5*xi*(norm(U,'fro')^2+norm(V,'fro')^2+norm(W,'fro')^2);
F = f+penalty;
if ~isfinite(F) || ~isfinite(f)
    error('ntcpf_regobjective:NonfiniteObjective','Objective evaluation is nonfinite.');
end
info = struct('extra_mttkrp',extra,'used_cache',extra==0, ...
    'roundoff_clamped',false,'roundoff_bound',roundoff_bound, ...
    'direct_residual',direct_residual, ...
    'extra_reconstruction',double(direct_residual),'raw_cached_f',raw_f, ...
    'elapsed_time',toc(clock_start));
end
