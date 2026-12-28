function [G,stopping,next_cache,info] = ntcpf_kkt_state(Y_mode,X,xi,cache,tolerance)
% Full gradient at one FINAL outer point, never a mixture of block times.
% ntcpf_regobjective must first supply its mode-3 cache for this point.
% Ordinarily only modes 1 and 2 need fresh MTTKRPs. The new mode-1 product
% is retained for the next sweep, whose other factors are still unchanged.
% Near exact fits, reuse the explicit residual already formed by the
% objective and contract it in all modes for accurate small gradients.
clock_start=tic;
if ~isstruct(cache) || ~all(isfield(cache,{'mode','P','Q','U','V'})) || ...
        cache.mode~=3 || ~isequal(cache.U,X{1}) || ~isequal(cache.V,X{2})
    error('ntcpf_kkt_state:StaleCache','The mode-3 cache belongs to a different point.');
end
U=X{1}; V=X{2}; W=X{3};
if isfield(cache,'Ugram'), GU=cache.Ugram; else, GU=U'*U; end
if isfield(cache,'Vgram'), GV=cache.Vgram; else, GV=V'*V; end
if isfield(cache,'current_W') && isequal(cache.current_W,W) && isfield(cache,'Wgram')
    GW=cache.Wgram;
else
    GW=W'*W;
end
Q1=GV.*GW; Q2=GU.*GW;
direct=isfield(cache,'residual3') && ~isempty(cache.residual3) && ...
    isfield(cache,'current_W') && isequal(cache.current_W,W);
G=cell(1,3); next_cache=[];
if direct
    dims=[size(U,1),size(V,1),size(W,1)];
    residual=permute(reshape(cache.residual3,dims(3),dims(2),dims(1)),[3,2,1]);
    E=unfold3mode(residual,dims); % residual is DATA minus model
    for n=1:3
        G{n}=-ntcpf_mode_rhs(n,E,U,V,W)+xi*X{n};
    end
    count=3;
else
    P1=ntcpf_mode_rhs(1,Y_mode,U,V,W);
    P2=ntcpf_mode_rhs(2,Y_mode,U,V,W);
    G{1}=U*Q1-P1+xi*U;
    G{2}=V*Q2-P2+xi*V;
    G{3}=W*cache.Q-cache.P+xi*W;
    next_cache=struct('mode',1,'P',P1,'Q',Q1,'V',V,'W',W);
    count=2;
end
[~,stopping]=ntcpf_kkt_test(X,G,tolerance);
if ~stopping.finite || ~stopping.feasible
    error('ntcpf_kkt_state:InvalidState','Final factors or gradient are nonfinite/infeasible.');
end
info=struct('extra_mttkrp',count,'gradient_evaluations',1, ...
    'used_final_mode_cache',~direct,'used_direct_residual',direct, ...
    'extra_reconstruction',0,'elapsed_time',toc(clock_start));
end
