function report = r4_check_kkt_cache()
%R4_CHECK_KKT_CACHE Independently verify final-point gradients and cache keys.
% Tiny dense checks use direct residuals and finite differences, never a
% publication-sized tensor or external solver.
r4_setup();
old_rng=rng; guard=onCleanup(@()rng(old_rng)); %#ok<NASGU>
rng(355124,'twister');
dims=[3,4,2]; rank_value=2; xi=1e-3;
Y=0.1+rand(dims);
X={0.2+rand(dims(1),rank_value),0.2+rand(dims(2),rank_value), ...
    0.2+rand(dims(3),rank_value)};
problem=r4_problem(Y,rank_value,xi);
[normY2,modes]=dim_norm_mode(Y);
[F,fit,cache,objective_info]=ntcpf_regobjective(normY2,modes,X{1},X{2},X{3},xi);
[G,stopping,next_cache,kkt_info]=ntcpf_kkt_state(modes,X,xi,cache,1e-6);
direct_gradient=direct_residual_gradient(X,problem);
gradient_error=norm(r4_pack(G)-r4_pack(direct_gradient))/max(1,norm(r4_pack(direct_gradient)));
assert(gradient_error<2e-12,'Cached gradient is not the gradient at the full final point.');
metrics=r4_metrics(X,problem);
assert(abs(F-metrics.objective)<1e-11*max(1,abs(F)) && ...
    abs(fit-metrics.fit)<1e-11*max(1,abs(fit)));
assert(abs(stopping.kkt_rel-metrics.kkt_rel)<1e-11*max(1,metrics.kkt_rel));
assert(objective_info.extra_mttkrp==1 && kkt_info.extra_mttkrp==2 && ...
    kkt_info.used_final_mode_cache && ~kkt_info.used_direct_residual);

% The finite difference uses only explicit tensor residuals, independently
% of the MTTKRP/Gram identities used by the cached path.
x=r4_pack(X); gfd=zeros(size(x)); step=1e-6;
for j=1:numel(x)
    delta=zeros(size(x)); delta(j)=step;
    gfd(j)=(direct_value(x+delta,problem)-direct_value(x-delta,problem))/(2*step);
end
finite_difference_error=norm(r4_pack(G)-gfd)/max(1,norm(gfd));
assert(finite_difference_error<2e-6,'Cached gradient failed the independent finite difference.');

% The final mode-3 products depend on U,V but not W. Changing only W must
% reuse them, while changing either preceding factor must be rejected.
changed_W=X; changed_W{3}=1.07*X{3};
[FW,~,cacheW,ow]=ntcpf_regobjective(normY2,modes, ...
    changed_W{1},changed_W{2},changed_W{3},xi,cache);
[GW,~,~,~]=ntcpf_kkt_state(modes,changed_W,xi,cacheW,0);
assert(ow.extra_mttkrp==0 && ow.used_cache);
assert(abs(FW-direct_value(r4_pack(changed_W),problem))<1e-11*max(1,abs(FW)));
assert(norm(r4_pack(GW)-r4_pack(direct_residual_gradient(changed_W,problem)))< ...
    2e-11*max(1,norm(r4_pack(GW))));
for n=1:2
    stale=X; stale{n}(1,1)=stale{n}(1,1)+0.125;
    expect_error(@()ntcpf_regobjective(normY2,modes,stale{1},stale{2},stale{3},xi,cache), ...
        'ntcpf_regobjective:StaleCache');
    expect_error(@()ntcpf_kkt_state(modes,stale,xi,cache,0),'ntcpf_kkt_state:StaleCache');
end

% Mode-1 products retained by full KKT evaluation can seed the next sweep.
% Their keys are V,W: changing U alone does not invalidate them.
[P,Q,reused]=ntcpf_first_products(modes,X,next_cache);
assert(reused && isequal(P,ntcpf_mode_rhs(1,modes,X{1},X{2},X{3})));
assert(norm(Q-(X{2}'*X{2}).*(X{3}'*X{3}),'fro')<1e-13);
changed_U=X; changed_U{1}=0.8*X{1};
[PU,QU,reused_U]=ntcpf_first_products(modes,changed_U,next_cache);
assert(reused_U && isequal(PU,P) && isequal(QU,Q));
for n=2:3
    changed=X; changed{n}(1,1)=changed{n}(1,1)+0.125;
    [freshP,freshQ,reused_changed]=ntcpf_first_products(modes,changed,next_cache);
    assert(~reused_changed,'A changed other factor failed to invalidate mode-1 reuse.');
    assert(isequal(freshP,ntcpf_mode_rhs(1,modes,changed{1},changed{2},changed{3})));
    expectedQ=(changed{2}'*changed{2}).*(changed{3}'*changed{3});
    assert(isequal(freshQ,expectedQ));
end

% Near exact fit, the objective's explicit residual is shared with all
% gradient blocks. This avoids losing small gradients to Gram cancellation.
nearY=r4_reconstruct(X)+1e-8*reshape(sin(1:prod(dims)),dims);
near_problem=r4_problem(nearY,rank_value,0);
[near_norm,near_modes]=dim_norm_mode(nearY);
[near_F,~,near_cache,near_objective]=ntcpf_regobjective(near_norm,near_modes, ...
    X{1},X{2},X{3},0);
[near_G,near_stop,near_next,near_info]=ntcpf_kkt_state(near_modes,X,0,near_cache,0);
near_direct=direct_residual_gradient(X,near_problem);
assert(near_objective.direct_residual && near_objective.extra_reconstruction==1);
assert(near_info.used_direct_residual && near_info.extra_mttkrp==3 && ...
    near_info.extra_reconstruction==0 && isempty(near_next));
assert(norm(r4_pack(near_direct))>1e-10, ...
    'Near-fit gradient must be nonzero for the cancellation check.');
assert(norm(r4_pack(near_G)-r4_pack(near_direct))<2e-12, ...
    'The shared explicit-residual gradient is inaccurate.');
near_metrics=r4_metrics(X,near_problem);
assert(abs(near_F-near_metrics.objective)<1e-20 && ...
    abs(near_stop.kkt_rel-near_metrics.kkt_rel)<2e-12);

report=struct('passed',true,'relative_gradient_error',gradient_error, ...
    'relative_finite_difference_error',finite_difference_error, ...
    'stale_mode3_rejected',true,'mode1_reuse_and_invalidation',true, ...
    'near_fit_direct_residual',true);
end

function G=direct_residual_gradient(X,problem)
residual=r4_reconstruct(X,problem)-problem.Y;
G=cell(1,problem.order);
for n=1:problem.order
    order=[n,1:n-1,n+1:problem.order];
    E=reshape(permute(residual,order),problem.dims(n),[]);
    other=[problem.order:-1:n+1,n-1:-1:1];
    G{n}=E*r4_khatri_rao(X,other)+problem.xi*X{n};
end
end

function F=direct_value(x,problem)
residual=r4_reconstruct(r4_unpack(x,problem),problem)-problem.Y;
F=0.5*sum(residual(:).^2)+0.5*problem.xi*sum(x(:).^2);
end

function expect_error(action,identifier)
caught=false;
try, action(); catch exception
    assert(strcmp(exception.identifier,identifier),'Unexpected cache error.');
    caught=true;
end
assert(caught,'A stale cache was not rejected.');
end
