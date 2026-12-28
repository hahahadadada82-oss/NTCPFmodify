function report = r4_check_trace_factors(result,problem,U0)
%R4_CHECK_TRACE_FACTORS Independent snapshot/trace alignment check for smoke tests.
% Reconstruct EVERY saved point and independently evaluate its residual and
% full projected-gradient KKT value. Intermediate non-checkpoint points are
% actual iterates too; final duplicate records retain the timed online value.
tr=result.trace; count=numel(tr.t);
assert(all(isfield(tr,{'x','iter','F','fit','kkt_rel','is_accepted'})), ...
    'R4:TraceCheck','Run the adapter with store_trace_factors=true.');
assert(isequal(size(tr.x),[numel(r4_pack(U0)),count]),'Snapshot dimensions disagree.');
assert(numel(tr.F)==count && numel(tr.fit)==count && numel(tr.iter)==count && ...
    numel(tr.kkt_rel)==count && numel(tr.is_accepted)==count, ...
    'Trace fields have inconsistent lengths.');
assert(all(tr.is_accepted) && all(diff(tr.iter)>=0) && all(diff(tr.t)>=0));
assert(all(isfinite(tr.kkt_rel)) && all(tr.kkt_rel>=0));
assert(isequal(reshape(unique(tr.iter),1,[]),0:tr.iter(end)), ...
    'The trace omits an actual outer point or labels a trial point as an iterate.');
assert(isequal(tr.x(:,1),r4_pack(U0)),'Initial snapshot differs from shared U0.');
assert(isequal(tr.x(:,end),r4_pack(result.factors)),'Final snapshot is not the returned point.');
assert(all(isfinite(tr.x(:))) && all(tr.x(:)>=0),'An accepted snapshot is infeasible/nonfinite.');
if isfield(result,'method_spec') && result.method_spec.is_halpern && ...
        isfield(result,'halpern_safeguard') && ~result.halpern_safeguard
    assert(strcmp(result.acceptance_mode,'halpern_unchecked'));
    assert(result.details.num_checks==0 && result.details.num_rollbacks==0 && ...
        result.details.reference_mttkrp==0 && result.details.reference_time==0);
end
max_objective_error=0; max_kkt_error=0;
for j=1:count
    factors=r4_unpack(tr.x(:,j),problem);
    direct=r4_metrics(factors,problem);
    bound=1e-10*max([1,problem.normY2,abs(direct.objective)]);
    assert(abs(tr.fit(j)-direct.fit)<=bound,'Stored factor does not match recorded data fit.');
    assert(abs(tr.F(j)-direct.objective)<=bound,'Stored factor does not match recorded objective.');
    % Products such as U*Q-P can cancel. Bound their roundoff at the scale
    % of the full gradient terms, rather than relaxing accuracy according
    % only to the final (possibly tiny) projected-gradient residual.
    factor_norms=cellfun(@(A)norm(A,'fro'),factors);
    gradient_scales=zeros(1,problem.order);
    for n=1:problem.order
        others=prod(factor_norms([1:n-1,n+1:problem.order]));
        gradient_scales(n)=factor_norms(n)*others^2+sqrt(problem.normY2)*others+ ...
            problem.xi*factor_norms(n);
    end
    kkt_bound=512*eps*max(1,norm(gradient_scales))/max(1,norm(tr.x(:,j)))+ ...
        1e-11*max(1,direct.kkt_rel);
    assert(abs(tr.kkt_rel(j)-direct.kkt_rel)<=kkt_bound, ...
        'Online KKT does not belong to the saved complete outer point.');
    if j>1 && tr.iter(j)==tr.iter(j-1)
        assert(isequal(tr.x(:,j),tr.x(:,j-1)), ...
            'Repeated iteration labels contain different accepted points.');
    end
    max_objective_error=max(max_objective_error,abs(tr.F(j)-direct.objective));
    max_kkt_error=max(max_kkt_error,abs(tr.kkt_rel(j)-direct.kkt_rel));
end
assert(strcmp(result.stopping.rule,'projected_kkt_relative_v1') && result.stopping.checked);
assert(abs(result.stopping.relative_residual-tr.kkt_rel(end))<= ...
    16*eps*max(1,tr.kkt_rel(end)),'The stop decision and final online record disagree.');
if result.stopping.satisfied
    assert(result.stopping.enabled && tr.kkt_rel(end)<=result.stopping.tolerance);
end
report=struct('passed',true,'records',count,'directly_checked_records',1:count, ...
    'max_objective_error',max_objective_error,'max_kkt_error',max_kkt_error);
end
