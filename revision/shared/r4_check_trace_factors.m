function report = r4_check_trace_factors(result,problem,U0)
%R4_CHECK_TRACE_FACTORS Independent snapshot/trace alignment check for smoke tests.
% Reconstruct sampled saved points and compare their direct residual with the
% recorded value. This checks accepted indexing, not only array dimensions.
tr=result.trace; count=numel(tr.t);
assert(all(isfield(tr,{'x','iter','F','fit','is_accepted'})), ...
    'R4:TraceCheck','Run the adapter with store_trace_factors=true.');
assert(isequal(size(tr.x),[numel(r4_pack(U0)),count]),'Snapshot dimensions disagree.');
assert(numel(tr.F)==count && numel(tr.fit)==count && numel(tr.iter)==count && ...
    numel(tr.is_accepted)==count,'Trace fields have inconsistent lengths.');
assert(all(tr.is_accepted) && all(diff(tr.iter)>=0) && all(diff(tr.t)>=0));
assert(isequal(tr.x(:,1),r4_pack(U0)),'Initial snapshot differs from shared U0.');
assert(isequal(tr.x(:,end),r4_pack(result.factors)),'Final snapshot is not the returned point.');
assert(all(isfinite(tr.x(:))) && all(tr.x(:)>=0),'An accepted snapshot is infeasible/nonfinite.');
if isfield(result,'method_spec') && result.method_spec.is_halpern && ...
        isfield(result,'halpern_safeguard') && ~result.halpern_safeguard
    assert(strcmp(result.acceptance_mode,'halpern_unchecked'));
    assert(result.details.num_checks==0 && result.details.num_rollbacks==0 && ...
        result.details.reference_mttkrp==0 && result.details.reference_time==0);
end
sample=unique(round(linspace(1,count,min(count,7))));
for j=sample
    direct=r4_metrics(r4_unpack(tr.x(:,j),problem),problem);
    bound=1e-10*max([1,problem.normY2,abs(direct.objective)]);
    assert(abs(tr.fit(j)-direct.fit)<=bound,'Stored factor does not match recorded data fit.');
    assert(abs(tr.F(j)-direct.objective)<=bound,'Stored factor does not match recorded objective.');
end
report=struct('passed',true,'records',count,'directly_checked_records',sample);
end
