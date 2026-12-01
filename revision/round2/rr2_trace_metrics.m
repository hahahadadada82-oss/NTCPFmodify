function result = rr2_trace_metrics(result,problem,true_factors)
%RR2_TRACE_METRICS Validate actual accepted snapshots after solver timing.
% Adds independent *_direct fitting/KKT and factor traces. Online KKT fields
% remain unchanged and alone determine the timed KKT target profile.
% No accepted point is synthesized and no optimizer update is performed.
% Snapshot logging time remains in runtime; offline metric time is separate.
if nargin<3, true_factors={}; end
assert(isfield(result,'trace') && all(isfield(result.trace,{'x','t','iter','fit','F'})), ...
    'Enable store_trace_factors before running the median diagnostic.');
tr=result.trace; n=numel(tr.t);
assert(size(tr.x,1)==numel(r4_pack(result.factors)) && size(tr.x,2)==n && ...
    numel(tr.iter)==n && numel(tr.fit)==n && numel(tr.F)==n, ...
    'Accepted snapshots and trace arrays have different lengths.');
assert(isequaln(tr.x(:,end),r4_pack(result.factors)), ...
    'Final snapshot does not equal the actual returned factors.');
assert(all(diff(tr.t(:))>=0) && all(diff(tr.iter(:))>=0), ...
    'Accepted time/iteration records must be monotone.');
if isfield(tr,'is_accepted')
    assert(numel(tr.is_accepted)==n && all(tr.is_accepted(:)), ...
        'Median diagnostics accept only verified accepted snapshots.');
end
metric_clock=tic;
names={'fit_direct','F_direct','relative_residual_direct','kkt_rel_direct','kkt_abs_direct', ...
    'factor_direction_error','factor_weight_error','factor_error_legacy'};
for k=1:numel(names), tr.(names{k})=NaN(size(tr.t)); end
for field={'kkt_rel','kkt_abs'}
    if isfield(tr,field{1})
        assert(numel(tr.(field{1}))==n,'Online KKT and snapshot record counts differ.');
    else
        tr.(field{1})=NaN(size(tr.t)); % unavailable online, never backfilled offline
    end
end
tr.snapshot_finite=false(size(tr.t)); tr.snapshot_feasible=false(size(tr.t));
tr.factor_directions_defined=false(size(tr.t));
for k=1:n
    x=tr.x(:,k);
    tr.snapshot_finite(k)=isreal(x) && all(isfinite(x));
    tr.snapshot_feasible(k)=tr.snapshot_finite(k) && all(x>=0);
    if ~tr.snapshot_finite(k), continue; end
    U=r4_unpack(x,problem);
    checked=r4_metrics(U,problem);
    tr.fit_direct(k)=checked.fit;
    tr.F_direct(k)=checked.objective;
    tr.relative_residual_direct(k)=checked.relerr;
    tr.kkt_rel_direct(k)=checked.kkt_rel;
    tr.kkt_abs_direct(k)=checked.kkt_abs;
    if ~isempty(true_factors)
        recovery=r4_factor_error(U,true_factors);
        tr.factor_direction_error(k)=recovery.direction_error;
        tr.factor_weight_error(k)=recovery.weight_error;
        tr.factor_directions_defined(k)=recovery.no_zero_columns;
        % Retain the original paper's independent-per-mode matching only as
        % an explicitly labelled legacy metric. Shared matching above is the
        % CP-consistent recovery measure for the revised accuracy analysis.
        legacy=computeE(U{1},U{2},U{3},true_factors{1},true_factors{2},true_factors{3});
        assert(isscalar(legacy),'Single-snapshot legacy factor error must be scalar.');
        tr.factor_error_legacy(k)=legacy;
    end
end
tr.is_accepted=true(size(tr.t));
% Keep solver-observed objectives for reproducibility, and make the source
% of direct postprocessed quantities explicit. Do not modify timestamps.
result.trace=rmfield(tr,'x');
result.trace_postprocessing_time=toc(metric_clock);
result.details.trace_metrics_policy=[ ...
    'Direct residual, regularized KKT and factor metrics evaluated offline at stored accepted snapshots. ', ...
    'Original trace.fit/trace.F/trace.kkt_rel/trace.kkt_abs and solver timestamps retained; *_direct fields are independent validation. ', ...
    'Offline KKT validation never overwrites timed online KKT or establishes an earlier target hit. ', ...
    'Snapshot logging overhead remains in runtime; trace_postprocessing_time is separate. ', ...
    'Legacy e uses independent permutations per mode; direction/weight errors use one shared permutation.'];
result.details.trace_snapshot_count=n;
result.details.trace_snapshots_retained=false;
end
