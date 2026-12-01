function report = r4_check_stopping(include_external)
%R4_CHECK_STOPPING Check one KKT rule at every actual outer point.
% false: all 21 built-in configurations; true: all 23, including the native
% external engines. Tiny deterministic checks, not publication experiments.
if nargin<1, include_external=false; end
r4_setup();

% Hand-computable orthant KKT cases distinguish boundary stationarity from
% an unconstrained gradient norm, and check normalization/zero handling.
[yes,s]=ntcpf_kkt_test([0;1],[2;0],1e-6);
assert(yes && s.kkt_abs==0 && s.kkt_rel==0 && s.checked);
[yes,s]=ntcpf_kkt_test([0;1],[-2;0],1e-6);
assert(~yes && s.kkt_abs==2 && s.kkt_rel==2);
[yes,s]=ntcpf_kkt_test([2;0],[1;3],0.5);
assert(yes && s.kkt_rel==0.5,'The common threshold must be inclusive.');
[yes,s]=ntcpf_kkt_test(0.1,0.01,0.02);
assert(yes && s.kkt_rel==0.01,'Normalize by max(1,norm(x)).');
[yes,s]=ntcpf_kkt_test([0;0],[2;3],1e-6);
assert(yes && s.factor_norm==0 && s.kkt_rel==0);
[yes,s]=ntcpf_kkt_test([-1;0],[0;0],1e6);
assert(~yes && ~s.feasible,'An infeasible point cannot pass KKT stopping.');
[yes,s]=ntcpf_kkt_test([1;0],[0;NaN],1e6);
assert(~yes && ~s.finite);
[yes,s]=ntcpf_kkt_test([2;0],[1;3],0);
assert(~yes && ~s.enabled && s.checked && s.kkt_rel==0.5, ...
    'Tolerance zero disables termination, not monitoring.');
[yes,s]=ntcpf_kkt_test({[2;0],1},{[1;3],0},0.5);
assert(yes && abs(s.kkt_rel-1/sqrt(5))<eps);

for class_id=1:10
    c=rr2_config('legacy-paper','paper',class_id);
    assert(c.stop_tolerance==1e-6 && c.kkt_target==1e-6 && c.max_iters==1000 && ...
        c.datasets==10 && c.starts==10 && c.inner_tolerance==0.1 && c.inner_iters==500 && ...
        strcmp(c.inner_solver,'ridge_ahals_norm_update_v1') && ...
        strcmp(c.inner_stopping_rule,'ahals_norm_update_ratio_v1') && ...
        strcmp(c.stopping_rule,'projected_kkt_relative_v1'));
    assert(numel(c.methods)==23,'Every class must expose the same 23 settings.');
    class_specs=r4_method_specs(c.methods,c.history);
    assert(nnz(strcmp({class_specs.family},'HC'))==1, ...
        'The formal comparison must run the HC trajectory only once.');
    assert(isequal({class_specs.display_id},c.methods) && any(strcmp(c.methods,'HC-N-BF')), ...
        'Every class must retain explicit N/E/R execution labels.');
end
default_options=r4_options();
assert(default_options.stop_tolerance==1e-6);

% The deliberately oversized initial factors give a positive initial KKT
% residual and a visible reduction on this small rank-one fitting problem.
Y=reshape(0.08+(1:8)/400,[2,2,2]);
problem=r4_problem(Y,1,1e-4);
U0={ones(2,1),ones(2,1),ones(2,1)};
methods=r4_method_ids(); specs=r4_method_specs(methods);
if ~include_external
    methods=methods(~[specs.is_external]); specs=r4_method_specs(methods);
end
r4_dependencies(methods,true);
cfg=r4_config('smoke'); cfg.max_time=Inf; cfg.max_iters=4;
cfg.inner_iters=3; cfg.store_trace_factors=true; cfg.trace=true;
cfg.halpern_safeguard=false; cfg.trace_objective=true; cfg.check_interval=50;
% These obsolete native tolerances must not replace the common criterion.
cfg.gtol=1e100; cfg.ftol=0.9; cfg.xtol=0.9;
initial=r4_metrics(U0,problem);
assert(initial.kkt_rel>0);
checks=repmat(struct('method','','initial_stop_iteration',NaN, ...
    'budget_status','','budget_iterations',0,'crossing_tolerance',NaN, ...
    'first_crossing_iteration',NaN,'noncheckpoint_stop_checked',false),1,numel(methods));
for k=1:numel(methods)
    method=methods{k}; checks(k).method=method;
    cfg.stop_tolerance=2*initial.kkt_rel;
    at_start=run_one(problem,U0,cfg,method);
    assert(strcmp(at_start.status,'stopping_tolerance') && at_start.stopping.satisfied);
    assert(at_start.trace.iter(end)==0 && isequal(r4_pack(at_start.factors),r4_pack(U0)), ...
        'A qualifying initial point must stop before any outer step.');
    r4_check_trace_factors(at_start,problem,U0);
    checks(k).initial_stop_iteration=0;

    cfg.stop_tolerance=0;
    budget=run_one(problem,U0,cfg,method);
    assert(~budget.stopping.satisfied && budget.stopping.checked && ...
        ~budget.stopping.enabled && ~strcmp(budget.status,'stopping_tolerance'));
    assert(all(isfinite(budget.trace.kkt_rel)),'Disabled termination lost KKT monitoring.');
    if ~specs(k).is_external
        assert(budget.trace.iter(end)==cfg.max_iters, ...
            'A built-in method stopped before the finite test budget.');
    else
        % A native exact-stagnation or machine safeguard is not a false
        % common-KKT success, and need not be forced past its own return.
        assert(budget.trace.iter(end)>0 && budget.trace.iter(end)<=cfg.max_iters);
    end
    r4_check_trace_factors(budget,problem,U0);
    checks(k).budget_status=budget.status;
    checks(k).budget_iterations=budget.trace.iter(end);

    [threshold,expected_iteration,expected_x]=crossing_target(budget.trace);
    cfg.stop_tolerance=threshold;
    stopped=run_one(problem,U0,cfg,method);
    assert_first_crossing(stopped,threshold,expected_iteration,expected_x,problem,U0);
    checks(k).crossing_tolerance=threshold;
    checks(k).first_crossing_iteration=expected_iteration;

    if specs(k).is_halpern
        % q=50 exceeds the whole four-step run. Neither a tolerance stop
        % nor the iteration budget may manufacture an acceptance check or
        % discard the actual point in favor of the initial checkpoint.
        guarded_cfg=cfg; guarded_cfg.halpern_safeguard=true;
        guarded=run_one(problem,U0,guarded_cfg,method);
        assert_first_crossing(guarded,threshold,expected_iteration,expected_x,problem,U0);
        assert(guarded.details.num_checks==0 && isempty(guarded.details.checkpoint_iters));
        assert(~guarded.details.returned_is_checkpoint && ...
            guarded.details.returned_iteration==expected_iteration);
        guarded_cfg.stop_tolerance=0;
        guarded_budget=run_one(problem,U0,guarded_cfg,method);
        assert(guarded_budget.trace.iter(end)==4 && guarded_budget.details.num_checks==0);
        assert(isempty(guarded_budget.details.checkpoint_iters) && ...
            ~guarded_budget.details.returned_is_checkpoint);
        assert(norm(r4_pack(guarded_budget.factors)-r4_pack(budget.factors))<1e-12);
        r4_check_trace_factors(guarded_budget,problem,U0);
        checks(k).noncheckpoint_stop_checked=true;
    end
end
report=struct('passed',true,'covered_methods',{methods}, ...
    'rule','projected_kkt_relative_v1','checks',checks);
disp(report);
end

function [threshold,iteration,x]=crossing_target(trace)
[iterations,index]=unique(trace.iter(:),'stable');
values=trace.kkt_rel(index);
positive=iterations>0;
assert(any(positive),'The short diagnostic produced no actual outer point.');
best=min(values(positive)); initial=values(1);
assert(best<initial-64*eps*max(1,initial), ...
    'The deterministic diagnostic must contain a KKT decrease before selecting a crossing target.');
threshold=best+0.5*(initial-best);
hit=find(values<=threshold,1,'first');
assert(hit>1 && all(values(1:hit-1)>threshold));
iteration=iterations(hit); x=trace.x(:,index(hit));
end

function assert_first_crossing(result,threshold,iteration,expected_x,problem,U0)
assert(strcmp(result.status,'stopping_tolerance') && result.stopping.satisfied);
assert(result.stopping.tolerance==threshold && result.trace.iter(end)==iteration, ...
    'The solver did not stop at the first actual KKT threshold crossing.');
earlier=result.trace.iter<iteration;
assert(all(result.trace.kkt_rel(earlier)>threshold) && result.trace.kkt_rel(end)<=threshold);
assert(norm(r4_pack(result.factors)-expected_x)<=1e-10*max(1,norm(expected_x)), ...
    'The returned point is not the point at which KKT stopping was detected.');
r4_check_trace_factors(result,problem,U0);
end

function result=run_one(problem,U0,cfg,method)
switch method
    case 'L-BFGS-B', result=r4_run_lbfgsb(problem,U0,cfg);
    case 'GN', result=r4_run_tensorlab_gn(problem,U0,cfg);
    otherwise, result=r4_run_block(problem,U0,cfg,method);
end
end
