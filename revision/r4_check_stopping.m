function report = r4_check_stopping(include_external)
%R4_CHECK_STOPPING Check paper formula and its actual solver dispatch.
% r4_check_stopping(false): independent formula cases and ten block methods.
% r4_check_stopping(true): also require and execute both external engines.
% Uses tiny problems, not publication experiments. No performance claims.
if nargin<1, include_external=false; end
r4_setup();
saved_rng=rng; rng_guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>

% Exact hand-computable cases distinguish the paper denominators, AND
% condition, inclusive threshold and zero handling from the old formulas.
[yes,s]=ntcpf_stopping_test({2,2},{1,2},2,1,0.5);
assert(yes && s.relative_fit_change==0.5 && ...
    isequal(s.relative_factor_changes,[0.5,0]), ...
    'Use current denominators and <= at the tolerance boundary.');
[yes,s]=ntcpf_stopping_test({0.1,1},{0.2,1},1e-5,2e-5,0.2);
assert(~yes && abs(s.max_change-1)<1e-14, ...
    'Do not replace small current denominators by max(1,denominator).');
[yes,~]=ntcpf_stopping_test({1,1},{2,1},1,1,0.1);
assert(~yes,'Small objective change alone must not stop.');
[yes,~]=ntcpf_stopping_test({1,1},{1,1},1,2,0.1);
assert(~yes,'Small factor changes alone must not stop.');
[yes,s]=ntcpf_stopping_test({0,1},{0,1},0,0,1e-8);
assert(yes && s.max_change==0,'An unchanged exact fit/zero factor must be defined.');
[yes,s]=ntcpf_stopping_test({0,1},{1,1},0,1,1e-8);
assert(~yes && isinf(s.max_change),'A nonzero change into zero needs another iterate.');
[yes,s]=ntcpf_stopping_test({1,1},{1,1},1,1,0);
assert(~yes && ~s.enabled,'Tolerance zero must disable accuracy stopping.');
[yes,s]=ntcpf_stopping_test({1,1},{},1,[],1e-8);
assert(~yes && ~s.checked,'The initial point is not an accepted outer step.');
[~,a]=ntcpf_stopping_test({2,2},{1,2},2,1,0.5);
[~,b]=ntcpf_stopping_test({2,2},{1,2},4,2,0.5);
assert(a.relative_fit_change==b.relative_fit_change, ...
    'Half and full squared residuals must yield the same relative change.');
% Constrained stationarity allows a positive gradient at a zero variable.
x=[0;1]; gradient=[2;0];
assert(norm(x-max(0,x-gradient))==0 && norm(gradient)>0);
gradient=[-2;0]; assert(norm(x-max(0,x-gradient))>0);

for class_id=1:10
    c=rr2_config('legacy-paper','paper',class_id);
    expected=1e-8; cap=1000;
    if class_id<=2, expected=1e-6; cap=5000; end
    assert(c.stop_tolerance==expected && c.max_iters==cap && ...
        strcmp(c.stopping_rule,'paper_relative_changes_v1'));
end

rng(91352,'twister');
Y=0.2+rand(4,5,3); % Generic non-exact rank-two fit avoids a zero denominator.
problem=r4_problem(Y,2,1e-4);
U0={0.2+rand(4,2),0.2+rand(5,2),0.2+rand(3,2)};
methods=r4_method_ids();
if ~include_external, methods=methods(1:10); end
r4_dependencies(methods,true);
cfg=r4_config('smoke'); cfg.max_time=20; cfg.max_iters=6;
cfg.inner_iters=5; cfg.store_trace_factors=true;
cfg.halpern_safeguard=false; cfg.trace_objective=true;
cfg.check_interval=5; % The shared stop must still be checked at iteration 1.
% Huge legacy thresholds would stop the old external adapters immediately.
% They must now be diagnostic/ignored settings for every method.
cfg.gtol=1e100; cfg.ftol=0.9; cfg.xtol=0.9;
checks=repmat(struct('method','','first_step_status','', ...
    'budget_status','','budget_iterations',0),1,numel(methods));
for k=1:numel(methods)
    cfg.stop_tolerance=1e3; cfg.max_iters=6;
    result=run_one(problem,U0,cfg,methods{k});
    assert(strcmp(result.status,'stopping_tolerance') && result.stopping.satisfied, ...
        'A method did not use the common outer criterion.');
    assert(result.trace.iter(end)==1, ...
        'Common stop must be checked after the first actual accepted outer step.');
    assert(~isequal(r4_pack(result.factors),r4_pack(U0)), ...
        'An initial-point diagnostic was mistaken for an outer step.');
    assert(result.stopping.tolerance==cfg.stop_tolerance);
    r4_check_trace_factors(result,problem,U0);
    checks(k).method=methods{k}; checks(k).first_step_status=result.status;

    cfg.stop_tolerance=0; cfg.max_iters=2;
    budget=run_one(problem,U0,cfg,methods{k});
    assert(~budget.stopping.satisfied && ~strcmp(budget.status,'stopping_tolerance'), ...
        'A disabled common stopping test terminated a budget diagnostic.');
    assert(budget.trace.iter(end)==2, ...
        'Legacy gtol/ftol/xtol unexpectedly stopped a method before the common budget.');
    checks(k).budget_status=budget.status;
    checks(k).budget_iterations=budget.trace.iter(end);
end
report=struct('passed',true,'covered_methods',{methods}, ...
    'rule','paper_relative_changes_v1','checks',checks);
disp(report);
end

function result=run_one(problem,U0,cfg,method)
switch method
    case 'L-BFGS-B', result=r4_run_lbfgsb(problem,U0,cfg);
    case 'GN', result=r4_run_tensorlab_gn(problem,U0,cfg);
    otherwise, result=r4_run_block(problem,U0,cfg,method);
end
end
