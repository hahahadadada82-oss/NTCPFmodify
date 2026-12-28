function report = r4a_check(base_methods)
%R4A_CHECK Run meaningful small checks before the Class 1 timing experiment.
% Validates native-hook identity, continuous state at changed points, and
% online regularized objectives/KKT at the stored actual CP iterates.
% This is a correctness check, not evidence of performance improvement.
if nargin<1 || isempty(base_methods), base_methods={'GN','L-BFGS-B'}; end
if ischar(base_methods) || isstring(base_methods), base_methods=cellstr(base_methods); end
r4a_setup();
ids=r4a_method_ids(base_methods);
report=struct;
report.core=r4a_check_core();
report.window=r4a_check_window();
report.dependencies=r4a_dependencies(ids,true);
if any(strcmp(base_methods,'GN'))
    report.gn_hook=r4a_check_gn_hook();
end
if any(strcmp(base_methods,'L-BFGS-B'))
    report.lbfgsb_hook=r4a_check_lbfgsb();
end
saved_rng=rng; rng_guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(35512,'twister');
dimensions=[5,6,7]; rank=2;
truth=cell(1,3); initial=cell(1,3);
for n=1:3
    truth{n}=0.2+rand(dimensions(n),rank);
    initial{n}=0.2+rand(dimensions(n),rank);
end
Y=tensorForm(dimensions,truth{1},truth{2},truth{3});
% A visible ridge term catches adapters accidentally testing the data-only
% gradient; production Class 1 retains the paper's much smaller xi.
problem=r4_problem(Y,rank,0.07);
opts=struct('max_iters',4,'max_time',30,'stop_tolerance',0, ...
    'store_trace_factors',true,'trace',true,'halpern_safeguard',false);
checked=0; max_objective_error=0; max_kkt_error=0;
for j=1:numel(ids)
    spec=r4a_method_spec(ids{j});
    switch spec.base_method
        case 'GN', result=r4a_run_gn(problem,initial,opts,spec);
        case 'L-BFGS-B', result=r4a_run_lbfgsb(problem,initial,opts,spec);
    end
    assert(strcmp(result.method,spec.id),'R4A:Check','Method dispatch mismatch.');
    assert(result.metrics.finite && result.metrics.nonnegative,'R4A:Check', ...
        'A returned accepted point must have finite metrics and nonnegative factors.');
    trace=result.trace;
    assert(max(trace.iter)>=1,'R4A:Check','No whole-variable step was completed (%s).',spec.id);
    assert(all(diff(trace.t)>=0) && all(trace.is_accepted) && ...
        all(diff(trace.iter)>=0),'R4A:Check','Invalid accepted-point trace.');
    assert(isequal(trace.x(:,end),r4_pack(result.factors)), ...
        'R4A:Check','Final trace point differs from the returned factors.');
    assert(size(trace.x,2)==numel(trace.t),'R4A:Check','Trace point/value counts differ.');
    for k=1:size(trace.x,2)
        validation=r4_metrics(r4_unpack(trace.x(:,k),problem),problem);
        ef=abs(trace.F(k)-validation.objective)/max(1,abs(validation.objective));
        ek=abs(trace.kkt_rel(k)-validation.kkt_rel)/max(1,abs(validation.kkt_rel));
        max_objective_error=max(max_objective_error,ef);
        max_kkt_error=max(max_kkt_error,ek);
        assert(ef<1e-8 && ek<1e-8,'R4A:Check', ...
            'Stored F_xi or KKT differs from independent actual-point validation (%s).',spec.id);
    end
    assert(result.work.kkt_checks>=max(trace.iter)+1, ...
        'R4A:Check','An actual outer iterate was not checked for KKT.');
    checked=checked+1;
end
report.cp_traces=struct('passed',true,'checked_methods',checked, ...
    'max_relative_objective_error',max_objective_error, ...
    'max_relative_kkt_error',max_kkt_error,'validation_xi',problem.xi);
report.analysis=r4a_check_analysis();
report.passed=true;
fprintf('All requested checks passed. Class 1 performance has not been tested by this check.\n');
end
