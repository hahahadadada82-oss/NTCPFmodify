function report = r4_check_kkt_external(methods)
%R4_CHECK_KKT_EXTERNAL Verify native adapter stopping and accepted-point caches.
% Requires the requested real installed engines; no optimizer is mocked.
% Checks initial-point stopping, a later KKT threshold crossing, disabled
% accuracy stopping, and GN's final residual reuse after MaxIter=1.
if nargin < 1, methods = {'L-BFGS-B','GN'}; end
r4_setup();
r4_dependencies(methods,true);
saved_rng = rng; rng_guard = onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(170451,'twister');
truth = {0.3+rand(4,2),0.3+rand(5,2),0.3+rand(3,2)};
problem = r4_problem(r4_reconstruct(truth),2,1e-4);
U0 = {0.1+rand(4,2),0.1+rand(5,2),0.1+rand(3,2)};
x0 = r4_pack(U0);
[~,g0,initial_aux] = r4_objective(x0,problem);
[~,initial] = ntcpf_kkt_test(x0,g0,0);
assert(initial.relative_residual>0 && isfinite(initial.relative_residual));
opts = struct('max_iters',8,'max_time',30,'stop_tolerance',0, ...
    'trace',true,'store_trace_factors',true, ...
    'gtol',1e100,'ftol',0.9,'xtol',0.9);
checks = repmat(struct('method','','initial_status','','crossing_status','', ...
    'crossing_iteration',NaN,'crossing_tolerance',NaN, ...
    'disabled_status','','final_residual_cache_checked',false),1,numel(methods));
for k = 1:numel(methods)
    method = methods{k};
    checks(k).method = method;

    % KKT is a condition on a point: an already qualifying initial point
    % stops at iteration zero, but its evaluation still consumes timed work.
    first_opts = opts;
    first_opts.stop_tolerance = 2*initial.relative_residual;
    first = run_one(problem,U0,first_opts,method);
    verify_result(first,problem,U0);
    assert(strcmp(first.status,'stopping_tolerance') && ...
        first.stopping.satisfied && first.trace.iter(end)==0);
    assert(isequal(r4_pack(first.factors),x0));
    assert(strcmp(first.details.native_status,'not_called'));
    assert(first.work.gradient_evals==1 && first.work.objective_evals==1);
    checks(k).initial_status = first.status;

    % With the common tolerance disabled, the legacy gtol/ftol/xtol values
    % above must not declare convergence or change the native trajectory.
    budget = run_one(problem,U0,opts,method);
    verify_result(budget,problem,U0);
    assert(~budget.stopping.enabled && ~budget.stopping.satisfied && ...
        ~strcmp(budget.status,'stopping_tolerance'));
    checks(k).disabled_status = budget.status;
    candidates = budget.trace.kkt_rel(budget.trace.iter>0);
    assert(~isempty(candidates) && min(candidates)<initial.relative_residual, ...
        'The tiny adapter check did not obtain a lower KKT residual.');

    % Select a threshold between the known initial residual and a genuine
    % accepted iterate. Re-running with that threshold must stop on its
    % first crossing, with no line-search/trust-region trials in the trace.
    crossing_opts = opts;
    crossing_opts.stop_tolerance = ...
        (initial.relative_residual+min(candidates))/2;
    crossing = run_one(problem,U0,crossing_opts,method);
    verify_result(crossing,problem,U0);
    assert(strcmp(crossing.status,'stopping_tolerance') && ...
        crossing.stopping.satisfied && crossing.trace.iter(end)>0);
    hit = find(crossing.trace.kkt_rel<=crossing_opts.stop_tolerance,1,'first');
    assert(~isempty(hit) && ...
        all(crossing.trace.iter(hit:end)==crossing.trace.iter(hit)), ...
        'An accepted outer step was taken after the first KKT crossing.');
    checks(k).crossing_status = crossing.status;
    checks(k).crossing_iteration = crossing.trace.iter(hit);
    checks(k).crossing_tolerance = crossing_opts.stop_tolerance;

    if strcmpi(method,'GN')
        % Tensorlab can finish at MaxIter immediately after accepting an
        % objective, before asking for JHF there. The adapter must compute
        % its gradient from that cached residual, not reconstruct again.
        last_opts = opts; last_opts.max_iters = 1;
        last = run_one(problem,U0,last_opts,method);
        verify_result(last,problem,U0);
        assert(last.trace.iter(end)==1 && last.work.gradient_evals==2);
        assert(last.work.known_common_mttkrp_calls==initial_aux.mttkrp_count);
        assert(last.work.reconstructions==initial_aux.reconstructions+ ...
            last.work.objective_evals-1, ...
            'Final KKT monitoring performed an extra tensor reconstruction.');
        checks(k).final_residual_cache_checked = true;
    end
end
report = struct('passed',true,'rule','projected_kkt_relative_v1','checks',checks);
disp(report);
end

function result = run_one(problem,U0,opts,method)
switch upper(method)
    case 'L-BFGS-B', result = r4_run_lbfgsb(problem,U0,opts);
    case 'GN', result = r4_run_tensorlab_gn(problem,U0,opts);
    otherwise, error('R4:Methods','Only L-BFGS-B and GN are checked here.');
end
end

function verify_result(result,problem,U0)
r4_check_trace_factors(result,problem,U0);
assert(strcmp(result.stopping.rule,'projected_kkt_relative_v1'));
assert(result.trace.t(1)>0 && result.trace.t(end)==result.runtime);
assert(result.trace.kkt_rel(end)==result.stopping.relative_residual, ...
    'Offline validation replaced the timed final KKT measurement.');
assert(strcmp(result.status,'stopping_tolerance')==result.stopping.satisfied);
for j = 1:numel(result.trace.t)
    x = result.trace.x(:,j);
    [~,g] = r4_objective(x,problem);
    [~,independent] = ntcpf_kkt_test(x,g,0);
    assert(abs(independent.relative_residual-result.trace.kkt_rel(j)) <= ...
        1e-9*max(1,independent.relative_residual), ...
        'An accepted-point trace has a mismatched gradient or KKT residual.');
end
end
