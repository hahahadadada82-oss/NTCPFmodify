function report = r4_check_external(methods)
%R4_CHECK_EXTERNAL Small executable checks of installed external adapters.
% This is a smoke check, not a timing benchmark or a paper experiment.
% Both dependencies are required by default; a requested missing engine is
% an error. Pass {'L-BFGS-B'} or {'GN'} to check one installed engine.
if nargin < 1, methods = {'L-BFGS-B','GN'}; end
r4_dependencies(methods,true);
saved_rng = rng; rng_guard = onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(355124,'twister');
truth = {rand(4,2),rand(5,2),rand(3,2)};
Y = r4_reconstruct(truth);
problem = r4_problem(Y,2,1e-4);
U0 = {rand(4,2),rand(5,2),rand(3,2)};
initial = r4_metrics(U0,problem);
opts = struct('max_iters',60,'max_time',10,'gtol',1e-9, ...
    'ftol',1e-14,'xtol',1e-12,'stop_tolerance',1e-6, ...
    'trace',true,'store_trace_factors',true);
report = struct;
for k = 1:numel(methods)
    switch upper(methods{k})
        case 'L-BFGS-B'
            result = r4_run_lbfgsb(problem,U0,opts); name = 'LBFGSB';
        case 'GN'
            report.GN_product = r4_check_gn_product();
            result = r4_run_tensorlab_gn(problem,U0,opts); name = 'GN';
        otherwise
            error('R4:Methods','Only external engines are checked here.');
    end
    assert(result.metrics.finite && result.metrics.nonnegative, ...
        'An external solver returned nonfinite or infeasible factors.');
    assert(result.metrics.objective <= initial.objective+1e-10, ...
        'An external solver failed to reduce the common objective.');
    assert(all(diff(result.trace.t)>=0) && result.trace.t(1)>0, ...
        'Initial objective/gradient/KKT work must be included in the first timestamp.');
    assert(numel(result.trace.t)==numel(result.trace.F));
    assert(numel(result.trace.F)==numel(result.trace.fit));
    trace_check=r4_check_trace_factors(result,problem,U0);
    % Every logged value is an accepted/current point. Both official
    % engines use descent globalization on this common objective.
    assert(all(diff(result.trace.F)<=1e-9*max(1,initial.objective)), ...
        'A trial point appears in the accepted-iterate trace.');
    assert(abs(result.metrics.objective-result.trace.F(end)) <= ...
        1e-10*max(1,abs(result.metrics.objective)));
    assert(strcmp(result.details.stopping_rule,'projected_kkt_relative_v1'));
    assert(result.trace.kkt_rel(end)==result.stopping.relative_residual, ...
        'Untimed validation must not overwrite the timed KKT trace.');
    assert(strcmp(result.status,'stopping_tolerance')==result.stopping.satisfied, ...
        'Only the common KKT criterion can be reported as accuracy convergence.');
    if strcmp(name,'GN')
        assert(result.work.hessian_vector_products>0 && ...
            result.details.accepted_changes_observed>0, ...
            'GN did not take a step using its matrix-free model.');
        % Check the new native residual-gradient callback independently at
        % saved accepted points, including points before final validation.
        sample = unique(round(linspace(1,numel(result.trace.t),7)));
        for j = sample
            direct = r4_metrics(r4_unpack(result.trace.x(:,j),problem),problem);
            assert(abs(result.trace.kkt_rel(j)-direct.kkt_rel) <= ...
                1e-10*max(1,direct.kkt_rel), ...
                'Native GN gradient does not match the common KKT diagnostic.');
        end
    end
    report.(name) = struct('metrics',result.metrics,'status',result.status, ...
        'runtime',result.runtime,'iterations',result.work.iterations,'trace_check',trace_check);
end
report.passed = true;
disp(report);
end
