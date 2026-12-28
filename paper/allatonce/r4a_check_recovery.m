function report = r4a_check_recovery(base_methods)
%R4A_CHECK_RECOVERY Validate certified continuation after native exits.
% r4a_check_recovery() or r4a_check_recovery(true) checks GN and L-BFGS-B.
% A cell of base names selects installed adapters. This small deterministic
% correctness check is not an experiment or evidence of convergence speed.
% The internal fault hook covers failure before a first native step, inside
% an open window, and immediately after a scheduled checkpoint.
if nargin<1 || isempty(base_methods) || isequal(base_methods,true)
    base_methods={'GN','L-BFGS-B'};
elseif ischar(base_methods) || isstring(base_methods)
    base_methods=cellstr(base_methods);
end
assert(iscell(base_methods) && ~isempty(base_methods), ...
    'R4A:CheckRecovery','Pass true or a nonempty cell of GN/L-BFGS-B base names.');
for b=1:numel(base_methods)
    value=base_methods{b};
    assert((ischar(value) && isrow(value)) || (isstring(value) && isscalar(value)), ...
        'R4A:CheckRecovery','Each requested base must be GN or L-BFGS-B.');
    base_methods{b}=upper(strtrim(char(value)));
end
assert(all(ismember(base_methods,{'GN','L-BFGS-B'})), ...
    'R4A:CheckRecovery','Each requested base must be GN or L-BFGS-B.');
base_methods=unique(base_methods,'stable');
r4a_setup();
r4a_dependencies(base_methods,true);
saved_rng=rng; rng_guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(35512,'twister'); dimensions=[5,6,7]; rank=2;
truth=cell(1,3); initial=cell(1,3);
for n=1:3
    truth{n}=0.2+rand(dimensions(n),rank);
    initial{n}=0.2+rand(dimensions(n),rank);
end
Y=tensorForm(dimensions,truth{1},truth{2},truth{3});
problem=r4_problem(Y,rank,0.07);
opts=struct('max_iters',6,'max_time',30,'stop_tolerance',0, ...
    'store_trace_factors',true,'trace',true,'halpern_safeguard',true, ...
    'window_reference','certified_pg','check_interval',4);
report=struct('passed',false,'native_executed',false,'base_methods',{base_methods}, ...
    'num_cases',0,'native_runs',0,'recovered_runs',0,'validation_xi',problem.xi, ...
    'max_relative_objective_error',0,'max_relative_fit_error',0, ...
    'max_relative_gradient_error',0,'max_relative_kkt_error',0, ...
    'max_relative_certificate_error',0);
for b=1:numel(base_methods)
    base=base_methods{b}; method=[base,'-HC-N-BF'];
    for after=[0,2,4]
        current=opts; current.test_native_exit_after=after;
        result=run_native(problem,initial,current,method);
        [errors,points]=check_actual_points(result,problem);
        report=record_errors(report,errors);
        assert(strcmp(result.status,'iteration_limit') && ...
            result.work.iterations==opts.max_iters && max(result.trace.iter)==opts.max_iters, ...
            'R4A:CheckRecovery','Recovery ended before the shared outer cap (%s, %s).', ...
            method,result.status);
        assert(strcmp(result.details.native_exit_reason,'native_test_exit') && ...
            result.work.native_iterations==after && ...
            result.details.native_accepted_steps==after, ...
            'R4A:CheckRecovery','The requested native exit was not reached (%s, after %d).',method,after);
        assert(result.work.native_recovery_entries==1 && ...
            result.work.recovery_checkpoints==opts.max_iters-after && ...
            result.work.halpern_calls==after && ...
            result.work.kkt_checks==opts.max_iters+1, ...
            'R4A:CheckRecovery','Recovery work was lost or counted as native/Halpern work.');
        native_history=result.details;
        if strcmp(base,'GN')
            native_iterations=native_history.history.native_iteration;
        else
            native_iterations=native_history.halpern_history.iteration;
        end
        assert(isequal(native_iterations(:),(1:after)'), ...
            'R4A:CheckRecovery','A PG continuation point entered the native Halpern history.');
        certificate_error=check_recovery_windows(result,problem,points,after,opts);
        report.max_relative_certificate_error=max(report.max_relative_certificate_error,certificate_error);
        report.num_cases=report.num_cases+1;
        report.native_runs=report.native_runs+1;
        report.recovered_runs=report.recovered_runs+1;
        report.native_executed=report.native_executed || after>0;
    end

    % Disabling the outer safeguard leaves the recognized native exit as
    % the final status; a plain baseline never enters certified recovery.
    unchecked=opts; unchecked.halpern_safeguard=false;
    unchecked.test_native_exit_after=2;
    result=run_native(problem,initial,unchecked,method);
    [errors,~]=check_actual_points(result,problem); report=record_errors(report,errors);
    check_no_recovery(result,'native_test_exit',2);
    baseline=opts; baseline.test_native_exit_after=0;
    result=run_native(problem,initial,baseline,base);
    [errors,~]=check_actual_points(result,problem); report=record_errors(report,errors);
    check_no_recovery(result,'native_test_exit',0);
    report.num_cases=report.num_cases+2; report.native_runs=report.native_runs+2;

    % The initial objective consumes this deliberately exhausted clock.
    % Neither the fault hook nor PG recovery is allowed to extend it.
    expired=opts; expired.test_native_exit_after=0; expired.max_time=realmin;
    result=run_native(problem,initial,expired,method);
    [errors,~]=check_actual_points(result,problem); report=record_errors(report,errors);
    check_no_recovery(result,'time_limit',0);
    report.num_cases=report.num_cases+1; report.native_runs=report.native_runs+1;

    invalid=opts; invalid.test_native_exit_after=0; invalid.store_trace_factors=false;
    expect_error(@()run_native(problem,initial,invalid,method),'R4A:TestOptions');
    report.num_cases=report.num_cases+1;
end
report.passed=true;
fprintf('Certified native-recovery checks passed: %d cases, %d solver runs; no performance claim.\n', ...
    report.num_cases,report.native_runs);
end

function result=run_native(problem,initial,opts,id)
spec=r4a_method_spec(id);
switch spec.base_method
    case 'GN', result=r4a_run_gn(problem,initial,opts,spec);
    case 'L-BFGS-B', result=r4a_run_lbfgsb(problem,initial,opts,spec);
end
end

function [errors,points]=check_actual_points(result,problem)
trace=result.trace; last=max(trace.iter); count=numel(trace.iter);
assert(result.metrics.finite && result.metrics.nonnegative && ...
    all(trace.is_accepted) && all(diff(trace.t)>=0) && all(diff(trace.iter)>=0), ...
    'R4A:CheckRecovery','Invalid actual-point trace.');
assert(isequal(unique(trace.iter(:)),(0:last)') && ...
    size(trace.x,2)==count && numel(trace.event_type)==count && ...
    isequal(trace.x(:,end),r4_pack(result.factors)), ...
    'R4A:CheckRecovery','An actual point is missing or differs from the returned factors.');
points=struct('x',zeros(problem.nvars,last+1),'g',zeros(problem.nvars,last+1), ...
    'F',zeros(last+1,1),'fit',zeros(last+1,1),'kkt',zeros(last+1,1));
errors=struct('objective',0,'fit',0,'gradient',0,'kkt',0);
for row=1:count
    x=trace.x(:,row); index=trace.iter(row)+1;
    assert(all(isfinite(x)) && all(x>=0),'R4A:CheckRecovery','An actual point is infeasible/nonfinite.');
    [F,g,fit,kkt]=direct_values(x,problem);
    [online_F,online_g,aux]=r4_objective(x,problem);
    errors.objective=max([errors.objective,relative_error(trace.F(row),F),relative_error(online_F,F)]);
    errors.fit=max([errors.fit,relative_error(trace.fit(row),fit),relative_error(aux.fit,fit)]);
    errors.gradient=max(errors.gradient,norm(online_g-g)/max(1,norm(g)));
    errors.kkt=max(errors.kkt,relative_error(trace.kkt_rel(row),kkt));
    assert(max([errors.objective,errors.fit,errors.gradient,errors.kkt])<1e-8, ...
        'R4A:CheckRecovery','Stored F/fit/KKT or the common gradient disagrees with direct CP validation.');
    if row>1 && trace.iter(row)==trace.iter(row-1)
        assert(trace.iter(row)==last && isequal(x,trace.x(:,row-1)) && ...
            strcmp(trace.event_type{row},trace.event_type{row-1}) && ...
            trace.is_checkpoint(row)==trace.is_checkpoint(row-1), ...
            'R4A:CheckRecovery','A terminal trace duplicate changed the actual point/event.');
    end
    points.x(:,index)=x; points.g(:,index)=g;
    points.F(index)=F; points.fit(index)=fit; points.kkt(index)=kkt;
end
assert(result.work.kkt_checks==last+1 && result.work.iterations==last, ...
    'R4A:CheckRecovery','Every actual point must receive exactly one common KKT check.');
assert(~result.stopping.satisfied,'R4A:CheckRecovery','Zero tolerance must disable accuracy termination.');
close_value(result.metrics.objective,points.F(end));
close_value(result.metrics.fit,points.fit(end));
close_value(result.stopping.relative_residual,points.kkt(end));
if strcmp(result.method_spec.base_method,'L-BFGS-B')
    check_native_statistics(result);
end
end

function check_native_statistics(result)
summary=result.details.native_state_summary; work=result.work;
assert(summary.available==result.details.native_output_available && ...
    work.native_callback_calls==work.native_objective_callbacks+work.native_accept_callbacks, ...
    'R4A:CheckRecovery','Native statistics availability/callback counts are inconsistent.');
% Every test here either throws before/in a native callback or exhausts
% the clock before the MEX. None returned a native statistics structure.
assert(~summary.available && work.native_internal_calls==work.native_callback_calls, ...
    'R4A:CheckRecovery','A missing MEX output was represented as observed native statistics.');
for name={'task','iterations','internal_calls','changed_steps','skipped_updates', ...
        'memory_pairs','native_updates','stopped_by_hook'}
    assert(isnan(summary.(name{1})) && isnan(result.details.native_output.(name{1})), ...
        'R4A:CheckRecovery','An unavailable native state counter was represented as a measured zero.');
end
if strcmp(result.details.native_exit_reason,'native_test_exit')
    expected_callbacks=work.native_iterations+double(work.native_iterations>0);
    assert(work.native_accept_callbacks==expected_callbacks, ...
        'R4A:CheckRecovery','Native accepted-callback count includes PG recovery or misses the thrown callback.');
    if work.native_iterations==0
        assert(work.native_callback_calls==0);
    else
        assert(work.native_objective_callbacks>0);
    end
end
end

function max_error=check_recovery_windows(result,problem,points,after,opts)
history=result.details.window_history; events=result.details.recovery_events;
theta=result.details.safeguard_decrease_fraction;
assert(theta==result.safeguard_decrease_fraction && ...
    all(history.safeguard_decrease_fraction==theta), ...
    'R4A:CheckRecovery','The recovery history lost its configured safeguard fraction.');
scheduled=(opts.check_interval:opts.check_interval:after)';
recovered=(after+1:opts.max_iters)'; expected=[scheduled;recovered];
sources=[0;expected(1:end-1)]; count=numel(expected); max_error=0;
assert(isequal(history.iteration(:),expected) && ...
    isequal(history.checkpoint_iteration(:),sources) && ...
    isequal(result.details.checkpoint_iters(:),[0;expected]) && ...
    result.details.returned_is_checkpoint, ...
    'R4A:CheckRecovery','Recovery did not finish the expected checkpoint windows.');
assert(all(expected-sources>=1 & expected-sources<=opts.check_interval), ...
    'R4A:CheckRecovery','A completed recovery window exceeds q actual transitions.');
assert(result.work.window_checks==count && ...
    result.work.window_rejections==sum(~history.kept_candidate) && ...
    result.work.reference_certifications==count && ...
    result.work.reference_pg_evaluations==sum(history.reference_pg_objective_evals) && ...
    result.work.reference_backtracks==sum(history.reference_backtracks), ...
    'R4A:CheckRecovery','Window/certificate work does not match the completed history.');
assert(result.work.reference_native_certified==sum(strcmp(history.reference_source,'native')) && ...
    result.work.reference_pg_fallbacks==sum(strcmp(history.reference_source,'projected_gradient')), ...
    'R4A:CheckRecovery','Native and PG reference counters disagree with their sources.');
assert(isequal(events.iteration(:),recovered) && ...
    isequal(events.source_checkpoint(:),[floor(after/opts.check_interval)*opts.check_interval;recovered(1:end-1)]) && ...
    strcmp(events.trigger{1},'native_test_exit') && ...
    all(strcmp(events.trigger(2:end),'pg_continuation')), ...
    'R4A:CheckRecovery','The recovery trigger or source checkpoint was lost.');
early=false(numel(recovered),1);
early(1)=recovered(1)-events.source_checkpoint(1)<opts.check_interval;
assert(isequal(events.early_window(:),early),'R4A:CheckRecovery','Early-window labels are incorrect.');
for j=1:count
    source=sources(j); target=expected(j); z=points.x(:,source+1); gz=points.g(:,source+1);
    alpha=history.reference_alpha(j); backtracks=history.reference_backtracks(j);
    assert(history.reference_certified(j) && alpha>0 && alpha<=1 && ...
        backtracks>=0 && backtracks==floor(backtracks) && alpha==2^(-backtracks), ...
        'R4A:CheckRecovery','A reference has an invalid projected-gradient certificate.');
    required=0.5*(norm(min(z,alpha*gz))/sqrt(alpha))^2;
    residual=norm(min(z,gz));
    observed=history.checkpoint_F(j)-history.reference_F(j);
    max_error=max([max_error,relative_error(history.reference_required_decrease(j),required), ...
        relative_error(history.reference_residual_norm(j),residual)]);
    close_value(history.checkpoint_F(j),points.F(source+1));
    close_value(history.actual_F(j),points.F(target+1));
    close_value(history.reference_observed_decrease(j),observed);
    [actual_passes,~]=r4a_window_decision(history.checkpoint_F(j), ...
        history.reference_F(j),history.actual_F(j),theta);
    assert(max_error<1e-8 && observed>=history.reference_required_decrease(j) && actual_passes, ...
        'R4A:CheckRecovery','A reference or checkpoint failed its required progress.');
    [keep,threshold]=r4a_window_decision(history.checkpoint_F(j), ...
        history.reference_F(j),history.candidate_F(j),theta);
    assert(keep==history.kept_candidate(j)); close_value(history.threshold_F(j),threshold);
    chosen_F=history.reference_F(j);
    if keep, chosen_F=history.candidate_F(j); end
    close_value(history.actual_F(j),chosen_F);
    if target<=after
        expected_event='scheduled_window';
    elseif target==after+1
        expected_event='native_recovery';
        assert(isinf(history.candidate_F(j)) && ~keep, ...
            'R4A:CheckRecovery','Unavailable native candidate was represented as an accepted proposal.');
    else
        expected_event='pg_recovery';
        assert(keep && strcmp(history.reference_source{j},'projected_gradient'));
        close_value(history.candidate_F(j),history.reference_F(j));
    end
    assert(strcmp(history.event_type{j},expected_event),'R4A:CheckRecovery','Incorrect window event type.');
    if target<=after || (target==after+1 && mod(after,opts.check_interval)~=0)
        assert(history.reference_iteration(j)==source+1, ...
            'R4A:CheckRecovery','An open-window reference was rebuilt at an unchecked point.');
    else
        assert(history.reference_iteration(j)==target && ...
            strcmp(history.reference_source{j},'projected_gradient'), ...
            'R4A:CheckRecovery','A PG-only reference was tagged as a native proposal.');
    end
    if strcmp(history.reference_source{j},'projected_gradient')
        pg=max(0,z-alpha*gz); [pg_F,~,~,~]=direct_values(pg,problem);
        close_value(history.reference_F(j),pg_F);
        if ~keep || target>after
            assert(norm(points.x(:,target+1)-pg)<=1e-8*max(1,norm(pg)), ...
                'R4A:CheckRecovery','The selected PG reference is not the source-checkpoint PG point.');
        end
    else
        assert(strcmp(history.reference_source{j},'native'));
        if strcmp(result.method_spec.base_method,'GN'), native=result.details.history;
        else, native=result.details.halpern_history; end
        close_value(history.reference_F(j),native.base_F(history.reference_iteration(j)));
    end
end
for row=1:numel(result.trace.iter)
    k=result.trace.iter(row);
    if k==0, expected_event='initial';
    elseif k<=after, expected_event='native_step';
    elseif k==after+1, expected_event='native_recovery';
    else, expected_event='pg_recovery'; end
    assert(strcmp(result.trace.event_type{row},expected_event) && ...
        result.trace.is_checkpoint(row)==ismember(k,[0;expected]), ...
        'R4A:CheckRecovery','Trace point/event/checkpoint labels disagree.');
end
end

function check_no_recovery(result,status,native_steps)
assert(strcmp(result.status,status) && strcmp(result.details.native_exit_reason,status) && ...
    result.work.native_iterations==native_steps && result.work.iterations==native_steps && ...
    result.work.native_recovery_entries==0 && result.work.recovery_checkpoints==0 && ...
    result.work.reference_certifications==0 && result.work.reference_pg_evaluations==0 && ...
    result.work.window_checks==0 && isempty(result.details.recovery_events.iteration), ...
    'R4A:CheckRecovery','An unchecked/baseline/budget exit incorrectly entered recovery.');
end

function [F,g,fit,kkt]=direct_values(x,problem)
% Explicit three-way residual and elementary derivative contractions give
% an independent check of the adapters' Gram/MTTKRP objective and monitor.
U=r4_unpack(x,problem); dims=problem.dims; model=zeros(dims);
for r=1:problem.rank
    model=model+reshape(U{1}(:,r),[dims(1),1,1]).* ...
        reshape(U{2}(:,r),[1,dims(2),1]).*reshape(U{3}(:,r),[1,1,dims(3)]);
end
E=model-problem.Y; fit=0.5*sum(E(:).^2);
G=cellfun(@(A)problem.xi*A,U,'UniformOutput',false);
for r=1:problem.rank
    for i=1:dims(1)
        for j=1:dims(2)
            for k=1:dims(3)
                e=E(i,j,k);
                G{1}(i,r)=G{1}(i,r)+e*U{2}(j,r)*U{3}(k,r);
                G{2}(j,r)=G{2}(j,r)+e*U{1}(i,r)*U{3}(k,r);
                G{3}(k,r)=G{3}(k,r)+e*U{1}(i,r)*U{2}(j,r);
            end
        end
    end
end
g=r4_pack(G); F=fit+0.5*problem.xi*sum(x.^2);
kkt=norm(min(x,g))/max(1,norm(x));
end

function report=record_errors(report,errors)
report.max_relative_objective_error=max(report.max_relative_objective_error,errors.objective);
report.max_relative_fit_error=max(report.max_relative_fit_error,errors.fit);
report.max_relative_gradient_error=max(report.max_relative_gradient_error,errors.gradient);
report.max_relative_kkt_error=max(report.max_relative_kkt_error,errors.kkt);
end

function value=relative_error(actual,expected)
value=abs(actual-expected)/max(1,abs(expected));
end

function close_value(actual,expected)
assert(isfinite(actual) && isfinite(expected) && relative_error(actual,expected)<1e-8, ...
    'R4A:CheckRecovery','The selected point/value or certificate cache is inconsistent.');
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch exception
    caught=strcmp(exception.identifier,identifier);
    if ~caught, rethrow(exception); end
end
assert(caught,'R4A:CheckRecovery','An invalid internal fault option was accepted.');
end
