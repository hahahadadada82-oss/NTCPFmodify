function report = r4a_check_window(with_native)
%R4A_CHECK_WINDOW Check periodic acceptance separately from KKT stopping.
% r4a_check_window() needs no external solver. Passing true also exercises
% both native adapters; passing {'GN'} or {'L-BFGS-B'} selects one adapter.
% Native checks validate every stored actual point with an independent
% residual/gradient, including rejected candidates and unfinished windows.
if nargin<1, with_native=false; end
r4a_setup();
plain=r4a_options(struct);
assert(strcmp(plain.acceptance,'always') && ~plain.halpern_safeguard);
assert(plain.safeguard_decrease_fraction==1);
half=r4a_options(struct('safeguard_decrease_fraction',0.5));
assert(half.safeguard_decrease_fraction==0.5);
assert(strcmp(plain.window_reference,'certified_pg'));
legacy=r4a_options(struct('halpern_safeguard',false,'window_reference','native'));
assert(strcmp(legacy.window_reference,'native') && ~legacy.halpern_safeguard);
expect_error(@()r4a_options(struct('halpern_safeguard',true,'window_reference','native')), ...
    'R4A:UncertifiedWindow');
expect_error(@()r4a_options(struct('window_reference','invalid')),'R4A:WindowOptions');
expect_error(@()r4a_options(struct('halpern_safeguard',true,'xi',0)), 'R4A:CertifiedXi');
guarded=r4a_options(struct('halpern_safeguard',true,'check_interval',3));
assert(strcmp(guarded.acceptance,'periodic_window') && guarded.check_interval==3);
explicit=r4a_options(struct('acceptance','periodic_window', ...
    'halpern_safeguard',true,'check_interval',1));
assert(explicit.halpern_safeguard && explicit.check_interval==1);
implicit=r4a_options(struct('acceptance','periodic_window'));
assert(implicit.halpern_safeguard && implicit.check_interval==5);
overridden=r4a_options(struct('acceptance','periodic_window','halpern_safeguard',false));
assert(~overridden.halpern_safeguard && strcmp(overridden.acceptance,'always'));
overridden=r4a_options(struct('acceptance','always','halpern_safeguard',true));
assert(overridden.halpern_safeguard && strcmp(overridden.acceptance,'periodic_window'));
expect_error(@()r4a_options(struct('acceptance','invalid')),'R4A:Acceptance');
expect_error(@()r4a_options(struct('halpern_safeguard',2)),'R4A:WindowOptions');
for q=[0,-1,1.5,NaN,Inf]
    expect_error(@()r4a_options(struct('halpern_safeguard',true,'check_interval',q)), 'R4A:WindowOptions');
end
invalid_fractions={0,-1,1.1,NaN,Inf,[],[0.5,1],1i};
for j=1:numel(invalid_fractions)
    theta=invalid_fractions{j};
    expect_error(@()r4a_options(struct('safeguard_decrease_fraction',theta)), ...
        'R4:SafeguardFraction');
    expect_error(@()r4a_window_decision(10,6,7,theta),'R4A:SafeguardFraction');
end
% F=7 is decreasing from 10, but is worse than the reference value 6.
% It must be rejected by the default full-decrease policy and accepted
% only when the historical half-decrease policy is explicitly requested.
for candidate=[5,6,7,8,9,Inf,NaN]
    [keep,threshold]=r4a_window_decision(10,6,candidate);
    assert(threshold==6 && keep==(isfinite(candidate) && candidate<=6));
    for theta=[1,0.5]
        [keep,threshold]=r4a_window_decision(10,6,candidate,theta);
        assert(threshold==10-4*theta && ...
            keep==(isfinite(candidate) && candidate<=threshold));
        actual=6; if keep, actual=candidate; end
        assert(actual<=threshold,'R4A:CheckWindow','Fallback must recover configured reference descent.');
    end
end
[keep,threshold]=r4a_window_decision(10,10,10);
assert(keep && threshold==10);
[keep,~]=r4a_window_decision(10,10,10+eps(10)); assert(~keep);
[keep,~]=r4a_window_decision(1e16,1e16-2,1e16); assert(~keep);
[keep,~]=r4a_window_decision(1e16,1e16-2,1e16,0.5); assert(~keep);
expect_error(@()r4a_window_decision(10,11,0),'R4A:ReferenceIncrease');
expect_error(@()r4a_window_decision(10,10+eps(10),0),'R4A:ReferenceRoundoff');
expect_error(@()r4a_window_decision(10,Inf,0),'R4A:ReferenceNonfinite');
report=struct('passed',true,'pure_checks',true,'native_executed',false, ...
    'native_runs',0,'native_rejections',0,'recovered_runs',0, ...
    'recovery_checkpoints',0,'max_relative_objective_error',0, ...
    'max_relative_kkt_error',0,'validation_xi',0.07);
report.reference_certificate=r4a_check_certificate();
if islogical(with_native) && isscalar(with_native)
    if ~with_native
        fprintf('Periodic-window decision/options checks passed; native adapters were not run.\n');
        return;
    end
    bases={'GN','L-BFGS-B'};
elseif ischar(with_native) || isstring(with_native)
    bases=cellstr(with_native);
else
    bases=with_native;
end
assert(iscell(bases) && ~isempty(bases) && all(ismember(bases,{'GN','L-BFGS-B'})), ...
    'R4A:CheckWindow','Pass true, false, or native base names GN/L-BFGS-B.');
r4a_dependencies(bases,true);
saved_rng=rng; rng_guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(35512,'twister'); dimensions=[5,6,7]; rank=2;
truth=cell(1,3); initial=cell(1,3);
for n=1:3
    truth{n}=0.2+rand(dimensions(n),rank);
    initial{n}=0.2+rand(dimensions(n),rank);
end
Y=tensorForm(dimensions,truth{1},truth{2},truth{3});
problem=r4_problem(Y,rank,report.validation_xi);
opts=struct('max_iters',4,'max_time',30,'stop_tolerance',0, ...
    'store_trace_factors',true,'trace',true,'halpern_safeguard',true, ...
    'acceptance','periodic_window','check_interval',1,'safeguard_decrease_fraction',1);
for b=1:numel(bases)
    for q=[1,3,9]
        opts.check_interval=q;
        result=run_native(problem,initial,opts,[bases{b},'-HFA-E-BF']);
        [ef,ek]=check_actual_points(result,problem);
        report.max_relative_objective_error=max(report.max_relative_objective_error,ef);
        report.max_relative_kkt_error=max(report.max_relative_kkt_error,ek);
        last_iter=max(result.trace.iter);
        assert(last_iter==opts.max_iters,'R4A:CheckWindow', ...
            'The small window check ended before its partial-window budget (%s).',result.status);
        details=result.details; history=details.window_history;
        theta=details.safeguard_decrease_fraction;
        assert(theta==opts.safeguard_decrease_fraction && ...
            result.safeguard_decrease_fraction==theta && ...
            all(history.safeguard_decrease_fraction==theta), ...
            'R4A:CheckWindow','The saved window fraction differs from the requested policy.');
        expected=check_window_contract(result,q,last_iter); checks=numel(expected);
        assert(strcmp(result.acceptance_mode,'periodic_window') && result.halpern_safeguard);
        assert(strcmp(result.window_reference,'certified_pg') && ...
            strcmp(details.window_reference,'certified_pg'));
        for j=1:checks
            checkpoint=0;
            if j>1, checkpoint=expected(j-1); end
            assert(history.checkpoint_iteration(j)==checkpoint && ...
                history.reference_iteration(j)==checkpoint+1);
            [keep,threshold]=r4a_window_decision(history.checkpoint_F(j), ...
                history.reference_F(j),history.candidate_F(j),theta);
            chosen=history.reference_F(j);
            if keep, chosen=history.candidate_F(j); end
            assert(keep==history.kept_candidate(j));
            close_value(history.threshold_F(j),threshold);
            close_value(history.actual_F(j),chosen);
            old=find(result.trace.iter==checkpoint,1,'last');
            now=find(result.trace.iter==expected(j),1,'last');
            close_value(history.checkpoint_F(j),result.trace.F(old));
            close_value(history.actual_F(j),result.trace.F(now));
            assert(history.reference_certified(j) && ...
                any(strcmp(history.reference_source{j},{'native','projected_gradient'})), ...
                'R4A:CheckWindow','A checked reference has no valid progress certificate.');
            z=result.trace.x(:,old);
            [Fz,gz]=r4_objective(z,problem);
            alpha=history.reference_alpha(j);
            assert(alpha>0 && alpha<=1);
            d=-min(z,alpha*gz);
            required=0.5*(norm(d)/sqrt(alpha))^2;
            close_value(history.reference_required_decrease(j),required);
            close_value(history.reference_residual_norm(j),norm(min(z,gz)));
            observed=history.checkpoint_F(j)-history.reference_F(j);
            close_value(history.reference_observed_decrease(j),observed);
            [actual_passes,~]=r4a_window_decision(history.checkpoint_F(j), ...
                history.reference_F(j),history.actual_F(j),theta);
            assert(observed>=history.reference_required_decrease(j) && actual_passes, ...
                'R4A:CheckWindow','The actual checkpoint failed its certified progress test.');
            close_value(history.checkpoint_F(j),Fz);
            assert(history.actual_F(j)<=threshold+64*eps*max(1,abs(threshold)), ...
                'R4A:CheckWindow','A checkpoint failed configured reference descent.');
            if strcmp(history.reference_source{j},'projected_gradient')
                pg=max(0,z-alpha*gz);
                pg_F=r4_objective(pg,problem);
                close_value(history.reference_F(j),pg_F);
                if ~keep || strcmp(history.event_type{j},'pg_recovery')
                    assert(norm(result.trace.x(:,now)-pg)<=1e-9*max(1,norm(pg)), ...
                        'R4A:CheckWindow','The selected PG reference is not based on its recorded checkpoint.');
                end
            elseif ~keep
                % A selected native reference is an actual point in the
                % trace; independently evaluate that cached choice too.
                reference_F=r4_objective(result.trace.x(:,now),problem);
                close_value(history.reference_F(j),reference_F);
            end
        end
        reuses=result.work.window_reference_reuses;
        assert(reuses>=0 && reuses==fix(reuses) && reuses<=ceil(last_iter/q));
        report.native_rejections=report.native_rejections+details.num_rollbacks;
        report.recovered_runs=report.recovered_runs+double(result.work.native_recovery_entries>0);
        report.recovery_checkpoints=report.recovery_checkpoints+result.work.recovery_checkpoints;
        report.native_runs=report.native_runs+1;
    end
    % Global window options must not alter the unaccelerated native baseline.
    enabled=run_native(problem,initial,opts,bases{b});
    baseline_opts=opts; baseline_opts.halpern_safeguard=false;
    baseline_opts.acceptance='always';
    disabled=run_native(problem,initial,baseline_opts,bases{b});
    assert(~enabled.halpern_safeguard && strcmp(enabled.acceptance_mode,'always') && ...
        enabled.work.window_checks==0 && enabled.details.num_checks==0);
    assert(strcmp(enabled.window_reference,'none') && ...
        enabled.work.reference_certifications==0 && enabled.work.reference_pg_evaluations==0);
    assert(isequal(size(enabled.trace.x),size(disabled.trace.x)) && ...
        norm(enabled.trace.x-disabled.trace.x,'fro')<=1e-12*max(1,norm(disabled.trace.x,'fro')), ...
        'R4A:CheckWindow','Window options changed an unaccelerated baseline.');
    check_actual_points(enabled,problem); check_actual_points(disabled,problem);
    report.native_runs=report.native_runs+2;
end
report.native_executed=true;
fprintf('Periodic-window native checks passed: %d runs, %d cached-reference rollbacks.\n', ...
    report.native_runs,report.native_rejections);
end

function expected=check_window_contract(result,q,last_iter)
% Scheduled native windows have exactly q transitions. A recognized native
% exit may finish the open window early; every later PG window has length 1.
details=result.details; history=details.window_history; work=result.work;
entries=work.native_recovery_entries; native=work.native_iterations;
assert(any(entries==[0,1]) && native>=0 && native==floor(native) && ...
    native+work.recovery_checkpoints==last_iter && ...
    details.native_accepted_steps==native,'R4A:CheckWindow', ...
    'Actual transitions do not split into native steps and recovery checkpoints.');
events=details.recovery_events;
if entries==0
    % Retain the original exact schedule when no recovery was entered.
    expected=(q:q:last_iter)'; scheduled=expected; recovered=zeros(0,1);
    assert(native==last_iter && work.recovery_checkpoints==0 && ...
        isempty(events.iteration),'R4A:CheckWindow','An ordinary run contains a recovery event.');
else
    assert(native<last_iter && any(strcmp(details.native_exit_reason, ...
        {'native_stagnation','line_search_failure','native_stop_before_common_tolerance','numerical_failure'})), ...
        'R4A:CheckWindow','Recovery was entered without a recognized non-KKT native exit.');
    scheduled=(q:q:native)'; recovered=(native+1:last_iter)';
    expected=[scheduled;recovered];
    assert(work.recovery_checkpoints==numel(recovered) && ...
        isequal(events.iteration(:),recovered) && ...
        isequal(events.source_checkpoint(:),[floor(native/q)*q;recovered(1:end-1)]) && ...
        strcmp(events.trigger{1},details.native_exit_reason) && ...
        all(strcmp(events.trigger(2:end),'pg_continuation')), ...
        'R4A:CheckWindow','Recovery did not continue consecutively from its source checkpoint.');
    early=false(numel(recovered),1);
    early(1)=recovered(1)-events.source_checkpoint(1)<q;
    assert(isequal(events.early_window(:),early), ...
        'R4A:CheckWindow','A recovery checkpoint has an incorrect early-window label.');
end
checks=numel(expected);
assert(isequal(history.iteration(:),expected) && details.check_interval==q && ...
    work.window_checks==checks && details.num_checks==checks && ...
    work.window_rejections==sum(~history.kept_candidate) && ...
    details.num_rollbacks==work.window_rejections && ...
    isequal(details.checkpoint_iters(:),[0;expected]), ...
    'R4A:CheckWindow','Window history, counts, and actual checkpoint sequence disagree.');
checkpoints=[0;expected]; returned_checkpoint=checkpoints(end)==last_iter;
assert(details.returned_is_checkpoint==returned_checkpoint, ...
    'R4A:CheckWindow','The returned point has an incorrect checkpoint label.');
if entries==0
    assert(returned_checkpoint==(mod(last_iter,q)==0));
end
for j=1:checks
    checkpoint=checkpoints(j); window_length=expected(j)-checkpoint;
    if j<=numel(scheduled)
        event='scheduled_window';
        assert(window_length==q,'R4A:CheckWindow','A scheduled native window has length other than q.');
    elseif j==numel(scheduled)+1
        event='native_recovery';
        assert(window_length>=1 && window_length<=q && isinf(history.candidate_F(j)) && ...
            ~history.kept_candidate(j),'R4A:CheckWindow', ...
            'The first native-recovery event did not select the certified reference within q steps.');
    else
        event='pg_recovery';
        assert(window_length==1 && history.kept_candidate(j) && ...
            strcmp(history.reference_source{j},'projected_gradient'), ...
            'R4A:CheckWindow','PG continuation must be a one-step certified PG checkpoint.');
        close_value(history.candidate_F(j),history.reference_F(j));
    end
    assert(strcmp(history.event_type{j},event) && ...
        history.checkpoint_iteration(j)==checkpoint, ...
        'R4A:CheckWindow','Window event/source metadata do not match the actual previous checkpoint.');
end
% Only a final unfinished native window can own a successful certificate
% that does not yet appear in the completed-window history.
uncompleted=double(~returned_checkpoint && last_iter>0);
assert(work.reference_certifications==checks+uncompleted && ...
    work.reference_native_certified+work.reference_pg_fallbacks==work.reference_certifications && ...
    work.reference_pg_evaluations>=sum(history.reference_pg_objective_evals) && ...
    work.reference_backtracks>=sum(history.reference_backtracks), ...
    'R4A:CheckWindow','Reference-work counters disagree with completed/unfinished windows.');
if returned_checkpoint
    assert(work.reference_pg_evaluations==sum(history.reference_pg_objective_evals) && ...
        work.reference_backtracks==sum(history.reference_backtracks));
end
if strcmp(result.method_spec.base_method,'GN')
    native_history=details.history.native_iteration;
else
    native_history=details.halpern_history.iteration;
end
assert(isequal(native_history(:),(1:native)') && ...
    work.halpern_calls>=native && work.halpern_calls<=native+entries, ...
    'R4A:CheckWindow','PG recovery entered the native history or Halpern-call counts.');
for row=1:numel(result.trace.iter)
    k=result.trace.iter(row);
    if k==0, event='initial';
    elseif k<=native, event='native_step';
    elseif k==native+1, event='native_recovery';
    else, event='pg_recovery'; end
    assert(strcmp(result.trace.event_type{row},event) && ...
        result.trace.is_checkpoint(row)==ismember(k,checkpoints), ...
        'R4A:CheckWindow','An actual point has incorrect native/recovery/checkpoint labels.');
end
end

function result=run_native(problem,initial,opts,id)
spec=r4a_method_spec(id);
switch spec.base_method
    case 'GN', result=r4a_run_gn(problem,initial,opts,spec);
    case 'L-BFGS-B', result=r4a_run_lbfgsb(problem,initial,opts,spec);
end
end

function [max_ef,max_ek]=check_actual_points(result,problem)
trace=result.trace; max_ef=0; max_ek=0;
assert(result.metrics.finite && result.metrics.nonnegative && all(trace.is_accepted));
assert(isequal(trace.x(:,end),r4_pack(result.factors)) && size(trace.x,2)==numel(trace.t));
assert(all(diff(trace.t)>=0) && all(diff(trace.iter)>=0));
assert(isequal(unique(trace.iter(:)),(0:max(trace.iter))'), ...
    'R4A:CheckWindow','Actual outer iterates are missing from the trace.');
for k=1:size(trace.x,2)
    actual=r4_metrics(r4_unpack(trace.x(:,k),problem),problem);
    ef=abs(trace.F(k)-actual.objective)/max(1,abs(actual.objective));
    ek=abs(trace.kkt_rel(k)-actual.kkt_rel)/max(1,abs(actual.kkt_rel));
    assert(actual.finite && actual.nonnegative && ef<1e-8 && ek<1e-8, ...
        'R4A:CheckWindow','F_xi/KKT is not evaluated at the actual accepted iterate.');
    max_ef=max(max_ef,ef); max_ek=max(max_ek,ek);
end
assert(result.work.kkt_checks>=max(trace.iter)+1, ...
    'R4A:CheckWindow','KKT must be checked every outer iteration, including partial windows.');
end

function close_value(actual,expected)
assert(isfinite(actual) && abs(actual-expected)<=1e-10*max(1,abs(expected)), ...
    'R4A:CheckWindow','Checkpoint objective/cache mismatch.');
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch exception
    caught=isempty(identifier) || strcmp(exception.identifier,identifier);
    if ~caught, rethrow(exception); end
end
assert(caught,'R4A:CheckWindow','An invalid window option/reference was accepted.');
end
