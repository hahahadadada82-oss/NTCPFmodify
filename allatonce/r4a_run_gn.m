function result = r4a_run_gn(problem,U0,opts,spec)
%R4A_RUN_GN Persistent all-at-once Tensorlab GN with a Halpern commit hook.
% T is ONE native accepted GN proposal for the entire factor tuple. Native
% trust-region trials are never treated as outer Halpern iterations. The
% native loop/radius persist; every actual outer point gets a fresh or
% exactly reused regularized gradient and the common projected-KKT test.
% Optional periodic checks use a reference constructed at the FIRST native
% accepted step after the checkpoint. certified_pg requires a projected-
% gradient progress certificate and otherwise substitutes a backtracked PG
% reference. New guarded runs require this certified policy. A rollback
% restores the chosen point, not native trust-region history. In certified
% mode a native non-KKT exit closes the current window with its reference
% and switches permanently to PG checkpoints. Only factor/gradient vectors
% and scalar certificates, never a second tensor residual, are retained.
opts=r4a_options(opts);
test_native_exit_after=[];
if isfield(opts,'test_native_exit_after')
    value=opts.test_native_exit_after;
    assert(isnumeric(value) && isreal(value) && isscalar(value) && ...
        isfinite(value) && value>=0 && value==floor(value) && ...
        opts.store_trace_factors && opts.max_iters<=20, ...
        'R4A:TestOptions', ...
        ['test_native_exit_after is a validation-only nonnegative integer; ', ...
        'require store_trace_factors=true and max_iters<=20.']);
    test_native_exit_after=double(value);
end
assert(strcmp(spec.base_method,'GN'),'R4A:GNMethod','Expected a GN method spec.');
guarded=spec.is_halpern && opts.halpern_safeguard;
acceptance_mode='always';
if guarded, acceptance_mode='periodic_window'; end
if guarded && strcmp(opts.window_reference,'certified_pg')
    assert(isfinite(problem.xi) && problem.xi>0,'R4A:CertifiedXi', ...
        'The certified checkpoint theorem requires fixed xi>0.');
end
window_reference='none';
if guarded, window_reference=opts.window_reference; end
r4_dependencies({'GN'},true);
x0=r4_validate_start(U0,problem);
incoming_path=path;
path_guard=onCleanup(@()path(incoming_path)); %#ok<NASGU>
tensorlab_root=fileparts(which('nlsb_gndl'));
addpath(genpath(tensorlab_root),'-begin');
for name={'nlsb_gndl','cpdgen','mtkrprod','mpcg'}
    assert(strcmp(fileparts(which(name{1})),tensorlab_root), ...
        'R4A:MixedTensorlab','All GN kernels must come from the same Tensorlab installation.');
end
% Preparation is outside solver timing, just like loading a compiled MEX.
build=r4a_build_gn(tensorlab_root);
engine=str2func(build.entry_point);
timer=tic;
trace=struct('t',[],'F',[],'fit',[],'kkt_rel',[],'iter',[], ...
    'is_accepted',false(0,1),'is_checkpoint',false(0,1));
trace.event_type=cell(0,1);
budget_endpoint=ntcpf_budget_endpoint();
if opts.store_trace_factors, trace.x=zeros(numel(x0),0); end
work=struct('objective_evals',0,'gradient_evals',0,'mttkrp_calls',0, ...
    'reconstructions',0,'hessian_vector_products',0, ...
    'preconditioner_applications',0,'iterations',0,'kkt_checks',0, ...
    'gradient_cache_hits',0,'halpern_calls',0,'coefficient_fallbacks',0, ...
    'acceleration_accepted',0,'acceleration_rejected',0, ...
    'window_checks',0,'window_rejections',0,'window_reference_reuses',0, ...
    'reference_certifications',0,'reference_pg_evaluations',0, ...
    'reference_backtracks',0,'reference_pg_fallbacks',0, ...
    'reference_native_certified',0,'native_iterations',0, ...
    'native_recovery_entries',0,'recovery_checkpoints',0);
history=struct('lambda',[],'gamma',[],'native_iteration',[],'coefficient_fallback',false(0,1), ...
    'halpern_accepted',false(0,1),'base_F',[],'candidate_F',[], ...
    'actual_F',[],'base_step_norm',[],'correction_norm',[]);
window_history=struct('iteration',[],'checkpoint_iteration',[], ...
    'reference_iteration',[],'checkpoint_F',[],'reference_F',[], ...
    'candidate_F',[],'threshold_F',[],'actual_F',[], ...
    'safeguard_decrease_fraction',[], ...
    'kept_candidate',false(0,1),'reference_alpha',[], ...
    'reference_required_decrease',[],'reference_observed_decrease',[], ...
    'reference_backtracks',[],'reference_pg_objective_evals',[], ...
    'reference_residual_norm',[],'reference_certified',false(0,1));
window_history.reference_source=cell(0,1);
window_history.event_type=cell(0,1);
recovery_events=struct('iteration',[],'source_checkpoint',[], ...
    'early_window',false(0,1));
recovery_events.trigger=cell(0,1);
last_x=x0; previous_base=x0; accepted=0; stop_reason='';
current_event='initial';
native_output=struct; native_status='not_called'; native_exit_reason='';
eval_x=[]; eval_F=NaN; eval_fit=NaN; eval_residual=[];
linearization_x=[]; linearization_grams={};
preconditioner=cell(1,problem.order); shift_max=0;
[last_F,last_g,aux]=r4_objective(x0,problem);
last_fit=aux.fit;
checkpoint_iter=0; checkpoint_F=last_F; checkpoint_x=x0; checkpoint_g=last_g;
reference_x=[]; reference_F=NaN; reference_iter=NaN;
reference_valid=false; reference_checkpoint_iter=NaN;
reference_source='native';
reference_certificate=struct('alpha',NaN,'required_decrease',NaN, ...
    'observed_decrease',NaN,'backtracks',0,'pg_objective_evals',0, ...
    'residual_norm',NaN,'certified',false);
work.objective_evals=1; work.gradient_evals=1;
work.mttkrp_calls=aux.mttkrp_count; work.reconstructions=aux.reconstructions;
[initial_stop,stopping]=ntcpf_kkt_test(x0,last_g,opts.stop_tolerance);
work.kkt_checks=1;
append_trace();
native_options=struct('MaxIter',opts.max_iters,'TolFun',0,'TolX',0, ...
    'TolAbs',0,'Display',0,'CGMaxIter',opts.cg_max_iters,'CGTol',opts.cg_tol, ...
    'PlaneSearch',false,'JHasFullRank',false);
if isfield(opts,'gn_delta'), native_options.Delta=opts.gn_delta; end
if initial_stop
    stop_reason='stopping_tolerance';
elseif toc(timer)>=opts.max_time
    stop_reason='time_limit';
else
    callbacks=struct('JHF',@gradient,'JHJx',@hessian_product,'M',@apply_preconditioner, ...
        'R4AcceptedStep',@accepted_step);
    if ~isempty(test_native_exit_after)
        callbacks.R4AcceptedStep=@test_accepted_step;
    end
    lower=cellfun(@(A)zeros(size(A)),U0,'UniformOutput',false);
    upper=cellfun(@(A)inf(size(A)),U0,'UniformOutput',false);
    try
        if isequal(test_native_exit_after,0)
            error('R4A:TestNativeExit','Validation-only native exit before its first accepted-step callback.');
        end
        [returned_U,native_output]=engine(@objective,callbacks,lower,upper,U0,native_options);
        native_status='native_return';
        assert(isequal(r4_pack(real_factors(returned_U)),last_x), ...
            'R4A:GNUnobservedReturn','Native GN returned a point outside the accepted-step hook.');
        if isempty(stop_reason)
            if toc(timer)>=opts.max_time
                stop_reason='time_limit';
            elseif isfield(native_output,'info') && native_output.info==3
                stop_reason='iteration_limit';
            else
                stop_reason='native_stagnation';
            end
        end
    catch exception
        if strcmp(exception.identifier,'R4A:TestNativeExit') && ~isempty(test_native_exit_after)
            stop_reason='native_test_exit'; native_status=exception.identifier;
        elseif strcmp(exception.identifier,'R4A:ControlledStop') && ~isempty(stop_reason)
            native_status=['adapter_',stop_reason];
        elseif any(strcmp(exception.identifier, ...
                {'R4A:NonfiniteObjective','R4A:NonfiniteGradient','R4A:NonfiniteFactors', ...
                'R4A:NonfiniteTransform','R4A:GNPreconditioner'}))
            stop_reason='numerical_failure'; native_status=exception.identifier;
        else
            rethrow(exception);
        end
    end
end
native_exit_reason=stop_reason;
if guarded && strcmp(window_reference,'certified_pg') && ~stopping.satisfied && ...
        any(strcmp(stop_reason,{'native_stagnation','numerical_failure','native_test_exit'}))
    % Do not turn a user budget or a certificate failure into recovery.
    % Native state is finished here; ordinary native operation never restarts.
    if toc(timer)>=opts.max_time
        stop_reason='time_limit';
    elseif accepted>=opts.max_iters
        stop_reason='iteration_limit';
    else
        trigger=stop_reason; stop_reason='';
        work.native_recovery_entries=work.native_recovery_entries+1;
        try
            continue_projected_gradient(trigger);
        catch exception
            if strcmp(exception.identifier,'R4A:ControlledStop') && ~isempty(stop_reason)
                % Budget/KKT interruption leaves only a fully committed point.
            elseif any(strcmp(exception.identifier, ...
                    {'R4A:CertificateRoundoff','R4A:ReferenceRoundoff'}))
                stop_reason='reference_roundoff_limit';
            elseif strcmp(exception.identifier,'R4A:CertificateFailure')
                stop_reason='reference_certificate_failure';
            elseif strcmp(exception.identifier,'R4A:ReferenceIncrease')
                stop_reason='reference_increase';
            elseif strcmp(exception.identifier,'R4A:ReferenceNonfinite')
                stop_reason='reference_nonfinite';
            elseif any(strcmp(exception.identifier, ...
                    {'R4A:NonfiniteObjective','R4A:NonfiniteGradient','R4A:NonfiniteFactors'}))
                stop_reason='recovery_numerical_failure';
            else
                rethrow(exception);
            end
        end
    end
end
preterminal_endpoint=budget_endpoint;
append_trace(); runtime=toc(timer); trace.t(end)=runtime;
% The final duplicate gets its final timestamp. If that crosses the budget,
% retain the preceding online state rather than a late terminal factor tuple.
budget_endpoint=ntcpf_budget_endpoint(preterminal_endpoint,r4_unpack(last_x,problem), ...
    runtime,accepted,numel(trace.t),last_fit,last_F,stopping.relative_residual,opts.max_time);
factors=r4_unpack(last_x,problem);
validation_clock=tic; metrics=r4_metrics(factors,problem); validation_time=toc(validation_clock);
work.iterations=accepted;
work.function_evaluations=work.objective_evals;
work.gradient_evaluations=work.gradient_evals;
work.mttkrp=work.mttkrp_calls;
details=struct('engine','Tensorlab nlsb_gndl with whole-variable accepted-step hook', ...
    'entry_point',build.entry_point,'build',build,'options',opts, ...
    'native_options',native_options,'native_output',native_output, ...
    'native_status',native_status,'xi',problem.xi,'method_spec',spec, ...
    'native_exit_reason',native_exit_reason,'native_accepted_steps',work.native_iterations, ...
    'accepted_outer_events_observed',accepted,'preconditioner_shift_max',shift_max, ...
    'state_policy',build.state_policy, ...
    'stopping_rule','projected_kkt_relative_v1','stop_tolerance',opts.stop_tolerance, ...
    'stopping',stopping,'validation_time',validation_time, ...
    'trace_iteration_definition',['One committed actual transition: a native whole-variable proposal ', ...
    'with its Halpern correction, or an explicitly labelled certified recovery checkpoint.'], ...
    'native_stop_policy',['Native TolFun=TolX=TolAbs=0. Certified mode recovers native ', ...
    'non-KKT exits with PG checkpoints; native_exit_reason preserves the original cause.'], ...
    'kkt_policy','Test every actual final outer point after Halpern, including the initial point; never a rejected trust-region trial.', ...
    'time_limit_policy','All native trials, Halpern arithmetic, candidate objectives, gradients, KKT monitoring and trace storage are timed.', ...
    'validation_policy','Untimed final independent metrics do not change timed trace or stopping status.', ...
    'history',history,'acceptance_mode',acceptance_mode, ...
    'base_F_definition','Objective at the raw native trust-region-accepted base.', ...
    'halpern_safeguard',guarded,'window_reference',window_reference, ...
    'theory_scope',['Exploratory whole-variable extension. Native trust-region acceptance ', ...
    'applies to the base proposal; it is not asserted for the unchecked Halpern point. ', ...
    'The paper blockwise safeguarded theorem is not automatically transferred.']);
details.lambda=history.lambda; details.gamma=history.gamma;
details.window_history=window_history;
details.num_checks=work.window_checks;
details.num_rollbacks=work.window_rejections;
details.check_interval=opts.check_interval;
details.safeguard_decrease_fraction=opts.safeguard_decrease_fraction;
details.checkpoint_iters=[0;window_history.iteration(:)];
details.returned_is_checkpoint=guarded && accepted==checkpoint_iter;
details.window_policy=['At each complete q-step window, require the candidate to achieve ', ...
    'safeguard_decrease_fraction times the reference decrease. The default fraction ', ...
    'one compares F(candidate)<=F(reference) directly. A failed test returns the ', ...
    'cached reference. certified_pg uses the native reference only when its ', ...
    'decrease passes a projected-gradient certificate; otherwise a backtracked ', ...
    'projected-gradient point supplies that reference. A recognized native ', ...
    'non-KKT exit closes a possibly shorter window with the reference, then ', ...
    'uses PG checkpoints of length one. KKT is tested at every actual point; ', ...
    'user budgets and failed finite-precision certificates do not force a check.'];
details.window_state_policy=['The native GN loop and trust-region radius are not rewound ', ...
    'on rollback. Objective, residual and gradient are synchronized to the chosen point; ', ...
    'Halpern previous-base history is reset to the cached reference after rollback.'];
details.reference_certificate_constants=struct('alpha0',1,'sigma',0.5,'shrink',0.5);
details.recovery_events=recovery_events;
details.recovery_policy=['Certified guarded mode only: after recognized native ', ...
    'stagnation or numerical unavailability, commit the saved certified reference ', ...
    'as an early checkpoint (at most q transitions from its source checkpoint), ', ...
    'then permanently use certified PG checkpoints. Preserve the shared clock, ', ...
    'outer iteration cap and every-point KKT rule. Do not recover user budgets, ', ...
    'certificate failures or unexpected exceptions. native_recovery/pg_recovery ', ...
    'events are not native GN iterations; the Halpern history contains native steps only.'];
details.reference_counter_policy=['reference_certifications/reference_backtracks ', ...
    'count completed certificate constructions; reference_pg_evaluations counts ', ...
    'all started trial-value callbacks, including aborted searches. window_checks ', ...
    'counts committed scheduled or recovery checkpoints.'];
if guarded && strcmp(window_reference,'certified_pg')
    details.theory_scope=['Certified-reference checkpoint theorem: in exact arithmetic ', ...
        'with fixed xi>0 and finite native calls, checkpoints continue across ', ...
        'recognized native exits by certified PG recovery. Without budgets or ', ...
        'evaluation/certificate failures, checkpoint residuals vanish and every ', ...
        'checkpoint accumulation point is KKT. No claim of whole-sequence ', ...
        'convergence, unchecked-intermediate stationarity or local/global minimality. ', ...
        'Finite-precision failure and budget exits are not KKT success.'];
end
details.trace_storage=struct('enabled',opts.store_trace_factors,'overhead_in_runtime',true);
result=struct('method',spec.id,'factors',{factors},'trace',trace,'metrics',metrics, ...
    'budget_endpoint',budget_endpoint, ...
    'status',stop_reason,'runtime',runtime,'validation_time',validation_time, ...
    'work',work,'details',details,'stopping',stopping,'method_spec',spec, ...
    'halpern_safeguard',details.halpern_safeguard,'acceptance_mode',acceptance_mode, ...
    'window_reference',window_reference, ...
    'safeguard_decrease_fraction',opts.safeguard_decrease_fraction);

    function F=objective(U)
        check_time(); U=real_factors(U); x=r4_pack(U);
        residual=reshape(cpdgen(U),problem.dims)-problem.Y;
        fit=0.5*sum(residual(:).^2);
        F=fit+0.5*problem.xi*sum(x.^2);
        work.objective_evals=work.objective_evals+1;
        work.reconstructions=work.reconstructions+1;
        if ~isfinite(F), error('R4A:NonfiniteObjective','GN evaluated a nonfinite objective.'); end
        eval_x=x; eval_F=F; eval_fit=fit; eval_residual=residual;
        check_time();
    end

    function g=gradient(U)
        U=real_factors(U); x=r4_pack(U);
        assert(isequal(x,last_x),'R4A:GNGradientState', ...
            'Native JHF must request the actual committed outer iterate.');
        g=last_g; work.gradient_cache_hits=work.gradient_cache_hits+1;
        refresh_linearization(U,x); check_time();
    end

    function g=residual_gradient(U)
        G=cell(1,problem.order);
        for n=1:problem.order
            G{n}=full(mtkrprod(eval_residual,U,n))+problem.xi*U{n};
        end
        g=r4_pack(G); work.gradient_evals=work.gradient_evals+1;
        work.mttkrp_calls=work.mttkrp_calls+problem.order;
        if any(~isfinite(g)), error('R4A:NonfiniteGradient','GN evaluated a nonfinite gradient.'); end
    end

    function F=reference_value(x)
        % Track all PG trial objectives, including a trial that overflows
        % or exhausts the budget. No second full residual is retained.
        check_time();
        work.reference_pg_evaluations=work.reference_pg_evaluations+1;
        try
            F=objective(r4_unpack(x,problem));
        catch exception
            if strcmp(exception.identifier,'R4A:NonfiniteObjective')
                F=Inf; % Reject this PG trial and let the helper halve alpha.
            else
                rethrow(exception);
            end
        end
        check_time();
    end

    function [actual_U,actual_F,changed]=accepted_step(old_U,base_U,base_F,native_k)
        check_time(); old_x=r4_pack(real_factors(old_U));
        base_U=real_factors(base_U); base=r4_pack(base_U);
        assert(isequal(old_x,last_x),'R4A:GNHookState', ...
            'GN hook order does not match the persistent outer state.');
        if accepted>=opts.max_iters
            stop_reason='iteration_limit';
            error('R4A:ControlledStop','Shared outer-iteration budget reached.');
        end
        k=accepted+1;
        check_now=guarded && mod(k,opts.check_interval)==0;
        if ~isequal(base,eval_x), objective(base_U); end
        assert(abs(eval_F-base_F)<=32*eps*max(1,abs(base_F)), ...
            'R4A:GNObjectiveCache','The accepted base objective cache is inconsistent.');
        if guarded && k==checkpoint_iter+1
            reference_valid=false;
            reference_x=max(0,base); reference_iter=k;
            if isequal(reference_x,base)
                reference_F=eval_F;
                work.window_reference_reuses=work.window_reference_reuses+1;
            else
                try
                    reference_F=objective(r4_unpack(reference_x,problem));
                catch exception
                    if strcmp(exception.identifier,'R4A:NonfiniteObjective')
                        if strcmp(window_reference,'certified_pg')
                            reference_F=Inf;
                        else
                            stop_reason='reference_nonfinite';
                            error('R4A:ControlledStop','The feasible window reference has nonfinite objective.');
                        end
                    else
                        rethrow(exception);
                    end
                end
            end
            reference_source='native';
            reference_certificate=struct('alpha',NaN,'required_decrease',NaN, ...
                'observed_decrease',checkpoint_F-reference_F,'backtracks',0, ...
                'pg_objective_evals',0,'residual_norm',NaN,'certified',false);
            % A certified reference must link decrease to a checkpoint PG
            % residual. last_g is already the gradient at this checkpoint.
            % Legacy native mode retains its former descent-only premise.
            try
                if strcmp(window_reference,'certified_pg')
                    native_reference=struct('x',reference_x,'F',reference_F);
                    [certified_reference,reference_certificate]=r4a_certify_reference( ...
                        last_x,checkpoint_F,last_g,native_reference,@reference_value);
                    reference_x=certified_reference.x;
                    reference_F=certified_reference.F;
                    reference_source=certified_reference.source;
                    count_certificate(reference_source,reference_certificate);
                end
                r4a_window_decision(checkpoint_F,reference_F,reference_F, ...
                    opts.safeguard_decrease_fraction);
                reference_checkpoint_iter=checkpoint_iter;
                reference_valid=true;
            catch exception
                switch exception.identifier
                    case {'R4A:ReferenceRoundoff','R4A:CertificateRoundoff'}
                        stop_reason='reference_roundoff_limit';
                    case 'R4A:CertificateFailure'
                        stop_reason='reference_certificate_failure';
                    case 'R4A:ReferenceIncrease'
                        stop_reason='reference_increase';
                    case 'R4A:ReferenceNonfinite'
                        stop_reason='reference_nonfinite';
                    otherwise
                        rethrow(exception);
                end
                error('R4A:ControlledStop','The window reference did not certify descent from the checkpoint.');
            end
        end
        if spec.is_halpern
            [actual_x,coefficient]=r4a_transform(k,x0,last_x,base,previous_base,spec);
        else
            actual_x=max(0,base);
            coefficient=struct('beta',0,'gamma',0,'fallback',false);
        end
        candidate_F=base_F;
        halpern_accepted=spec.is_halpern;
        if spec.is_halpern
            work.halpern_calls=work.halpern_calls+1;
            if coefficient.fallback, work.coefficient_fallbacks=work.coefficient_fallbacks+1; end
        end
        changed=~isequal(actual_x,base);
        actual_U=r4_unpack(actual_x,problem);
        if changed
            if guarded && isequal(actual_x,eval_x)
                candidate_F=eval_F;
            else
                try
                    candidate_F=objective(actual_U);
                catch exception
                    if check_now && strcmp(exception.identifier,'R4A:NonfiniteObjective')
                        candidate_F=Inf;
                    else
                        rethrow(exception);
                    end
                end
            end
        end
        keep_candidate=true; threshold_F=NaN;
        if check_now
            [keep_candidate,threshold_F]=r4a_window_decision(checkpoint_F,reference_F,candidate_F, ...
                opts.safeguard_decrease_fraction);
            if ~keep_candidate
                actual_x=reference_x;
                actual_U=r4_unpack(actual_x,problem);
                halpern_accepted=false;
            end
        end
        changed=~isequal(actual_x,base);
        % eval_residual is only a one-point cache. In particular, a rejected
        % candidate's residual must never be used for the reference gradient.
        if ~isequal(actual_x,eval_x)
            objective(actual_U);
        end
        if isequal(actual_x,last_x)
            g=last_g; work.gradient_cache_hits=work.gradient_cache_hits+1;
        else
            g=residual_gradient(actual_U);
        end
        [common_stop,next_stopping]=ntcpf_kkt_test(actual_x,g,opts.stop_tolerance);
        work.kkt_checks=work.kkt_checks+1;
        % Count a completed check only after the actual F/g are ready.
        % A timed residual/gradient evaluation above can abort the proposed
        % transition; in that case no checkpoint history row is committed.
        if halpern_accepted, work.acceleration_accepted=work.acceleration_accepted+1; end
        if check_now
            work.window_checks=work.window_checks+1;
            if ~keep_candidate
                work.window_rejections=work.window_rejections+1;
                work.acceleration_rejected=work.acceleration_rejected+1;
            end
        end
        history.lambda(end+1,1)=coefficient.beta;
        history.gamma(end+1,1)=coefficient.gamma;
        history.native_iteration(end+1,1)=native_k;
        history.coefficient_fallback(end+1,1)=coefficient.fallback;
        history.halpern_accepted(end+1,1)=halpern_accepted;
        history.base_F(end+1,1)=base_F;
        history.candidate_F(end+1,1)=candidate_F;
        history.actual_F(end+1,1)=eval_F;
        history.base_step_norm(end+1,1)=norm(base-last_x);
        history.correction_norm(end+1,1)=norm(actual_x-base);
        if check_now
            window_history.iteration(end+1,1)=k;
            window_history.checkpoint_iteration(end+1,1)=checkpoint_iter;
            window_history.reference_iteration(end+1,1)=reference_iter;
            window_history.checkpoint_F(end+1,1)=checkpoint_F;
            window_history.reference_F(end+1,1)=reference_F;
            window_history.candidate_F(end+1,1)=candidate_F;
            window_history.threshold_F(end+1,1)=threshold_F;
            window_history.safeguard_decrease_fraction(end+1,1)=opts.safeguard_decrease_fraction;
            window_history.actual_F(end+1,1)=eval_F;
            window_history.kept_candidate(end+1,1)=keep_candidate;
            window_history.reference_source{end+1,1}=reference_source;
            window_history.reference_alpha(end+1,1)=reference_certificate.alpha;
            window_history.reference_required_decrease(end+1,1)=reference_certificate.required_decrease;
            window_history.reference_observed_decrease(end+1,1)=reference_certificate.observed_decrease;
            window_history.reference_backtracks(end+1,1)=reference_certificate.backtracks;
            window_history.reference_pg_objective_evals(end+1,1)=reference_certificate.pg_objective_evals;
            window_history.reference_residual_norm(end+1,1)=reference_certificate.residual_norm;
            window_history.reference_certified(end+1,1)=reference_certificate.certified;
            window_history.event_type{end+1,1}='scheduled_window';
            checkpoint_iter=k; checkpoint_F=eval_F;
            checkpoint_x=actual_x; checkpoint_g=g; reference_valid=false;
        end
        if check_now && ~keep_candidate
            previous_base=reference_x;
        else
            previous_base=max(0,base);
        end
        last_x=actual_x; last_F=eval_F;
        last_fit=eval_fit; last_g=g; stopping=next_stopping;
        accepted=accepted+1; actual_F=last_F; current_event='native_step';
        work.native_iterations=work.native_iterations+1;
        if opts.trace, append_trace(); end
        if common_stop
            stop_reason='stopping_tolerance';
            error('R4A:ControlledStop','Common projected-KKT target reached.');
        end
        check_time();
    end

    function [actual_U,actual_F,changed]=test_accepted_step(old_U,base_U,base_F,native_k)
        % Installed only by the explicitly supplied validation-only option.
        % Formal runs call accepted_step directly and never enter this hook.
        check_time();
        if accepted>=test_native_exit_after
            error('R4A:TestNativeExit', ...
                'Validation-only native exit after %d committed native steps.',accepted);
        end
        [actual_U,actual_F,changed]=accepted_step(old_U,base_U,base_F,native_k);
    end

    function count_certificate(source,certificate)
        work.reference_certifications=work.reference_certifications+1;
        work.reference_backtracks=work.reference_backtracks+certificate.backtracks;
        work.reference_pg_fallbacks=work.reference_pg_fallbacks+ ...
            double(strcmp(source,'projected_gradient'));
        work.reference_native_certified=work.reference_native_certified+ ...
            double(strcmp(source,'native'));
    end

    function continue_projected_gradient(native_trigger)
        % This driver runs only after the native invocation has ended. It
        % never manufactures native iterations or resets its trust region.
        % A saved certified reference closes an interrupted window; later
        % checkpoints are certified PG steps with window length one.
        first_recovery=true;
        while true
            check_time();
            if accepted>=opts.max_iters
                stop_reason='iteration_limit';
                return;
            end
            k=accepted+1;
            source_checkpoint=checkpoint_iter;
            source_F=checkpoint_F;
            assert(accepted>=source_checkpoint && ...
                accepted-source_checkpoint<opts.check_interval, ...
                'R4A:RecoveryWindowState', ...
                'Recovery must begin at a checkpoint or inside its unfinished window.');
            if ~(reference_valid && reference_checkpoint_iter==source_checkpoint && ...
                    reference_certificate.certified)
                % Keeping the last checkpoint vectors makes the reference
                % independent of any unchecked intermediate native point.
                [chosen,certificate]=r4a_certify_reference( ...
                    checkpoint_x,source_F,checkpoint_g, ...
                    struct('x',[],'F',Inf),@reference_value);
                reference_x=chosen.x; reference_F=chosen.F;
                reference_source=chosen.source; reference_certificate=certificate;
                reference_iter=k; reference_checkpoint_iter=source_checkpoint;
                reference_valid=true;
                count_certificate(reference_source,reference_certificate);
            end
            if first_recovery
                event_type='native_recovery';
                event_trigger=native_trigger;
                candidate_F=Inf; % Native candidate is unavailable.
                early_window=k-source_checkpoint<opts.check_interval;
            else
                event_type='pg_recovery';
                event_trigger='pg_continuation';
                candidate_F=reference_F; % Pure PG is its own candidate.
                early_window=false;
            end
            [keep_candidate,threshold_F]=r4a_window_decision( ...
                source_F,reference_F,candidate_F,opts.safeguard_decrease_fraction);
            actual_x=reference_x;
            actual_U=r4_unpack(actual_x,problem);
            if ~isequal(actual_x,eval_x)
                objective(actual_U);
            end
            assert(isequal(eval_F,reference_F),'R4A:RecoveryObjectiveCache', ...
                'The selected recovery reference differs from its objective cache.');
            if isequal(actual_x,last_x)
                actual_g=last_g;
                work.gradient_cache_hits=work.gradient_cache_hits+1;
            else
                actual_g=residual_gradient(actual_U);
            end
            % All potentially expensive/rejecting work precedes this atomic
            % point/checkpoint commit. A budget exit preserves the old point.
            check_time();
            [common_stop,next_stopping]=ntcpf_kkt_test(actual_x,actual_g,opts.stop_tolerance);
            work.kkt_checks=work.kkt_checks+1;
            work.window_checks=work.window_checks+1;
            work.window_rejections=work.window_rejections+double(~keep_candidate);
            work.recovery_checkpoints=work.recovery_checkpoints+1;
            window_history.iteration(end+1,1)=k;
            window_history.checkpoint_iteration(end+1,1)=source_checkpoint;
            window_history.reference_iteration(end+1,1)=reference_iter;
            window_history.checkpoint_F(end+1,1)=source_F;
            window_history.reference_F(end+1,1)=reference_F;
            window_history.candidate_F(end+1,1)=candidate_F;
            window_history.threshold_F(end+1,1)=threshold_F;
            window_history.safeguard_decrease_fraction(end+1,1)=opts.safeguard_decrease_fraction;
            window_history.actual_F(end+1,1)=eval_F;
            window_history.kept_candidate(end+1,1)=keep_candidate;
            window_history.reference_source{end+1,1}=reference_source;
            window_history.reference_alpha(end+1,1)=reference_certificate.alpha;
            window_history.reference_required_decrease(end+1,1)=reference_certificate.required_decrease;
            window_history.reference_observed_decrease(end+1,1)=reference_certificate.observed_decrease;
            window_history.reference_backtracks(end+1,1)=reference_certificate.backtracks;
            window_history.reference_pg_objective_evals(end+1,1)=reference_certificate.pg_objective_evals;
            window_history.reference_residual_norm(end+1,1)=reference_certificate.residual_norm;
            window_history.reference_certified(end+1,1)=reference_certificate.certified;
            window_history.event_type{end+1,1}=event_type;
            recovery_events.iteration(end+1,1)=k;
            recovery_events.source_checkpoint(end+1,1)=source_checkpoint;
            recovery_events.early_window(end+1,1)=early_window;
            recovery_events.trigger{end+1,1}=event_trigger;
            last_x=actual_x; last_F=eval_F; last_fit=eval_fit; last_g=actual_g;
            stopping=next_stopping; accepted=k; current_event=event_type;
            checkpoint_iter=k; checkpoint_F=last_F;
            checkpoint_x=last_x; checkpoint_g=last_g;
            reference_valid=false; previous_base=last_x;
            append_trace();
            if common_stop
                stop_reason='stopping_tolerance';
                return;
            end
            first_recovery=false;
        end
    end

    function y=hessian_product(U,v)
        check_time(); U=real_factors(U); refresh_linearization(U,r4_pack(U));
        y=r4_gn_product(U,v,problem.xi,linearization_grams);
        work.hessian_vector_products=work.hessian_vector_products+1; check_time();
    end

    function refresh_linearization(U,x)
        if isequal(x,linearization_x), return; end
        grams=cellfun(@(A)A.'*A,U,'UniformOutput',false);
        for n=1:problem.order
            H=ones(problem.rank);
            for m=[1:n-1,n+1:problem.order], H=H.*grams{m}; end
            H=0.5*(H+H.')+problem.xi*eye(problem.rank);
            [L,flag]=chol(H,'lower'); shift=0;
            if flag
                shift=64*eps*max(1,norm(H,'fro'));
                for attempt=1:8
                    [L,flag]=chol(H+shift*eye(problem.rank),'lower');
                    if ~flag, break; end
                    shift=10*shift;
                end
            end
            assert(~flag,'R4A:GNPreconditioner','Could not construct an SPD CP preconditioner.');
            preconditioner{n}=L; shift_max=max(shift_max,shift);
        end
        linearization_x=x; linearization_grams=grams;
    end

    function y=apply_preconditioner(U,v)
        check_time(); U=real_factors(U); refresh_linearization(U,r4_pack(U));
        y=zeros(size(v));
        for n=1:problem.order
            idx=problem.offsets(n)+1:problem.offsets(n+1);
            B=reshape(v(idx),problem.dims(n),problem.rank); L=preconditioner{n};
            X=(L.'\(L\B.')).'; y(idx)=X(:);
        end
        work.preconditioner_applications=work.preconditioner_applications+1; check_time();
    end

    function U=real_factors(U)
        for n=1:numel(U)
            assert(~any(imag(U{n}(:))~=0),'R4A:ComplexFactors','GN left the imposed real bounds.');
            U{n}=real(U{n});
            if any(~isfinite(U{n}(:))), error('R4A:NonfiniteFactors','Nonfinite GN factor.'); end
        end
    end

    function check_time()
        if toc(timer)>=opts.max_time
            stop_reason='time_limit'; error('R4A:ControlledStop','Wall-clock budget reached.');
        end
    end

    function append_trace()
        trace.t(end+1,1)=toc(timer); trace.F(end+1,1)=last_F;
        trace.fit(end+1,1)=last_fit; trace.kkt_rel(end+1,1)=stopping.relative_residual;
        trace.iter(end+1,1)=accepted; trace.is_accepted(end+1,1)=true;
        trace.is_checkpoint(end+1,1)=guarded && accepted==checkpoint_iter;
        trace.event_type{end+1,1}=current_event;
        if opts.store_trace_factors, trace.x(:,end+1)=last_x; end
        budget_endpoint=ntcpf_budget_endpoint(budget_endpoint,r4_unpack(last_x,problem), ...
            trace.t(end),accepted,numel(trace.t),last_fit,last_F, ...
            stopping.relative_residual,opts.max_time);
    end
end
