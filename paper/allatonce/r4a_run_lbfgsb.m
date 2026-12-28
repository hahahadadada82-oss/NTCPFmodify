function result = r4a_run_lbfgsb(problem,U0,opts,spec)
%R4A_RUN_LBFGSB Whole-variable Halpern transform inside one native solve.
% T is one accepted native L-BFGS-B step over ALL factors. Curvature memory
% survives across steps; when H changes x, secants use the actual new x/g.
% The plain base uses the same gateway with final nonnegative projection
% (the identity for an already feasible native proposal).
% A checked window certifies its reference using projected-gradient
% progress, retaining the first native base whenever it passes that test.
% Otherwise a backtracked projected-gradient point becomes the reference.
% The configured reference-descent test is applied at the window end. Native
% curvature state is retained when an actual point is replaced. A recognized
% non-KKT native exit closes the current certified window, then continues
% with PG-only checkpoints; user budgets and certificate failures still stop.
opts=r4a_options(opts);
if ~strcmp(spec.base_method,'L-BFGS-B')
    error('R4A:MethodSpec','This adapter requires base_method=''L-BFGS-B''.');
end
if exist('r4a_lbfgsb_mex','file')~=3
    error('R4A:LBFGSBDependency', ...
        'Build the separate hook once with r4a_build_lbfgsb(lbfgsb_root).');
end
guarded=spec.is_halpern && opts.halpern_safeguard;
acceptance_mode='always';
if guarded, acceptance_mode='periodic_window'; end
if guarded && strcmp(opts.window_reference,'certified_pg')
    assert(isfinite(problem.xi) && problem.xi>0,'R4A:CertifiedXi', ...
        'The certified checkpoint theorem requires fixed xi>0.');
end
window_reference='none';
if guarded, window_reference=opts.window_reference; end
test_native_exit_after=Inf;
if isfield(opts,'test_native_exit_after')
    value=opts.test_native_exit_after;
    assert(isnumeric(value) && isreal(value) && isscalar(value) && ...
        isfinite(value) && value>=0 && value==floor(value) && ...
        opts.store_trace_factors && opts.max_iters<=20, ...
        'R4A:TestOptions','test_native_exit_after is only for small traced validation runs.');
    test_native_exit_after=double(value);
end
x0=r4_validate_start(U0,problem);
run_timer=tic;
work=struct('objective_evals',0,'gradient_evals',0,'mttkrp_calls',0, ...
    'reconstructions',0,'hessian_vector_products',0, ...
    'preconditioner_applications',0,'iterations',0,'kkt_checks',0, ...
    'halpern_calls',0,'halpern_changed_steps',0,'coefficient_fallbacks',0, ...
    'native_base_projections',0,'native_base_negative_coordinates',0, ...
    'window_checks',0,'window_rejections',0,'window_reference_reuses',0, ...
    'reference_certifications',0,'reference_pg_evaluations',0, ...
    'reference_backtracks',0,'reference_pg_fallbacks',0, ...
    'reference_native_certified',0,'native_iterations',0, ...
    'native_recovery_entries',0,'recovery_checkpoints',0, ...
    'native_objective_callbacks',0,'native_accept_callbacks',0);
trace=struct('t',[],'F',[],'fit',[],'kkt_rel',[],'iter',[], ...
    'is_accepted',false(0,1),'is_checkpoint',false(0,1), ...
    'event_type',{cell(0,1)});
budget_endpoint=ntcpf_budget_endpoint();
if opts.store_trace_factors,trace.x=zeros(numel(x0),0);end
history=struct('iteration',[],'lambda',[],'gamma',[],'base_F',[], ...
    'accepted_F',[],'changed',false(0,1),'fallback',false(0,1), ...
    'native_base_minimum',[],'native_base_negative_entries',[], ...
    'candidate_F',[],'window_check',false(0,1), ...
    'kept_candidate',false(0,1),'candidate_numerical_failure',false(0,1));
window_history=struct('iteration',[],'checkpoint_iteration',[], ...
    'reference_iteration',[],'checkpoint_F',[],'reference_F',[], ...
    'candidate_F',[],'threshold_F',[],'actual_F',[], ...
    'safeguard_decrease_fraction',[], ...
    'kept_candidate',false(0,1),'reference_source',{cell(0,1)}, ...
    'reference_alpha',[],'reference_required_decrease',[], ...
    'reference_observed_decrease',[],'reference_backtracks',[], ...
    'reference_pg_objective_evals',[],'reference_residual_norm',[], ...
    'reference_certified',false(0,1),'event_type',{cell(0,1)});
recovery_events=struct('iteration',[],'trigger',{cell(0,1)}, ...
    'source_checkpoint',[],'early_window',false(0,1));
cache=struct('valid',false,'x',[],'F',NaN,'g',[],'fit',NaN);
reference=struct('valid',false,'x',[],'F',NaN,'g',[],'fit',NaN, ...
    'iteration',NaN,'source','','certificate',struct());
stop_reason='';native_exit_reason='';current_event='initial';native_callback_calls=0;
native_error=struct('identifier','','message','');
last_x=x0;previous_base=x0;last_iter=0;
[last_F,last_g,last_fit]=evaluate(x0);
checkpoint_iter=0;checkpoint_F=last_F;checkpoint_iters=0;
[initial_stop,stopping]=ntcpf_kkt_test(last_x,last_g,opts.stop_tolerance);
work.kkt_checks=work.kkt_checks+1;
append_trace();
native=struct('task',NaN,'iterations',0,'internal_calls',0, ...
    'changed_steps',0,'skipped_updates',0,'memory_pairs',0, ...
    'native_updates',0,'stopped_by_hook',0);
native_output_available=false;
if initial_stop
    stop_reason='stopping_tolerance';
elseif toc(run_timer)>=opts.max_time
    stop_reason='time_limit';
else
    try
        if test_native_exit_after==0
            error('R4A:TestNativeExit','Synthetic native exit before the first accepted callback.');
        end
        [returned_x,returned_F,returned_g,native]=r4a_lbfgsb_mex( ...
            x0,opts.lbfgs_memory,opts.max_iters,opts.max_total_iters, ...
            @objective,@accepted_step);
        native_output_available=true;
        % The gateway returns only the last externally accepted point,
        % including when a budget interrupts a pending native line search.
        if ~isequal(returned_x,last_x) || ~isequal(returned_F,last_F) || ...
                ~isequal(returned_g,last_g)
            error('R4A:LBFGSBState', ...
                'Native gateway and accepted-point cache disagree.');
        end
        if isempty(stop_reason)
            if toc(run_timer)>=opts.max_time
                stop_reason='time_limit';
            elseif native.iterations>=opts.max_iters
                stop_reason='iteration_limit';
            elseif native.internal_calls>=opts.max_total_iters
                stop_reason='internal_call_limit';
            elseif native.task==3
                stop_reason='line_search_failure';
            elseif native.task==22
                stop_reason='native_stagnation';
            else
                stop_reason='native_stop_before_common_tolerance';
            end
        end
    catch exception
        if strcmp(exception.identifier,'R4A:ControlledStop') && strcmp(stop_reason,'time_limit')
            % The native callback explicitly reported a wall-clock abort.
        elseif strcmp(exception.identifier,'R4A:TestNativeExit')
            stop_reason='native_test_exit';
            native_error=struct('identifier',exception.identifier,'message',exception.message);
        elseif any(strcmp(exception.identifier,{'R4A:NonfiniteObjective', ...
                'R4A:LBFGSBFinite','R4A:NonfiniteTransform'}))
            stop_reason='numerical_failure';
            native_error=struct('identifier',exception.identifier,'message',exception.message);
            fprintf('%s: native numerical exit (%s)\n',spec.id,exception.message);
        else
            rethrow(exception);
        end
        % Controlled wall-clock aborts retain the last confirmed actual
        % iterate, never an unaccepted line-search or Halpern trial.
    end
end
native_exit_reason=stop_reason;
% A callback exception prevents MEX output assignment. Before such an
% exception, every setulb invocation has made exactly one FG/NEW_X callback,
% so this count preserves the consumed internal budget even without stats.
native_calls_used=max(native.internal_calls,native_callback_calls);
work.native_internal_calls=native_calls_used;
work.native_callback_calls=native_callback_calls;
recoverable=any(strcmp(stop_reason,{'native_stagnation','line_search_failure', ...
    'native_stop_before_common_tolerance','numerical_failure','native_test_exit'}));
if guarded && strcmp(window_reference,'certified_pg') && recoverable
    if toc(run_timer)>=opts.max_time
        stop_reason='time_limit';recoverable=false;
    elseif last_iter>=opts.max_iters
        stop_reason='iteration_limit';recoverable=false;
    elseif native_calls_used>=opts.max_total_iters
        stop_reason='internal_call_limit';recoverable=false;
    end
end
if guarded && strcmp(window_reference,'certified_pg') && recoverable && ...
        ~stopping.satisfied && last_iter<opts.max_iters && ...
        toc(run_timer)<opts.max_time && native_calls_used<opts.max_total_iters
    work.native_recovery_entries=work.native_recovery_entries+1;
    try
        continue_with_certified_pg();
    catch exception
        if strcmp(exception.identifier,'R4A:ControlledStop') && strcmp(stop_reason,'time_limit')
            % A budget never forces an early checkpoint or a stale return.
        elseif any(strcmp(exception.identifier,{'R4A:CertificateRoundoff','R4A:ReferenceRoundoff'}))
            stop_reason='reference_roundoff_limit';
        elseif strcmp(exception.identifier,'R4A:CertificateFailure')
            stop_reason='reference_certificate_failure';
        elseif strcmp(exception.identifier,'R4A:ReferenceNonfinite')
            stop_reason='reference_nonfinite';
        elseif strcmp(exception.identifier,'R4A:NonfiniteObjective')
            stop_reason='recovery_numerical_failure';
        else
            rethrow(exception);
        end
        % Keep the last fully evaluated and KKT-checked actual point.
    end
end
% Preserve the preceding record while adding a distinct final duplicate.
% Retiming an existing record could erase the last point inside the budget.
preterminal_endpoint=budget_endpoint;
append_trace();
runtime=toc(run_timer);trace.t(end)=runtime;
budget_endpoint=ntcpf_budget_endpoint(preterminal_endpoint,r4_unpack(last_x,problem), ...
    runtime,last_iter,numel(trace.t),last_fit,last_F,stopping.relative_residual,opts.max_time);
work.iterations=last_iter;
work.function_evaluations=work.objective_evals;
work.gradient_evaluations=work.gradient_evals;
work.mttkrp=work.mttkrp_calls;
factors=r4_unpack(last_x,problem);
validation_clock=tic;
metrics=r4_metrics(factors,problem);
validation_time=toc(validation_clock);
if ~native_output_available
    % A thrown callback prevents assignment of the MEX output structure.
    % Initial zero placeholders are not observations of native memory/state.
    native_fields=fieldnames(native);
    for field_index=1:numel(native_fields)
        native.(native_fields{field_index})=NaN;
    end
end
details=struct('engine','continuous native L-BFGS-B-C with accepted-step hook', ...
    'base_method','L-BFGS-B','options',opts,'xi',problem.xi, ...
    'native_output',native,'native_error',native_error,'halpern_history',history, ...
    'native_output_available',native_output_available, ...
    'window_history',window_history, ...
    'native_exit_reason',native_exit_reason,'native_accepted_steps',work.native_iterations, ...
    'recovery_events',recovery_events, ...
    'operator_definition','One native line-search-accepted joint-factor step.', ...
    'memory_policy',['Retain earlier native curvature history. For a changed ' ...
    'Halpern or window-fallback point, form s and y from actual consecutive accepted x/g; ' ...
    'skip nonpositive or negligible curvature; refresh active-point gradient.'], ...
    'native_stopping_policy',['factr=pgtol=0. Disable native function-drop ' ...
    'stagnation only for an externally changed point, because intermediate H ' ...
    'may be nonmonotone. Unchanged native steps retain native safeguards.'], ...
    'native_boundary_policy',['Allow finite signed native candidates before projection. ' ...
    'Use the existing projected base inside halpernstep and project the final ' ...
    'actual point. Store the projected base in BF history, or the saved reference ' ...
    'after a window rejection. Reuse F/g at identical cached points; evaluate ' ...
    'a projected native base if feasibility requires it, and PG certificate ' ...
    'trials only when the saved native value fails the progress test. Pass ' ...
    'the actual selected point and gradient to the native secant update.'], ...
    'base_F_definition','Objective at the raw native line-search-accepted base.', ...
    'acceptance_mode',acceptance_mode,'halpern_safeguard',guarded, ...
    'window_reference',window_reference, ...
    'num_checks',work.window_checks,'num_rollbacks',work.window_rejections, ...
    'check_interval',opts.check_interval,'checkpoint_iters',checkpoint_iters, ...
    'safeguard_decrease_fraction',opts.safeguard_decrease_fraction, ...
    'returned_is_checkpoint',guarded && last_iter==checkpoint_iter, ...
    'window_policy',['When enabled, construct the selected reference policy at the ' ...
    'first native accepted step after checkpoint Z. Every q accepted steps require H to achieve ' ...
    'safeguard_decrease_fraction times the reference decrease; an explicit theta=1 tests F(H)<=F(B) ' ...
    'directly. Otherwise use cached B. F includes ridge regularization. ' ...
    'Native curvature memory is retained, not rewound. A recognized native exit ' ...
    'may close its window early and switch permanently to PG checkpoints. ' ...
    'Budget exits do not flush partial windows; KKT is tested at every actual point.'], ...
    'stopping_rule','projected_kkt_relative_v1', ...
    'stop_tolerance',opts.stop_tolerance,'stopping',stopping, ...
    'trace_policy','Initial point and every actual accepted outer point; no trial points.', ...
    'time_limit_policy','Checked at objective and accepted-step callbacks; individual computations can overrun.', ...
    'validation_time',validation_time, ...
    'theory_scope',['Exploratory whole-variable extension. The accepted H ' ...
    'point is not asserted to satisfy the native Wolfe conditions or the ' ...
    'paper blockwise safeguarded theorem.']);
details.reference_certification_policy=['certified_pg: restart alpha=1 each window, ', ...
    'test F(reference)<=F(Z)-||P_+(Z-alpha*g)-Z||^2/(2*alpha), ', ...
    'prefer the native reference when certified, otherwise test the PG point ', ...
    'and halve alpha. native: legacy objective nonincrease only.'];
details.reference_counter_policy=['reference_certifications and reference_backtracks ', ...
    'describe completed certifications; reference_pg_evaluations counts every ', ...
    'started certificate objective callback, including a later aborted search.'];
details.recovery_policy=['For certified_pg only, recognized non-KKT native exits ', ...
    'close an open window at its valid cached reference, or construct a PG-only ', ...
    'reference when already at a checkpoint. Thereafter every actual step is a ', ...
    'certified PG checkpoint (q=1). No native restart is attempted. User time, ', ...
    'iteration and native-call caps, certificate failures and unexpected errors ', ...
    'are not recovery triggers. Recovery points are not native/Halpern steps.'];
if guarded && strcmp(window_reference,'certified_pg')
    details.theory_scope=['Certified checkpoint theorem: in exact arithmetic with ', ...
        'xi>0 and completed windows of at most q steps, every checkpoint ', ...
        'accumulation point is first-order stationary. Native early exits use ', ...
        'certified reference completion and PG continuation. Finite budgets ', ...
        'or certificate numerical failures are not KKT success; ', ...
        'no full-sequence, unique-limit or global-optimality claim.'];
end
% The shared compact writer drops raw native_output. Retain both its scalar
% state counters and availability, without turning missing stats into zeros.
details.native_state_summary=native;
details.native_state_summary.available=native_output_available;
details.native_statistics_policy=['Native state statistics are available only ', ...
    'when the MEX returns its output structure. Otherwise those fields are NaN; ', ...
    'observed accepted steps, callback counts and spent internal calls remain ', ...
    'in work.native_iterations/native_*_callbacks/native_internal_calls.'];
build_file=fullfile(fileparts(mfilename('fullpath')),'generated','r4a_lbfgsb_build.mat');
if isfile(build_file)
    build=load(build_file,'build_info');details.build_info=build.build_info;
end
result=struct('method',spec.id,'method_spec',spec, ...
    'method_family','all-at-once','method_canonical_id',spec.id, ...
    'method_history',spec.halpern_method, ...
    'factors',{factors},'trace',trace,'metrics',metrics, ...
    'budget_endpoint',budget_endpoint, ...
    'status',stop_reason,'runtime',runtime,'validation_time',validation_time, ...
    'work',work,'details',details,'stopping',stopping, ...
    'halpern_safeguard',guarded,'acceptance_mode',acceptance_mode, ...
    'window_reference',window_reference, ...
    'safeguard_decrease_fraction',opts.safeguard_decrease_fraction);

    function [F,g,fit]=evaluate(x)
        if cache.valid && isequal(x,cache.x)
            F=cache.F;g=cache.g;fit=cache.fit;return;
        end
        if reference.valid && isequal(x,reference.x)
            F=reference.F;g=reference.g;fit=reference.fit;
            cache=struct('valid',true,'x',x,'F',F,'g',g,'fit',fit);
            return;
        end
        [F,g,aux]=r4_objective(x,problem);fit=aux.fit;
        work.objective_evals=work.objective_evals+1;
        work.gradient_evals=work.gradient_evals+1;
        work.mttkrp_calls=work.mttkrp_calls+aux.mttkrp_count;
        work.reconstructions=work.reconstructions+aux.reconstructions;
        if ~isfinite(F) || any(~isfinite(g)) || ~isfinite(fit)
            error('R4A:NonfiniteObjective','Joint L-BFGS-B produced nonfinite objective/gradient.');
        end
        cache=struct('valid',true,'x',x,'F',F,'g',g,'fit',fit);
    end

    function [F,g]=objective(x)
        native_callback_calls=native_callback_calls+1;
        work.native_objective_callbacks=work.native_objective_callbacks+1;
        check_time();
        [F,g]=evaluate(x);
        check_time();
    end

    function [xnew,Fnew,gnew,stop]=accepted_step(base,Fbase,gbase,k)
        native_callback_calls=native_callback_calls+1;
        work.native_accept_callbacks=work.native_accept_callbacks+1;
        check_time();
        if last_iter>=test_native_exit_after
            error('R4A:TestNativeExit','Synthetic native exit after the requested accepted steps.');
        end
        if ~cache.valid || ~isequal(cache.x,base) || ...
                ~isequal(cache.F,Fbase) || ~isequal(cache.g,gbase)
            error('R4A:LBFGSBCache','Accepted native point missing from the objective cache.');
        end
        fitbase=cache.fit;
        % Candidates need not be feasible BEFORE projection. In particular,
        % native t+step*d arithmetic can leave a boundary entry slightly
        % negative. halpernstep already projects its base; the BASE control
        % uses the same final nonnegative projection. In checked mode the
        % first projected base is considered for the saved window reference.
        negative_entries=nnz(base<0);
        work.native_base_projections=work.native_base_projections+double(negative_entries>0);
        work.native_base_negative_coordinates=work.native_base_negative_coordinates+negative_entries;
        if guarded && ~reference.valid
            assert(k==checkpoint_iter+1 && last_iter==checkpoint_iter, ...
                'R4A:WindowReferenceState','A new window must begin at its checkpoint.');
            reference_x=max(0,base);
            try
                if isequal(reference_x,base)
                    reference_F=Fbase;reference_g=gbase;reference_fit=fitbase;
                    work.window_reference_reuses=work.window_reference_reuses+1;
                else
                    try
                        [reference_F,reference_g,reference_fit]=evaluate(reference_x);
                    catch exception
                        if strcmp(window_reference,'certified_pg') && ...
                                strcmp(exception.identifier,'R4A:NonfiniteObjective')
                            reference_F=Inf;reference_g=[];reference_fit=NaN;
                        else
                            rethrow(exception);
                        end
                    end
                end
                if strcmp(window_reference,'certified_pg')
                    native_ref=struct('x',reference_x,'F',reference_F);
                    [chosen,certificate]=r4a_certify_reference( ...
                        last_x,checkpoint_F,last_g,native_ref,@reference_value);
                    if strcmp(chosen.source,'projected_gradient')
                        % The helper's value callback evaluated this exact
                        % point, so its full F/g/fit are in the one-point cache.
                        [reference_F,reference_g,reference_fit]=evaluate(chosen.x);
                        work.reference_pg_fallbacks=work.reference_pg_fallbacks+1;
                    else
                        % PG trial values may have replaced cache; retain
                        % the original native gradient and fit saved above.
                        work.reference_native_certified=work.reference_native_certified+1;
                    end
                    reference_x=chosen.x;
                    assert(isequal(reference_F,chosen.F),'R4A:ReferenceCache', ...
                        'Certified reference objective differs from its gradient cache.');
                    reference_source=chosen.source;
                    work.reference_certifications=work.reference_certifications+1;
                    work.reference_backtracks=work.reference_backtracks+certificate.backtracks;
                else
                    reference_source='native';
                    certificate=struct('alpha',NaN,'required_decrease',NaN, ...
                        'observed_decrease',checkpoint_F-reference_F, ...
                        'backtracks',0,'pg_objective_evals',0,'native_reused',true, ...
                        'residual_norm',NaN,'certified',false);
                end
                % Both policies must satisfy the reference-decrease rule's
                % nonincrease premise; certified_pg also supplies a uniform
                % stationarity-detecting projected-gradient certificate.
                r4a_window_decision(checkpoint_F,reference_F,reference_F, ...
                    opts.safeguard_decrease_fraction);
            catch exception
                switch exception.identifier
                    case {'R4A:ReferenceRoundoff','R4A:CertificateRoundoff'}
                        stop_reason='reference_roundoff_limit';
                    case 'R4A:CertificateFailure'
                        stop_reason='reference_certificate_failure';
                    case 'R4A:ReferenceIncrease'
                        stop_reason='reference_increase';
                    case {'R4A:ReferenceNonfinite','R4A:NonfiniteObjective'}
                        stop_reason='reference_nonfinite';
                    otherwise
                        rethrow(exception);
                end
                native_error=struct('identifier',exception.identifier,'message',exception.message);
                xnew=last_x;Fnew=last_F;gnew=last_g;stop=true;
                return;
            end
            reference=struct('valid',true,'x',reference_x,'F',reference_F, ...
                'g',reference_g,'fit',reference_fit,'iteration',k, ...
                'source',reference_source,'certificate',certificate);
        end

        scheduled_check=guarded && mod(k,opts.check_interval)==0;
        candidate_numerical_failure=false;
        info=struct('lambda',NaN,'gamma',NaN,'fallback',false);
        try
            if spec.is_halpern
                work.halpern_calls=work.halpern_calls+1;
                [xnew,info]=r4a_transform(k,x0,last_x,base,previous_base,spec);
            else
                xnew=max(0,base);info=struct('lambda',0,'gamma',0,'fallback',false);
            end
            if ~isequal(xnew,base)
                [Fnew,gnew,fitnew]=evaluate(xnew);
            else
                Fnew=Fbase;gnew=gbase;fitnew=fitbase;
            end
        catch exception
            % An invalid H candidate at a scheduled checkpoint can be
            % rejected to the already validated reference. Invalid native
            % line-search trials (before this hook) retain their existing
            % numerical-failure behavior. Unexpected exceptions propagate.
            if scheduled_check && reference.valid && ...
                    any(strcmp(exception.identifier, ...
                    {'R4A:NonfiniteObjective','R4A:NonfiniteTransform'}))
                candidate_numerical_failure=true;Fnew=Inf;
            else
                rethrow(exception);
            end
        end
        candidate_F=Fnew;keep_candidate=true;
        if scheduled_check
            assert(reference.valid,'R4A:WindowReferenceState', ...
                'The window reference must be cached before its check.');
            [keep_candidate,threshold_F]=r4a_window_decision( ...
                checkpoint_F,reference.F,candidate_F,opts.safeguard_decrease_fraction);
            work.window_checks=work.window_checks+1;
            if ~keep_candidate
                xnew=reference.x;Fnew=reference.F;gnew=reference.g;fitnew=reference.fit;
                work.window_rejections=work.window_rejections+1;
                cache=struct('valid',true,'x',xnew,'F',Fnew,'g',gnew,'fit',fitnew);
            end
            append_window_record(k,candidate_F,threshold_F,Fnew,keep_candidate,'scheduled_window');
            checkpoint_iter=k;checkpoint_F=Fnew;
            checkpoint_iters(end+1,1)=k;
            reference.valid=false;
        end
        % KKT always uses the final actual point, after any scheduled
        % window rejection. A partial final window is never flushed.
        [common_stop,stopping]=ntcpf_kkt_test(xnew,gnew,opts.stop_tolerance);
        work.kkt_checks=work.kkt_checks+1;
        % A reference search may have visited PG trials while the actual
        % candidate remained the native base. Publish the actual F/g cache.
        cache=struct('valid',true,'x',xnew,'F',Fnew,'g',gnew,'fit',fitnew);
        changed=~isequal(xnew,base);
        last_x=xnew;last_F=Fnew;last_g=gnew;last_fit=fitnew;last_iter=k;
        work.native_iterations=work.native_iterations+1;
        if scheduled_check && ~keep_candidate
            previous_base=xnew;
        else
            previous_base=max(0,base);
        end
        work.halpern_changed_steps=work.halpern_changed_steps+double(spec.is_halpern && changed);
        fallback=logical(info_field(info,'fallback',false));
        work.coefficient_fallbacks=work.coefficient_fallbacks+double(fallback);
        history.iteration(end+1,1)=k;
        history.lambda(end+1,1)=info_field(info,'lambda',info_field(info,'beta',0));
        history.gamma(end+1,1)=info_field(info,'gamma',0);
        history.base_F(end+1,1)=Fbase;
        history.native_base_minimum(end+1,1)=min(base);
        history.native_base_negative_entries(end+1,1)=negative_entries;
        history.accepted_F(end+1,1)=Fnew;
        history.changed(end+1,1)=changed;
        history.fallback(end+1,1)=fallback;
        history.candidate_F(end+1,1)=candidate_F;
        history.window_check(end+1,1)=scheduled_check;
        history.kept_candidate(end+1,1)=keep_candidate;
        history.candidate_numerical_failure(end+1,1)=candidate_numerical_failure;
        current_event='native_step';
        append_trace();
        stop=false;
        if common_stop
            stop_reason='stopping_tolerance';stop=true;
        elseif toc(run_timer)>=opts.max_time
            stop_reason='time_limit';stop=true;
        end
    end

    function continue_with_certified_pg()
        % No native calls are made after this switch. A cached reference
        % closes an unfinished window; subsequent PG steps each form a
        % one-step window with their own freshly reset certificate search.
        first_recovery=true;
        stop_reason='';
        while true
            if stopping.satisfied
                stop_reason='stopping_tolerance';break;
            elseif last_iter>=opts.max_iters
                stop_reason='iteration_limit';break;
            end
            check_time();
            next_iter=last_iter+1;
            source_checkpoint=checkpoint_iter;
            if reference.valid
                assert(first_recovery && reference.certificate.certified && ...
                    next_iter<=checkpoint_iter+opts.check_interval, ...
                    'R4A:RecoveryState','An unfinished native window has an invalid certified reference.');
                selected_x=reference.x;selected_F=reference.F;
                selected_g=reference.g;selected_fit=reference.fit;
            else
                assert(last_iter==checkpoint_iter,'R4A:RecoveryState', ...
                    'PG recovery without a cached reference must start at a checkpoint.');
                [chosen,certificate]=r4a_certify_reference(last_x,last_F,last_g, ...
                    struct('x',[],'F',Inf),@reference_value);
                [selected_F,selected_g,selected_fit]=evaluate(chosen.x);
                selected_x=chosen.x;
                assert(isequal(selected_F,chosen.F),'R4A:ReferenceCache', ...
                    'PG recovery objective differs from its gradient cache.');
                reference=struct('valid',true,'x',selected_x,'F',selected_F, ...
                    'g',selected_g,'fit',selected_fit,'iteration',next_iter, ...
                    'source',chosen.source,'certificate',certificate);
                work.reference_certifications=work.reference_certifications+1;
                work.reference_backtracks=work.reference_backtracks+certificate.backtracks;
                work.reference_pg_fallbacks=work.reference_pg_fallbacks+1;
            end
            % A completed value/gradient evaluation that exhausts the time
            % budget must not publish a partially monitored recovery point.
            check_time();
            [common_stop,next_stopping]=ntcpf_kkt_test( ...
                selected_x,selected_g,opts.stop_tolerance);
            work.kkt_checks=work.kkt_checks+1;
            if first_recovery
                event='native_recovery';trigger=native_exit_reason;
                candidate_F=Inf;
            else
                event='pg_recovery';trigger='pg_continuation';
                % This phase's candidate is the PG reference itself. It
                % is not a failed Halpern proposal or a native iteration.
                candidate_F=selected_F;
            end
            [keep,threshold]=r4a_window_decision(checkpoint_F,reference.F,candidate_F, ...
                opts.safeguard_decrease_fraction);
            append_window_record(next_iter,candidate_F,threshold,selected_F,keep,event);
            work.window_checks=work.window_checks+1;
            work.window_rejections=work.window_rejections+double(~keep);
            work.recovery_checkpoints=work.recovery_checkpoints+1;
            recovery_events.iteration(end+1,1)=next_iter;
            recovery_events.trigger{end+1,1}=trigger;
            recovery_events.source_checkpoint(end+1,1)=source_checkpoint;
            recovery_events.early_window(end+1,1)=first_recovery && ...
                next_iter-source_checkpoint<opts.check_interval;
            % Commit the selected point and its matching KKT/cache state
            % together; until here last_* still described the old point.
            last_x=selected_x;last_F=selected_F;last_g=selected_g;
            last_fit=selected_fit;last_iter=next_iter;stopping=next_stopping;
            previous_base=selected_x;
            checkpoint_iter=next_iter;checkpoint_F=selected_F;
            checkpoint_iters(end+1,1)=next_iter;
            reference.valid=false;
            cache=struct('valid',true,'x',last_x,'F',last_F,'g',last_g,'fit',last_fit);
            current_event=event;
            append_trace();
            first_recovery=false;
            if common_stop
                stop_reason='stopping_tolerance';break;
            end
        end
    end

    function append_window_record(k,candidate_F,threshold_F,actual_F,keep,event)
        window_history.iteration(end+1,1)=k;
        window_history.checkpoint_iteration(end+1,1)=checkpoint_iter;
        window_history.reference_iteration(end+1,1)=reference.iteration;
        window_history.checkpoint_F(end+1,1)=checkpoint_F;
        window_history.reference_F(end+1,1)=reference.F;
        window_history.candidate_F(end+1,1)=candidate_F;
        window_history.threshold_F(end+1,1)=threshold_F;
        window_history.safeguard_decrease_fraction(end+1,1)=opts.safeguard_decrease_fraction;
        window_history.actual_F(end+1,1)=actual_F;
        window_history.kept_candidate(end+1,1)=keep;
        window_history.reference_source{end+1,1}=reference.source;
        window_history.reference_alpha(end+1,1)=reference.certificate.alpha;
        window_history.reference_required_decrease(end+1,1)=reference.certificate.required_decrease;
        window_history.reference_observed_decrease(end+1,1)=reference.certificate.observed_decrease;
        window_history.reference_backtracks(end+1,1)=reference.certificate.backtracks;
        window_history.reference_pg_objective_evals(end+1,1)=reference.certificate.pg_objective_evals;
        window_history.reference_residual_norm(end+1,1)=reference.certificate.residual_norm;
        window_history.reference_certified(end+1,1)=reference.certificate.certified;
        window_history.event_type{end+1,1}=event;
    end

    function F=reference_value(x)
        check_time();
        work.reference_pg_evaluations=work.reference_pg_evaluations+1;
        try
            F=evaluate(x);
        catch exception
            if strcmp(exception.identifier,'R4A:NonfiniteObjective')
                % The certificate helper can shrink the projected-gradient
                % step after an overflowing trial; no failed trial is used.
                F=Inf;
            else
                rethrow(exception);
            end
        end
        check_time();
    end

    function check_time()
        if toc(run_timer)>=opts.max_time
            stop_reason='time_limit';
            error('R4A:ControlledStop','Wall-clock budget reached.');
        end
    end

    function append_trace()
        trace.t(end+1,1)=toc(run_timer);
        trace.F(end+1,1)=last_F;
        trace.fit(end+1,1)=last_fit;
        trace.kkt_rel(end+1,1)=stopping.relative_residual;
        trace.iter(end+1,1)=last_iter;
        trace.is_accepted(end+1,1)=true;
        trace.is_checkpoint(end+1,1)=guarded && last_iter==checkpoint_iter;
        trace.event_type{end+1,1}=current_event;
        if opts.store_trace_factors,trace.x(:,end+1)=last_x;end
        budget_endpoint=ntcpf_budget_endpoint(budget_endpoint,r4_unpack(last_x,problem), ...
            trace.t(end),last_iter,numel(trace.t),last_fit,last_F, ...
            stopping.relative_residual,opts.max_time);
    end
end

function value=info_field(info,name,default)
if isfield(info,name),value=info.(name);else,value=default;end
end
