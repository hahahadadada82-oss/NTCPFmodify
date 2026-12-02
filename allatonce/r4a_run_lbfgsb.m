function result = r4a_run_lbfgsb(problem,U0,opts,spec)
%R4A_RUN_LBFGSB Whole-variable Halpern transform inside one native solve.
% T is one accepted native L-BFGS-B step over ALL factors. Curvature memory
% survives across steps; when H changes x, secants use the actual new x/g.
% The plain base uses the same gateway with final nonnegative projection
% (the identity for an already feasible native proposal).
% A checked window caches the FIRST native base after its checkpoint and
% applies the paper's half-reference-descent test at the window end. On
% rejection only the point is replaced; native curvature state is retained.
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
x0=r4_validate_start(U0,problem);
run_timer=tic;
work=struct('objective_evals',0,'gradient_evals',0,'mttkrp_calls',0, ...
    'reconstructions',0,'hessian_vector_products',0, ...
    'preconditioner_applications',0,'iterations',0,'kkt_checks',0, ...
    'halpern_calls',0,'halpern_changed_steps',0,'coefficient_fallbacks',0, ...
    'native_base_projections',0,'native_base_negative_coordinates',0, ...
    'window_checks',0,'window_rejections',0,'window_reference_reuses',0);
trace=struct('t',[],'F',[],'fit',[],'kkt_rel',[],'iter',[], ...
    'is_accepted',false(0,1),'is_checkpoint',false(0,1));
if opts.store_trace_factors,trace.x=zeros(numel(x0),0);end
history=struct('iteration',[],'lambda',[],'gamma',[],'base_F',[], ...
    'accepted_F',[],'changed',false(0,1),'fallback',false(0,1), ...
    'native_base_minimum',[],'native_base_negative_entries',[], ...
    'candidate_F',[],'window_check',false(0,1), ...
    'kept_candidate',false(0,1),'candidate_numerical_failure',false(0,1));
window_history=struct('iteration',[],'checkpoint_iteration',[], ...
    'reference_iteration',[],'checkpoint_F',[],'reference_F',[], ...
    'candidate_F',[],'threshold_F',[],'actual_F',[], ...
    'kept_candidate',false(0,1));
cache=struct('valid',false,'x',[],'F',NaN,'g',[],'fit',NaN);
reference=struct('valid',false,'x',[],'F',NaN,'g',[],'fit',NaN,'iteration',NaN);
stop_reason='';native_error=struct('identifier','','message','');
last_x=x0;previous_base=x0;last_iter=0;
[last_F,last_g,last_fit]=evaluate(x0);
checkpoint_iter=0;checkpoint_F=last_F;checkpoint_iters=0;
[initial_stop,stopping]=ntcpf_kkt_test(last_x,last_g,opts.stop_tolerance);
work.kkt_checks=work.kkt_checks+1;
append_trace();
native=struct('task',NaN,'iterations',0,'internal_calls',0, ...
    'changed_steps',0,'skipped_updates',0,'memory_pairs',0, ...
    'native_updates',0,'stopped_by_hook',0);
if initial_stop
    stop_reason='stopping_tolerance';
elseif toc(run_timer)>=opts.max_time
    stop_reason='time_limit';
else
    try
        [returned_x,returned_F,returned_g,native]=r4a_lbfgsb_mex( ...
            x0,opts.lbfgs_memory,opts.max_iters,opts.max_total_iters, ...
            @objective,@accepted_step);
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
        elseif any(strcmp(exception.identifier,{'R4A:NonfiniteObjective', ...
                'R4A:LBFGSBFinite','R4A:NonfiniteTransform'}))
            stop_reason='numerical_failure';
            native_error=struct('identifier',exception.identifier,'message',exception.message);
            fprintf('%s: numerical_failure (%s)\n',spec.id,exception.message);
        else
            rethrow(exception);
        end
        % Controlled wall-clock aborts retain the last confirmed actual
        % iterate, never an unaccepted line-search or Halpern trial.
    end
end
runtime=toc(run_timer);
if isempty(trace.t) || trace.iter(end)~=last_iter || trace.t(end)<runtime
    append_trace();
end
runtime=toc(run_timer);trace.t(end)=runtime;
work.iterations=last_iter;
work.function_evaluations=work.objective_evals;
work.gradient_evaluations=work.gradient_evals;
work.mttkrp=work.mttkrp_calls;
factors=r4_unpack(last_x,problem);
validation_clock=tic;
metrics=r4_metrics(factors,problem);
validation_time=toc(validation_clock);
details=struct('engine','continuous native L-BFGS-B-C with accepted-step hook', ...
    'base_method','L-BFGS-B','options',opts,'xi',problem.xi, ...
    'native_output',native,'native_error',native_error,'halpern_history',history, ...
    'window_history',window_history, ...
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
    'after a window rejection. Reuse F/g at identical cached points; evaluate a ' ...
    'projected first-window reference only if raw native feasibility requires it; ' ...
    'pass that same point and gradient to the native secant update.'], ...
    'base_F_definition','Objective at the raw native line-search-accepted base.', ...
    'acceptance_mode',acceptance_mode,'halpern_safeguard',guarded, ...
    'num_checks',work.window_checks,'num_rollbacks',work.window_rejections, ...
    'check_interval',opts.check_interval,'checkpoint_iters',checkpoint_iters, ...
    'returned_is_checkpoint',guarded && last_iter==checkpoint_iter, ...
    'window_policy',['When enabled, cache B=T(Z) at the first native accepted step ' ...
    'after checkpoint Z. Every q accepted steps keep H iff F(H)<=F(Z)+' ...
    '0.5*(F(B)-F(Z)); otherwise use cached B. F includes ridge regularization. ' ...
    'Native curvature memory is retained, not rewound. Partial final windows ' ...
    'are not flushed; common KKT is tested at every actual outer point.'], ...
    'stopping_rule','projected_kkt_relative_v1', ...
    'stop_tolerance',opts.stop_tolerance,'stopping',stopping, ...
    'trace_policy','Initial point and every actual accepted outer point; no trial points.', ...
    'time_limit_policy','Checked at objective and accepted-step callbacks; individual computations can overrun.', ...
    'validation_time',validation_time, ...
    'theory_scope',['Exploratory whole-variable extension. The accepted H ' ...
    'point is not asserted to satisfy the native Wolfe conditions or the ' ...
    'paper blockwise safeguarded theorem.']);
% The shared compact writer drops raw native_output. These eight scalar
% state counters are useful for checking retained memory and skipped pairs.
details.native_state_summary=native;
build_file=fullfile(fileparts(mfilename('fullpath')),'generated','r4a_lbfgsb_build.mat');
if isfile(build_file)
    build=load(build_file,'build_info');details.build_info=build.build_info;
end
result=struct('method',spec.id,'method_spec',spec, ...
    'method_family','all-at-once','method_canonical_id',spec.id, ...
    'method_history',spec.halpern_method, ...
    'factors',{factors},'trace',trace,'metrics',metrics, ...
    'status',stop_reason,'runtime',runtime,'validation_time',validation_time, ...
    'work',work,'details',details,'stopping',stopping, ...
    'halpern_safeguard',guarded,'acceptance_mode',acceptance_mode);

    function [F,g,fit]=evaluate(x)
        if cache.valid && isequal(x,cache.x)
            F=cache.F;g=cache.g;fit=cache.fit;return;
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
        check_time();
        [F,g]=evaluate(x);
        check_time();
    end

    function [xnew,Fnew,gnew,stop]=accepted_step(base,Fbase,gbase,k)
        check_time();
        if ~cache.valid || ~isequal(cache.x,base) || ...
                ~isequal(cache.F,Fbase) || ~isequal(cache.g,gbase)
            error('R4A:LBFGSBCache','Accepted native point missing from the objective cache.');
        end
        fitbase=cache.fit;
        % Candidates need not be feasible BEFORE projection. In particular,
        % native t+step*d arithmetic can leave a boundary entry slightly
        % negative. halpernstep already projects its base; the BASE control
        % uses the same final nonnegative projection. In checked mode the
        % first projected base is also the reference saved for this window.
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
                    [reference_F,reference_g,reference_fit]=evaluate(reference_x);
                end
                % Validate the original reference-descent premise before
                % committing any point in this window. No relaxed or
                % alternative threshold is substituted on roundoff.
                r4a_window_decision(checkpoint_F,reference_F,reference_F);
            catch exception
                switch exception.identifier
                    case 'R4A:ReferenceRoundoff'
                        stop_reason='reference_roundoff_limit';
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
                'g',reference_g,'fit',reference_fit,'iteration',k);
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
                checkpoint_F,reference.F,candidate_F);
            work.window_checks=work.window_checks+1;
            if ~keep_candidate
                xnew=reference.x;Fnew=reference.F;gnew=reference.g;fitnew=reference.fit;
                work.window_rejections=work.window_rejections+1;
                cache=struct('valid',true,'x',xnew,'F',Fnew,'g',gnew,'fit',fitnew);
            end
            window_history.iteration(end+1,1)=k;
            window_history.checkpoint_iteration(end+1,1)=checkpoint_iter;
            window_history.reference_iteration(end+1,1)=reference.iteration;
            window_history.checkpoint_F(end+1,1)=checkpoint_F;
            window_history.reference_F(end+1,1)=reference.F;
            window_history.candidate_F(end+1,1)=candidate_F;
            window_history.threshold_F(end+1,1)=threshold_F;
            window_history.actual_F(end+1,1)=Fnew;
            window_history.kept_candidate(end+1,1)=keep_candidate;
            checkpoint_iter=k;checkpoint_F=Fnew;
            checkpoint_iters(end+1,1)=k;
            reference.valid=false;
        end
        % KKT always uses the final actual point, after any scheduled
        % window rejection. A partial final window is never flushed.
        [common_stop,stopping]=ntcpf_kkt_test(xnew,gnew,opts.stop_tolerance);
        work.kkt_checks=work.kkt_checks+1;
        changed=~isequal(xnew,base);
        last_x=xnew;last_F=Fnew;last_g=gnew;last_fit=fitnew;last_iter=k;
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
        append_trace();
        stop=false;
        if common_stop
            stop_reason='stopping_tolerance';stop=true;
        elseif toc(run_timer)>=opts.max_time
            stop_reason='time_limit';stop=true;
        end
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
        if opts.store_trace_factors,trace.x(:,end+1)=last_x;end
    end
end

function value=info_field(info,name,default)
if isfield(info,name),value=info.(name);else,value=default;end
end
