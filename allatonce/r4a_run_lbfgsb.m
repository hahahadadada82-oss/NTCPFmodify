function result = r4a_run_lbfgsb(problem,U0,opts,spec)
%R4A_RUN_LBFGSB Whole-variable Halpern transform inside one native solve.
% T is one accepted native L-BFGS-B step over ALL factors. Curvature memory
% survives across steps; when H changes x, secants use the actual new x/g.
% The plain base uses the same gateway with final nonnegative projection
% (the identity for an already feasible native proposal).
opts=r4a_options(opts);
if ~strcmp(spec.base_method,'L-BFGS-B')
    error('R4A:MethodSpec','This adapter requires base_method=''L-BFGS-B''.');
end
if exist('r4a_lbfgsb_mex','file')~=3
    error('R4A:LBFGSBDependency', ...
        'Build the separate hook once with r4a_build_lbfgsb(lbfgsb_root).');
end
x0=r4_validate_start(U0,problem);
run_timer=tic;
work=struct('objective_evals',0,'gradient_evals',0,'mttkrp_calls',0, ...
    'reconstructions',0,'hessian_vector_products',0, ...
    'preconditioner_applications',0,'iterations',0,'kkt_checks',0, ...
    'halpern_calls',0,'halpern_changed_steps',0,'coefficient_fallbacks',0, ...
    'native_base_projections',0,'native_base_negative_coordinates',0);
trace=struct('t',[],'F',[],'fit',[],'kkt_rel',[],'iter',[], ...
    'is_accepted',false(0,1));
if opts.store_trace_factors,trace.x=zeros(numel(x0),0);end
history=struct('iteration',[],'lambda',[],'gamma',[],'base_F',[], ...
    'accepted_F',[],'changed',false(0,1),'fallback',false(0,1), ...
    'native_base_minimum',[],'native_base_negative_entries',[]);
cache=struct('valid',false,'x',[],'F',NaN,'g',[],'fit',NaN);
stop_reason='';native_error=struct('identifier','','message','');
last_x=x0;previous_base=x0;last_iter=0;
[last_F,last_g,last_fit]=evaluate(x0);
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
    'operator_definition','One native line-search-accepted joint-factor step.', ...
    'memory_policy',['Retain earlier native curvature history. For a changed ' ...
    'Halpern point, form s and y from actual consecutive accepted x/g; ' ...
    'skip nonpositive or negligible curvature; refresh active-point gradient.'], ...
    'native_stopping_policy',['factr=pgtol=0. Disable native function-drop ' ...
    'stagnation only for an externally changed point, because unchecked H ' ...
    'may be nonmonotone. Unchanged native steps retain native safeguards.'], ...
    'native_boundary_policy',['Allow finite signed native candidates before projection. ' ...
    'Use the existing projected base inside halpernstep and project the final ' ...
    'actual point. Store the projected base in BF history. Evaluate F/g only ' ...
    'at the actual final point when it differs from the raw cached native point; ' ...
    'pass that same point and gradient to the native secant update.'], ...
    'base_F_definition','Objective at the raw native line-search-accepted base.', ...
    'acceptance_mode',opts.acceptance,'halpern_safeguard',false, ...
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
    'halpern_safeguard',false,'acceptance_mode',opts.acceptance);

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
        % uses the same final nonnegative projection. Do not evaluate an
        % intermediate projected base: only the final actual x needs F/g.
        negative_entries=nnz(base<0);
        work.native_base_projections=work.native_base_projections+double(negative_entries>0);
        work.native_base_negative_coordinates=work.native_base_negative_coordinates+negative_entries;
        if spec.is_halpern
            [xnew,info]=r4a_transform(k,x0,last_x,base,previous_base,spec);
            work.halpern_calls=work.halpern_calls+1;
        else
            xnew=max(0,base);info=struct('lambda',0,'gamma',0,'fallback',false);
        end
        changed=~isequal(xnew,base);
        if changed
            [Fnew,gnew,fitnew]=evaluate(xnew);
        else
            Fnew=Fbase;gnew=gbase;fitnew=fitbase;
        end
        % All current Class 1 trials use acceptance='always'. There is no
        % extra monotonicity test or hidden rejection of a finite H point.
        if ~strcmp(opts.acceptance,'always')
            error('R4A:Acceptance','This pilot supports acceptance=''always'' only.');
        end
        [common_stop,stopping]=ntcpf_kkt_test(xnew,gnew,opts.stop_tolerance);
        work.kkt_checks=work.kkt_checks+1;
        last_x=xnew;last_F=Fnew;last_g=gnew;last_fit=fitnew;last_iter=k;
        previous_base=max(0,base);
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
        if opts.store_trace_factors,trace.x(:,end+1)=last_x;end
    end
end

function value=info_field(info,name,default)
if isfield(info,name),value=info.(name);else,value=default;end
end
