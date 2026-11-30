function result = r4_run_lbfgsb(problem, U0, opts)
%R4_RUN_LBFGSB Nonnegative all-at-once L-BFGS-B using the official C MEX.
% The optimizer is Stephen Becker's L-BFGS-B-C distribution. This adapter
% supplies the common regularized objective and lower bounds; it does not
% reimplement L-BFGS-B. See README.md for the pinned source and compilation.
%
% Its MEX callback supplies (x, number_of_completed_iterations). Several
% line-search trials share a counter. Only the last evaluation before that
% counter advances is known to have been accepted and is logged here.
if nargin < 3, opts = struct; end
opts = r4_options(opts);
dependency = r4_dependencies({'L-BFGS-B'},true);
x0 = r4_validate_start(U0,problem);
run_timer = tic;
work = struct('objective_evals',0,'gradient_evals',0,'mttkrp_calls',0, ...
    'reconstructions',0,'hessian_vector_products',0, ...
    'preconditioner_applications',0,'iterations',NaN);
trace = struct('t',[],'F',[],'fit',[],'kkt_rel',[],'iter',[],'is_accepted',false(0,1));
if opts.store_trace_factors, trace.x=zeros(numel(x0),0); end
stop_reason = '';
last_x = x0; last_F = NaN; last_fit = NaN; last_g = [];
last_iter = 0;
pending = struct('valid',false,'x',[],'F',NaN,'fit',NaN, ...
    'g',[],'counter',0);
[initial_F,initial_g,initial_aux] = evaluate(x0);
initial_kkt = projected_kkt(x0,initial_g);
last_F = initial_F; last_fit = initial_aux.fit; last_g = initial_g;
append_trace(0,initial_F,initial_aux.fit,initial_kkt);
native_task = NaN; native_iterations = NaN; native_total_iterations = NaN;
native_f = NaN;
if initial_kkt <= opts.gtol
    stop_reason = 'kkt_converged';
elseif toc(run_timer) >= opts.max_time
    stop_reason = 'time_limit';
else
    lower = zeros(size(x0)); upper = inf(size(x0));
    if ispc, bound_type = int32(ones(size(x0)));
    else, bound_type = int64(ones(size(x0))); end
    % The C library uses factr*eps for its objective-reduction threshold.
    % pgtol=0 avoids substituting its different infinity-norm criterion for
    % the explicitly reported common projected-gradient stopping target.
    factr = opts.ftol/eps;
    try
        [native_f,x_returned,native_task,native_iterations,native_total_iterations] = ...
            lbfgsb_wrapper(opts.lbfgs_memory,x0+0,lower,upper,bound_type, ...
                @callback,factr,0,-1,opts.max_iters,opts.max_total_iters);
        % A normal NEW_X/convergence return is accepted. ABNORMAL restores
        % the previous accepted point in the official setulb implementation.
        accepted_return = native_task == 2 || native_task == 3 || ...
            (native_task >= 20 && native_task <= 25);
        if accepted_return
            [returned_F,returned_g,returned_fit] = known_or_evaluate(x_returned);
            accept(x_returned,returned_F,returned_g,returned_fit, ...
                native_iterations,false);
        end
        if isempty(stop_reason)
            if projected_kkt(last_x,last_g) <= opts.gtol
                stop_reason = 'kkt_converged';
            elseif toc(run_timer) >= opts.max_time
                stop_reason = 'time_limit';
            elseif native_task == 3
                stop_reason = 'line_search_failure';
            elseif native_task == 22
                stop_reason = 'objective_tolerance';
            elseif native_iterations >= opts.max_iters
                stop_reason = 'iteration_limit';
            elseif native_total_iterations >= opts.max_total_iters
                stop_reason = 'internal_call_limit';
            else
                stop_reason = 'native_stop';
            end
        end
    catch exception
        % A MATLAB callback exception aborts mexCallMATLAB. Preserve only the
        % last confirmed accepted point. Other errors must remain visible.
        if isempty(stop_reason), rethrow(exception); end
    end
end
append_trace(toc(run_timer),last_F,last_fit,projected_kkt(last_x,last_g));
runtime = toc(run_timer);
trace.t(end) = runtime;
factors = r4_unpack(last_x,problem);
validation_clock = tic;
metrics = r4_metrics(factors,problem);
validation_time = toc(validation_clock);
trace.F(end) = metrics.objective;
trace.fit(end) = metrics.fit;
trace.kkt_rel(end) = metrics.kkt_rel;
if metrics.kkt_rel <= opts.gtol, stop_reason = 'kkt_converged'; end
if isfinite(native_iterations), work.iterations = native_iterations;
else, work.iterations = last_iter; end
work.function_evaluations = work.objective_evals;
work.gradient_evaluations = work.gradient_evals;
work.mttkrp = work.mttkrp_calls;
details = struct('engine','official L-BFGS-B-C MEX', ...
    'interface_reference_commit','164463486a20a5185dd087c2636b6b278a297e4b', ...
    'dependency',dependency,'options',opts,'xi',problem.xi, ...
    'native_task',native_task,'native_objective',native_f, ...
    'native_iterations',native_iterations, ...
    'native_internal_calls',native_total_iterations, ...
    'trace_policy','Accepted points detected from MEX completed-iteration counter; recognition timestamps are conservative.', ...
    'time_limit_policy','Checked at callbacks; an individual native calculation may overrun the wall-clock budget.', ...
    'validation_time',validation_time, ...
    'native_ftol_definition','(F_old-F_new)/max(1,abs(F_old),abs(F_new)) <= ftol', ...
    'xtol_definition','norm(x_new-x_old)/max(1,norm(x_old)) <= xtol');
details.trace_storage=struct('enabled',opts.store_trace_factors, ...
    'overhead_in_runtime',true,'policy','trace.x stores only confirmed accepted points; no line-search trials.');
details.trace_iteration_definition='Official MEX completed-iteration counter at acceptance recognition.';
details.halpern_safeguard=false; details.acceptance_mode='lbfgsb_native';
result = struct('method','L-BFGS-B','factors',{factors},'trace',trace, ...
    'metrics',metrics,'status',stop_reason,'runtime',runtime, ...
    'validation_time',validation_time,'work',work,'details',details);
method_spec=r4_method_spec('L-BFGS-B');
result.method_family=method_spec.family; result.method_history=method_spec.history;
result.method_canonical_id=method_spec.canonical_id; result.method_spec=method_spec;
result.halpern_safeguard=false; result.acceptance_mode='lbfgsb_native';

    function [F,g,aux] = evaluate(x)
        [F,g,aux] = r4_objective(x,problem);
        work.objective_evals = work.objective_evals+1;
        work.gradient_evals = work.gradient_evals+1;
        work.mttkrp_calls = work.mttkrp_calls+aux.mttkrp_count;
        work.reconstructions = work.reconstructions+aux.reconstructions;
        if ~isfinite(F) || any(~isfinite(g))
            error('R4:NonfiniteObjective','L-BFGS-B encountered a nonfinite objective or gradient.');
        end
    end

    function [F,g] = callback(x,counter)
        if pending.valid && counter > pending.counter
            accept(pending.x,pending.F,pending.g,pending.fit,counter,true);
        end
        check_time();
        % Reuse the already evaluated initial point only on the first call.
        if ~pending.valid && counter == 0 && isequal(x,x0)
            F = initial_F; g = initial_g; fit = initial_aux.fit;
        else
            [F,g,aux] = evaluate(x); fit = aux.fit;
        end
        % The official C callback reuses the RHS[1] numeric buffer and writes
        % into it directly before its next call. Force a MATLAB data copy:
        % merely retaining x would let the next trial overwrite this point.
        pending = struct('valid',true,'x',x+0,'F',F,'fit',fit, ...
            'g',g,'counter',counter);
        check_time();
    end

    function [F,g,fit] = known_or_evaluate(x)
        if pending.valid && isequal(x,pending.x)
            F = pending.F; g = pending.g; fit = pending.fit;
        elseif isequal(x,last_x)
            F = last_F; g = last_g; fit = last_fit;
        else
            [F,g,aux] = evaluate(x); fit = aux.fit;
        end
    end

    function accept(x,F,g,fit,iteration,may_stop)
        changed = ~isequal(x,last_x);
        relative_step = norm(x-last_x)/max(1,norm(last_x));
        last_x = x; last_F = F; last_g = g; last_fit = fit;
        last_iter = max(last_iter,iteration);
        kkt = projected_kkt(x,g);
        if opts.trace && changed, append_trace(toc(run_timer),F,fit,kkt); end
        if may_stop && kkt <= opts.gtol
            stop_reason = 'kkt_converged';
            error('R4:ControlledStop','Common projected-gradient tolerance reached.');
        elseif may_stop && changed && relative_step <= opts.xtol
            stop_reason = 'step_tolerance';
            error('R4:ControlledStop','Common relative-step tolerance reached.');
        end
    end

    function check_time()
        if toc(run_timer) >= opts.max_time
            stop_reason = 'time_limit';
            error('R4:ControlledStop','Wall-clock budget reached.');
        end
    end

    function append_trace(t,F,fit,kkt)
        trace.t(end+1,1) = t;
        trace.F(end+1,1) = F;
        trace.fit(end+1,1) = fit;
        trace.kkt_rel(end+1,1) = kkt;
        trace.iter(end+1,1) = last_iter;
        trace.is_accepted(end+1,1) = true;
        if opts.store_trace_factors
            % last_x is updated only by accept(); pending MEX trial buffers
            % are copied before acceptance and are never stored here.
            trace.x(:,end+1)=last_x;
        end
    end

    function kkt = projected_kkt(x,g)
        kkt = norm(x-max(0,x-g))/max(1,norm(x));
    end
end
