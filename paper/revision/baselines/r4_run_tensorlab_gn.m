function result = r4_run_tensorlab_gn(problem, U0, opts)
%R4_RUN_TENSORLAB_GN Real nonnegative, matrix-free Tensorlab Gauss-Newton.
% Call the documented six-argument nlsb_gndl API directly. Tensorlab's
% cpdgen/mtkrprod supply the residual and CP gradient; r4_gn_product supplies
% the analytic matrix-free J'J product. No cpd_nls Algorithm bridge is used.
% The same xi penalty is added to F, JHF and JHJx. No factor rescaling is
% performed because it would change the regularized objective.
if nargin < 3, opts = struct; end
opts = r4_options(opts);
r4_dependencies({'GN'},true);
x0 = r4_validate_start(U0,problem);

% Tensorlab uses common helper names such as kr. Temporarily give its own
% distribution precedence over this repository's legacy utils, then restore
% the exact incoming path even when an optimizer callback raises an error.
saved_path = path;
path_guard = onCleanup(@()path(saved_path)); %#ok<NASGU>
tensorlab_root = fileparts(which('nlsb_gndl'));
addpath(genpath(tensorlab_root),'-begin');
dependency = r4_dependencies({'GN'},true);
for name = {'nlsb_gndl','cpdgen','mtkrprod','mpcg'}
    if ~strcmp(fileparts(which(name{1})),tensorlab_root)
        error('R4:MixedTensorlab', ...
            'nlsb_gndl, cpdgen, mtkrprod and mpcg must come from the same Tensorlab installation.');
    end
end
run_timer = tic;
trace = struct('t',[],'F',[],'fit',[],'kkt_rel',[],'iter',[],'is_accepted',false(0,1));
if opts.store_trace_factors, trace.x=zeros(numel(x0),0); end
work = struct('objective_evals',0,'gradient_evals',0,'mttkrp_calls',0, ...
    'reconstructions',0,'hessian_vector_products',0, ...
    'preconditioner_applications',0,'iterations',NaN, ...
    'known_common_mttkrp_calls',0,'known_common_reconstructions',0, ...
    'kkt_checks',0,'gradient_cache_hits',0);
stop_reason = '';
native_output = struct;
native_status = 'not_called';
accepted_changes = 0;
accepted_outer_events = 0;
preconditioner_shift_max = 0;
last_x = x0;
[initial_F,initial_g,initial_aux] = r4_objective(x0,problem);
[initial_stop,stopping] = ntcpf_kkt_test(x0,initial_g,opts.stop_tolerance);
work.kkt_checks = 1;
work.objective_evals = 1; work.gradient_evals = 1;
work.known_common_mttkrp_calls = initial_aux.mttkrp_count;
work.known_common_reconstructions = initial_aux.reconstructions;
work.mttkrp_calls = initial_aux.mttkrp_count;
work.reconstructions = initial_aux.reconstructions;
last_F = initial_F; last_g = initial_g; last_fit = initial_aux.fit;
append_trace(toc(run_timer),last_F,last_fit,stopping.relative_residual);
eval_x = []; eval_F = NaN; eval_fit = NaN; eval_residual = [];
linearization_x = []; linearization_grams = {};
preconditioner = cell(1,problem.order);

% Use the common projected-KKT criterion at accepted iterates. Zero native
% tolerances retain only the engine's exact-stagnation/machine safeguards;
% a return caused solely by these is recorded separately from convergence.
native_options = struct('MaxIter',opts.max_iters,'TolFun',0, ...
    'TolX',0,'TolAbs',0,'Display',0, ...
    'CGMaxIter',opts.cg_max_iters,'CGTol',opts.cg_tol, ...
    'PlaneSearch',false,'JHasFullRank',false);
if initial_stop
    stop_reason = 'stopping_tolerance';
elseif toc(run_timer) >= opts.max_time
    stop_reason = 'time_limit';
else
    try
        callbacks = struct('JHF',@gradient,'JHJx',@hessian_product, ...
            'M',@apply_preconditioner);
        lower = cellfun(@(A)zeros(size(A)),U0,'UniformOutput',false);
        upper = cellfun(@(A)inf(size(A)),U0,'UniformOutput',false);
        [returned_U,native_output] = nlsb_gndl( ...
            @objective,callbacks,lower,upper,U0,native_options);
        native_status = native_label(native_output);
        returned_U = real_factors(returned_U);
        returned_x = r4_pack(returned_U);
        % The final accepted step can terminate before the next JHF call.
        % Include it without mislabelling preceding trust-region trials.
        returned_changed = ~isequal(returned_x,last_x);
        % A changed final return is an accepted outer event. For an equal
        % point require native evidence of another completed, accepted
        % iteration; a duplicate return or rejected trust-region trial is
        % not a fabricated zero-step convergence test.
        returned_event = returned_changed;
        if isfield(native_output,'iterations') && ...
                native_output.iterations > accepted_outer_events && ...
                isfield(native_output,'rho') && ~isempty(native_output.rho) && ...
                native_output.rho(end) > 0
            returned_event = true;
        end
        if returned_changed
            % A native return can occur immediately after its last accepted
            % objective evaluation, before requesting that point's JHF.
            % Reuse this residual to finish the required gradient. Never
            % reconstruct the tensor again only to apply the stopping test.
            if ~isequal(returned_x,eval_x)
                error('R4:GNFinalCache', ...
                    'Tensorlab returned an accepted point absent from its objective cache.');
            end
            g = cached_residual_gradient(returned_U);
            accept(returned_x,eval_F,g,eval_fit,false,true);
        else
            accept(returned_x,last_F,last_g,last_fit,false,returned_event);
        end
        if isempty(stop_reason)
            if toc(run_timer) >= opts.max_time
                stop_reason = 'time_limit';
            elseif isfield(native_output,'info')
                switch native_output.info
                    case {1,2}, stop_reason = 'native_stagnation';
                    case 3, stop_reason = 'iteration_limit';
                    otherwise, stop_reason = 'native_stop_before_common_tolerance';
                end
            else
                stop_reason = 'native_stop_before_common_tolerance';
            end
        end
    catch exception
        if isempty(stop_reason), rethrow(exception); end
        native_status = ['adapter_',stop_reason];
    end
end
append_trace(toc(run_timer),last_F,last_fit,stopping.relative_residual);
runtime = toc(run_timer);
trace.t(end) = runtime;
factors = r4_unpack(last_x,problem);
validation_clock = tic;
metrics = r4_metrics(factors,problem);
validation_time = toc(validation_clock);
% Keep timed online values in the trace. Independent validation below must
% not backdate a KKT threshold crossing or overwrite the stop decision.
if isfield(native_output,'iterations')
    work.iterations = native_output.iterations;
else
    work.iterations = accepted_outer_events;
end
work.function_evaluations = work.objective_evals;
work.gradient_evaluations = work.gradient_evals;
work.mttkrp = work.mttkrp_calls;
details = struct('engine','Tensorlab nlsb_gndl bound-constrained Gauss-Newton', ...
    'entry_point','nlsb_gndl (direct six-argument API)', ...
    'dependency',dependency,'tensorlab_root',tensorlab_root, ...
    'options',opts,'native_options',native_options,'native_output',native_output, ...
    'native_status',native_status, ...
    'xi',problem.xi,'accepted_changes_observed',accepted_changes, ...
    'accepted_outer_events_observed',accepted_outer_events, ...
    'preconditioner','CP block-Jacobi Cholesky solves with xi*I', ...
    'gradient_kernel','Tensorlab mtkrprod of the cached direct residual plus xi*U', ...
    'gn_product_kernel','r4_gn_product: analytic matrix-free CP J''J*v + xi*v', ...
    'preconditioner_shift_max',preconditioner_shift_max, ...
    'trace_policy','JHF is evaluated at the current accepted point; trial objectives are not logged as accepted.', ...
    'time_limit_policy','Checked at objective/gradient/JHJx/preconditioner callbacks; an individual operation may overrun the budget.', ...
    'stopping_rule','projected_kkt_relative_v1', ...
    'stop_tolerance',opts.stop_tolerance,'stopping',stopping, ...
    'native_stop_policy','TolFun=TolX=TolAbs=0; exact native stagnation and machine safeguards may still stop before the common criterion and are reported separately.', ...
    'kkt_policy','The initial point and every accepted outer point use the common normalized projected-gradient residual. JHF gradients are reused; a final accepted point reuses its objective residual if its JHF was not yet requested.', ...
    'validation_policy','Final metrics are independent untimed validation; trace values and stopping status retain the timed online computations.', ...
    'validation_time',validation_time);
details.trace_storage=struct('enabled',opts.store_trace_factors, ...
    'overhead_in_runtime',true,'policy','trace.x stores current accepted gradient points and an accepted final return; no trust-region trials.');
details.trace_iteration_definition='Number of confirmed accepted outer events; not trust-region trial attempts.';
details.halpern_safeguard=false; details.acceptance_mode='gn_native_trust_region';
result = struct('method','GN','factors',{factors},'trace',trace, ...
    'metrics',metrics,'status',stop_reason,'runtime',runtime, ...
    'validation_time',validation_time,'work',work,'details',details, ...
    'stopping',stopping);
method_spec=r4_method_spec('GN');
result.method_family=method_spec.family; result.method_history=method_spec.history;
result.method_canonical_id=method_spec.canonical_id; result.method_spec=method_spec;
result.halpern_safeguard=false; result.acceptance_mode='gn_native_trust_region';

    function F = objective(U)
        check_time();
        U = real_factors(U);
        x = r4_pack(U);
        residual = reshape(cpdgen(U),problem.dims)-problem.Y;
        fit = 0.5*sum(residual(:).^2);
        F = fit+0.5*problem.xi*sum(x.^2);
        work.objective_evals = work.objective_evals+1;
        work.reconstructions = work.reconstructions+1;
        if ~isfinite(F), error('R4:NonfiniteObjective','Tensorlab evaluated a nonfinite objective.'); end
        eval_x = x; eval_F = F; eval_fit = fit; eval_residual = residual;
        check_time();
    end

    function g = gradient(U)
        U = real_factors(U);
        x = r4_pack(U);
        % Reuse the residual of the most recent objective evaluation.
        % nlsb_gndl evaluates F at this accepted point first. Retain a
        % defensive cache refresh if a compatible release changes that order.
        if ~isequal(x,eval_x), objective(U); end
        if isequal(x,last_x)
            % The initial full gradient and any repeated current-point
            % request are already available. A trial residual never enters
            % this accepted-gradient cache.
            g = last_g;
            work.gradient_cache_hits = work.gradient_cache_hits+1;
        else
            g = cached_residual_gradient(U);
        end
        accept(x,eval_F,g,eval_fit,true,~isequal(x,last_x));
        refresh_linearization(U,x);
        check_time();
    end

    function g = cached_residual_gradient(U)
        % The engine itself requested this gradient at an accepted point,
        % or just returned that point before its next JHF callback. The
        % scalar objective's cached residual supplies every contraction.
        G = cell(1,problem.order);
        for n = 1:problem.order
            G{n} = full(mtkrprod(eval_residual,U,n))+problem.xi*U{n};
        end
        g = r4_pack(G);
        work.gradient_evals = work.gradient_evals+1;
        work.mttkrp_calls = work.mttkrp_calls+problem.order;
        if any(~isfinite(g)), error('R4:NonfiniteObjective','Tensorlab evaluated a nonfinite gradient.'); end
    end

    function y = hessian_product(U,v)
        check_time();
        U = real_factors(U);
        refresh_linearization(U,r4_pack(U));
        y = r4_gn_product(U,v,problem.xi,linearization_grams);
        work.hessian_vector_products = work.hessian_vector_products+1;
        check_time();
    end

    function refresh_linearization(U,x)
        if isequal(x,linearization_x), return; end
        % Keep this cache separate from the trial-objective residual cache:
        % a rejected trial must not change the current GN linearization.
        grams = cellfun(@(A)A.'*A,U,'UniformOutput',false);
        make_preconditioner(grams);
        linearization_grams = grams;
        linearization_x = x;
    end

    function make_preconditioner(grams)
        for n = 1:problem.order
            H = ones(problem.rank);
            for m = [1:n-1,n+1:problem.order], H = H.*grams{m}; end
            H = 0.5*(H+H.')+problem.xi*eye(problem.rank);
            [L,flag] = chol(H,'lower');
            shift = 0;
            if flag
                shift = 64*eps*max(1,norm(H,'fro'));
                for attempt = 1:8
                    [L,flag] = chol(H+shift*eye(problem.rank),'lower');
                    if ~flag, break; end
                    shift = 10*shift;
                end
            end
            if flag, error('R4:Preconditioner','Could not construct a finite SPD CP preconditioner.'); end
            preconditioner{n} = L;
            preconditioner_shift_max = max(preconditioner_shift_max,shift);
        end
    end

    function y = apply_preconditioner(U,v)
        check_time();
        U = real_factors(U);
        refresh_linearization(U,r4_pack(U));
        y = zeros(size(v));
        for n = 1:problem.order
            idx = problem.offsets(n)+1:problem.offsets(n+1);
            B = reshape(v(idx),problem.dims(n),problem.rank);
            L = preconditioner{n};
            X = (L.'\(L\B.')).';
            y(idx) = X(:);
        end
        work.preconditioner_applications = work.preconditioner_applications+1;
        check_time();
    end

    function accept(x,F,g,fit,may_stop,outer_event)
        changed = ~isequal(x,last_x);
        if changed, accepted_changes = accepted_changes+1; end
        if outer_event
            accepted_outer_events = accepted_outer_events+1;
        end
        % KKT depends on the current point, so repeated-current/final
        % requests can be checked without fabricating a zero-step event.
        [common_stop,stopping] = ntcpf_kkt_test(x,g,opts.stop_tolerance);
        work.kkt_checks = work.kkt_checks+1;
        last_x = x; last_F = F; last_g = g; last_fit = fit;
        if opts.trace && outer_event
            append_trace(toc(run_timer),F,fit,stopping.relative_residual);
        end
        if common_stop
            stop_reason = 'stopping_tolerance';
            if may_stop
                error('R4:ControlledStop','Common projected-KKT stopping criterion reached.');
            end
        end
    end

    function check_time()
        if toc(run_timer) >= opts.max_time
            stop_reason = 'time_limit';
            error('R4:ControlledStop','Wall-clock budget reached.');
        end
    end

    function U = real_factors(U)
        for j = 1:numel(U)
            if any(imag(U{j}(:)) ~= 0)
                error('R4:ComplexFactors','Tensorlab left the imposed real bounds.');
            end
            U{j} = real(U{j});
        end
    end

    function append_trace(t,F,fit,kkt)
        trace.t(end+1,1) = t;
        trace.F(end+1,1) = F;
        trace.fit(end+1,1) = fit;
        trace.kkt_rel(end+1,1) = kkt;
        trace.iter(end+1,1) = accepted_outer_events;
        trace.is_accepted(end+1,1) = true;
        if opts.store_trace_factors, trace.x(:,end+1)=last_x; end
    end

    function label = native_label(output)
        if ~isfield(output,'info')
            label = 'native_return';
            return;
        end
        switch output.info
            case 1, label = 'native_function_stagnation';
            case 2, label = 'native_step_stagnation';
            case 3, label = 'native_iteration_limit';
            case 4, label = 'native_absolute_objective';
            otherwise, label = sprintf('native_info_%g',output.info);
        end
    end
end
