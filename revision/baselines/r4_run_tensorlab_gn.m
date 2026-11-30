function result = r4_run_tensorlab_gn(problem, U0, opts)
%R4_RUN_TENSORLAB_GN Real nonnegative, matrix-free Tensorlab Gauss-Newton.
% cpd_nls supplies its CP gradient and fast J'J products. An explicit
% four-argument Algorithm bridge invokes nlsb_gndl(F,dF,lb,ub,U0,options).
% The bound-constrained optimizer, not unconstrained cpd_nls, takes steps.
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
tensorlab_root = fileparts(which('cpd_nls'));
addpath(genpath(tensorlab_root),'-begin');
dependency = r4_dependencies({'GN'},true);
for name = {'cpd_core','nlsb_gndl'}
    if ~strcmp(fileparts(which(name{1})),tensorlab_root)
        error('R4:MixedTensorlab', ...
            'cpd_nls, cpd_core and nlsb_gndl must come from the same Tensorlab installation.');
    end
end
warning_state = warning('query','cpd_core:unknownAlgorithm');
warning_guard = onCleanup(@()warning(warning_state.state,'cpd_core:unknownAlgorithm')); %#ok<NASGU>
% This expected warning concerns our explicit, verified four-to-six argument
% bridge, rather than a different or unbounded optimization routine.
warning('off','cpd_core:unknownAlgorithm');

run_timer = tic;
trace = struct('t',[],'F',[],'fit',[],'kkt_rel',[],'iter',[],'is_accepted',false(0,1));
if opts.store_trace_factors, trace.x=zeros(numel(x0),0); end
work = struct('objective_evals',0,'gradient_evals',0,'mttkrp_calls',NaN, ...
    'reconstructions',NaN,'hessian_vector_products',0, ...
    'preconditioner_applications',0,'iterations',NaN, ...
    'known_common_mttkrp_calls',0,'known_common_reconstructions',0);
stop_reason = '';
native_output = struct;
accepted_changes = 0;
preconditioner_shift_max = 0;
last_x = x0;
[initial_F,initial_g,initial_aux] = r4_objective(x0,problem);
work.objective_evals = 1; work.gradient_evals = 1;
work.known_common_mttkrp_calls = initial_aux.mttkrp_count;
work.known_common_reconstructions = initial_aux.reconstructions;
last_F = initial_F; last_g = initial_g; last_fit = initial_aux.fit;
append_trace(0,last_F,last_fit,projected_kkt(last_x,last_g));
eval_x = []; eval_F = NaN; eval_fit = NaN;
original_F = []; original_dF = struct;
preconditioner = cell(1,problem.order);

native_options = struct('Algorithm',@algorithm_bridge,'LargeScale',true, ...
    'M',false,'MaxIter',opts.max_iters,'TolFun',opts.ftol, ...
    'TolX',opts.xtol,'TolAbs',0,'Display',0, ...
    'CGMaxIter',opts.cg_max_iters,'CGTol',opts.cg_tol, ...
    'PlaneSearch',false,'JHasFullRank',false,'UseCPDI',false);
if projected_kkt(x0,initial_g) <= opts.gtol
    stop_reason = 'kkt_converged';
elseif toc(run_timer) >= opts.max_time
    stop_reason = 'time_limit';
else
    try
        [returned_U,native_output] = cpd_nls(problem.Y,U0,native_options);
        returned_U = real_factors(returned_U);
        returned_x = r4_pack(returned_U);
        % The final accepted step can terminate before the next JHF call.
        % Include it without mislabelling preceding trust-region trials.
        if ~isequal(returned_x,last_x)
            [F,g,aux] = r4_objective(returned_x,problem);
            work.objective_evals = work.objective_evals+1;
            work.gradient_evals = work.gradient_evals+1;
            work.known_common_mttkrp_calls = work.known_common_mttkrp_calls+aux.mttkrp_count;
            work.known_common_reconstructions = work.known_common_reconstructions+aux.reconstructions;
            accept(returned_x,F,g,aux.fit,false);
        end
        if isempty(stop_reason)
            if projected_kkt(last_x,last_g) <= opts.gtol
                stop_reason = 'kkt_converged';
            elseif toc(run_timer) >= opts.max_time
                stop_reason = 'time_limit';
            elseif isfield(native_output,'info')
                switch native_output.info
                    case 1, stop_reason = 'objective_tolerance';
                    case 2, stop_reason = 'step_tolerance';
                    case 3, stop_reason = 'iteration_limit';
                    case 4, stop_reason = 'absolute_objective_tolerance';
                    otherwise, stop_reason = 'native_stop';
                end
            else
                stop_reason = 'native_stop';
            end
        end
    catch exception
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
if isfield(native_output,'iterations'), work.iterations = native_output.iterations; end
work.function_evaluations = work.objective_evals;
work.gradient_evaluations = work.gradient_evals;
work.mttkrp = work.mttkrp_calls;
details = struct('engine','Tensorlab nlsb_gndl bound-constrained Gauss-Newton', ...
    'dependency',dependency,'tensorlab_root',tensorlab_root, ...
    'options',opts,'native_options',native_options,'native_output',native_output, ...
    'xi',problem.xi,'accepted_changes_observed',accepted_changes, ...
    'preconditioner','CP block-Jacobi Cholesky solves with xi*I', ...
    'preconditioner_shift_max',preconditioner_shift_max, ...
    'trace_policy','JHF is evaluated at the current accepted point; trial objectives are not logged as accepted.', ...
    'time_limit_policy','Checked at objective/gradient/JHJx/preconditioner callbacks; an individual operation may overrun the budget.', ...
    'native_ftol_definition','abs(F_new-F_old)/abs(F_initial) <= TolFun', ...
    'native_xtol_definition','norm(step)/norm(x_current) <= TolX', ...
    'validation_time',validation_time);
% Nested function handles capture the run workspace and are unnecessary in
% a saved result. Store the human-readable optimizer identity instead.
details.native_options.Algorithm = 'r4 bridge to nlsb_gndl';
details.trace_storage=struct('enabled',opts.store_trace_factors, ...
    'overhead_in_runtime',true,'policy','trace.x stores current accepted gradient points and an accepted final return; no trust-region trials.');
details.trace_iteration_definition='Number of observed changes of the accepted point; not trust-region trial attempts.';
details.halpern_safeguard=false; details.acceptance_mode='gn_native_trust_region';
result = struct('method','GN','factors',{factors},'trace',trace, ...
    'metrics',metrics,'status',stop_reason,'runtime',runtime, ...
    'validation_time',validation_time,'work',work,'details',details);
method_spec=r4_method_spec('GN');
result.method_family=method_spec.family; result.method_history=method_spec.history;
result.method_canonical_id=method_spec.canonical_id; result.method_spec=method_spec;
result.halpern_safeguard=false; result.acceptance_mode='gn_native_trust_region';

    function [U,output] = algorithm_bridge(F,dF,Ustart,options)
        if ~isstruct(dF) || ~isfield(dF,'JHF') || ~isfield(dF,'JHJx')
            error('R4:TensorlabAPI', ...
                'This Tensorlab version did not supply the documented matrix-free JHF/JHJx callbacks.');
        end
        original_F = F; original_dF = dF;
        wrapped = struct('JHF',@gradient,'JHJx',@hessian_product,'M',@apply_preconditioner);
        lower = cellfun(@(A)zeros(size(A)),Ustart,'UniformOutput',false);
        upper = cellfun(@(A)inf(size(A)),Ustart,'UniformOutput',false);
        [U,output] = nlsb_gndl(@objective,wrapped,lower,upper,Ustart,options);
    end

    function F = objective(U)
        check_time();
        x = r4_pack(real_factors(U));
        fit = real(original_F(U));
        F = fit+0.5*problem.xi*sum(x.^2);
        work.objective_evals = work.objective_evals+1;
        if ~isfinite(F), error('R4:NonfiniteObjective','Tensorlab evaluated a nonfinite objective.'); end
        eval_x = x; eval_F = F; eval_fit = fit;
        check_time();
    end

    function g = gradient(U)
        x = r4_pack(real_factors(U));
        % Tensorlab's CP gradient reuses the residual of its most recent F.
        % Its nlsb_gndl evaluates F at this accepted point first. Retain a
        % defensive cache refresh if a compatible release changes that order.
        if ~isequal(x,eval_x), objective(U); end
        base_g = original_dF.JHF(U);
        if norm(imag(base_g)) > 100*eps*max(1,norm(base_g))
            error('R4:ComplexGradient','Unexpected complex gradient for a real CP problem.');
        end
        g = real(base_g(:))+problem.xi*x;
        work.gradient_evals = work.gradient_evals+1;
        if any(~isfinite(g)), error('R4:NonfiniteObjective','Tensorlab evaluated a nonfinite gradient.'); end
        accept(x,eval_F,g,eval_fit,true);
        make_preconditioner(real_factors(U));
        check_time();
    end

    function y = hessian_product(U,v)
        check_time();
        y = original_dF.JHJx(U,v)+problem.xi*v;
        work.hessian_vector_products = work.hessian_vector_products+1;
        check_time();
    end

    function make_preconditioner(U)
        grams = cellfun(@(A)A.'*A,U,'UniformOutput',false);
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

    function y = apply_preconditioner(~,v)
        check_time();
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

    function accept(x,F,g,fit,may_stop)
        changed = ~isequal(x,last_x);
        if changed, accepted_changes = accepted_changes+1; end
        last_x = x; last_F = F; last_g = g; last_fit = fit;
        kkt = projected_kkt(x,g);
        if opts.trace && changed, append_trace(toc(run_timer),F,fit,kkt); end
        if may_stop && kkt <= opts.gtol
            stop_reason = 'kkt_converged';
            error('R4:ControlledStop','Common projected-gradient tolerance reached.');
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
        trace.iter(end+1,1) = accepted_changes;
        trace.is_accepted(end+1,1) = true;
        if opts.store_trace_factors, trace.x(:,end+1)=last_x; end
    end

    function kkt = projected_kkt(x,g)
        kkt = norm(x-max(0,x-g))/max(1,norm(x));
    end
end
