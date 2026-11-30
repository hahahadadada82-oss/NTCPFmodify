function [check_record,U_oldproj,V_oldproj,W_oldproj,out] = HalpernBCD(Y,r,check,opt)
% Revised Halpern/ridge-HALS with a fixed one-pass reference safeguard.
% check=1: only accepted checkpoints are returned. check=0: empirical mode.
% With epsilon>0, unsafeguarded runs check the paper stopping rule after
% every accepted sweep, using the unregularized fit and consecutive factors.
% trace_objective controls recording; safeguard checks remain separate.
% All work, including diagnostics and reference sweeps, is in wall-clock time.

if nargin < 3 || isempty(check), check = 0; end
if nargin < 4 || isempty(opt), opt = struct(); end
if ~isscalar(check) || ~(check==0 || check==1)
    error('HalpernBCD:InvalidSafeguard','check must be 0 or 1.');
end
clock_start = tic;
[U,V,W,timemax,itermax,inneritermax,stepmethod,modify,history, ...
    epsilon,isStore,Ustore,Vstore,Wstore,xi,settings] = ini(opt,r);
X = {U,V,W}; anchor = X; previous_operator = X;
if any([size(U,1),size(V,1),size(W,1)] ~= [size(Y,1),size(Y,2),size(Y,3)])
    error('HalpernBCD:TensorDimensions','Factor rows must match tensor dimensions.');
end
[normY2,Y_mode] = dim_norm_mode(Y);
[F0,f0,current_cache,initial_info] = ntcpf_regobjective(normY2,Y_mode,U,V,W,xi);
Z = X; F_checkpoint = F0; f_checkpoint = f0; accepted_iteration = 0;
verified = X; verified_F = F0; verified_f = f0; verified_iteration = 0;
stop_X = X; stop_f = f0;
[~,stopping] = ntcpf_stopping_test(X,{},f0,[],epsilon);
verified_stopping = stopping;
q = settings.check_interval;
t0 = toc(clock_start);

check_record = zeros(1,0);
checkpoint_iters = zeros(1,0); checkpoint_f = zeros(1,0);
checkpoint_fit = zeros(1,0); checkpoint_t = zeros(1,0);
candidate_f = zeros(1,0); reference_f = zeros(1,0);
checkpoint_before_f = zeros(1,0); interval_sweeps = zeros(1,0);
objective_iters = zeros(1,0); f_trace = zeros(1,0); F_trace = zeros(1,0);
t_trace = zeros(1,0); trace_is_checkpoint = false(1,0);
iteration_t = zeros(1,itermax); lambda = NaN(itermax,3);
local_decrease = [];
if settings.diagnostic_local, local_decrease = NaN(itermax,3); end
coefficient_fallbacks = 0; coefficient_calls = 0; outside_count = 0;
fallback_reasons = struct();
base_mttkrp = 0; reference_mttkrp = 0;
base_inner_sweeps = 0; reference_inner_sweeps = 0;
base_column_updates = 0; reference_column_updates = 0;
extra_mttkrp = 0; num_checks = 0; reference_failures = 0;
reference_time = 0; safeguard_time = 0; coefficient_time = 0;
objective_time = initial_info.elapsed_time; diagnostic_local_time = 0;
direct_reconstructions = initial_info.extra_reconstruction;
objective_evaluations = 1; diagnostic_objective_failures = 0;
last_completed = 0; since_checkpoint = 0; partial_interval_discarded = false;
status = 'iteration_limit'; failure_message = ''; counts_complete = true;
return_verified = false;
failed_check = struct();

for i = 1:itermax
    if toc(clock_start) >= timemax
        status = 'time_limit';
        break;
    end
    candidate = X;
    new_operator = previous_operator;
    try
        for block = 1:3
            other = setdiff(1:3,block);
            Q = (candidate{other(1)}'*candidate{other(1)}).* ...
                (candidate{other(2)}'*candidate{other(2)});
            P = ntcpf_mode_rhs(block,Y_mode,candidate{1},candidate{2},candidate{3});
            base_mttkrp = base_mttkrp+1;
            [base,inner_info] = BCD_blkUpdt(xi,candidate{block},Q,P, ...
                inneritermax,settings.inner_tolerance);
            base_inner_sweeps = base_inner_sweeps+inner_info.sweeps;
            base_column_updates = base_column_updates+inner_info.column_updates;
            coeff_clock = tic;
            [beta,base,coefficient] = halpernstep(i,anchor{block}, ...
                previous_operator{block},X{block},base,stepmethod,modify,history);
            if beta == 0
                accelerated = base;
            else
                raw = base+beta*(anchor{block}-base);
                if any(~isfinite(raw(:)))
                    beta = 0; accelerated = base;
                    coefficient.fallback = true;
                    coefficient.reason = 'nonfinite_combination';
                    coefficient.outside_unit_interval = false;
                else
                    accelerated = max(0,raw);
                end
            end
            coefficient_time = coefficient_time+toc(coeff_clock);
            coefficient_calls = coefficient_calls+1;
            lambda(i,block) = beta;
            if coefficient.fallback
                coefficient_fallbacks = coefficient_fallbacks+1;
                reason = coefficient.reason;
                if ~isfield(fallback_reasons,reason), fallback_reasons.(reason) = 0; end
                fallback_reasons.(reason) = fallback_reasons.(reason)+1;
            end
            outside_count = outside_count+double(coefficient.outside_unit_interval);
            if settings.diagnostic_local
                diagnostic_clock = tic;
                local_decrease(i,block) = block_value(base,P,Q,xi)-block_value(accelerated,P,Q,xi);
                diagnostic_local_time = diagnostic_local_time+toc(diagnostic_clock);
            end
            candidate{block} = accelerated;
            new_operator{block} = base;
            if block == 3
                last_cache = struct('mode',3,'P',P,'Q',Q, ...
                    'U',candidate{1},'V',candidate{2});
            end
        end
    catch exception
        if ~numerical_exception(exception), rethrow(exception); end
        status = 'numerical_failure'; failure_message = exception.message;
        counts_complete = false;
        break;
    end
    X = candidate;
    previous_operator = new_operator;
    current_cache = last_cache;
    last_completed = i;
    since_checkpoint = since_checkpoint+1;
    at_time_limit = toc(clock_start) >= timemax;
    endpoint = mod(i,q)==0 || i==itermax || at_time_limit;
    guarded_checkpoint = check==1 && endpoint;
    observation_checkpoint = check==0 && endpoint;
    evaluate_accepted = check==0 && (epsilon>0 || settings.trace_objective || endpoint);
    current_F = NaN; current_f = NaN;
    stop_now = false;

    if guarded_checkpoint
        safeguard_clock = tic;
        num_checks = num_checks+1;
        F_before = F_checkpoint;
        f_before = f_checkpoint;
        previous_Z = Z;
        [F_candidate,f_candidate,oi,candidate_ok,msg] = checked_objective( ...
            normY2,Y_mode,X,xi,current_cache);
        objective_evaluations = objective_evaluations+1;
        objective_time = objective_time+oi.elapsed_time;
        direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
        if ~candidate_ok, diagnostic_objective_failures = diagnostic_objective_failures+1; end
        reference_clock = tic;
        reference_ok = true;
        try
            [BU,BV,BW,reference_cache,ri] = BCD_reference_sweep( ...
                Y_mode,Z{1},Z{2},Z{3},xi,inneritermax);
            B = {BU,BV,BW};
            reference_mttkrp = reference_mttkrp+ri.mttkrp;
            reference_inner_sweeps = reference_inner_sweeps+ri.sweeps;
            reference_column_updates = reference_column_updates+ri.column_updates;
            [F_reference,f_reference,oi,reference_ok,msg_ref] = checked_objective( ...
                normY2,Y_mode,B,xi,reference_cache);
            objective_evaluations = objective_evaluations+1;
            objective_time = objective_time+oi.elapsed_time;
            direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
        catch exception
            if ~numerical_exception(exception), rethrow(exception); end
            reference_ok = false; F_reference = Inf; f_reference = Inf;
            msg_ref = exception.message; counts_complete = false;
        end
        reference_time = reference_time+toc(reference_clock);
        if ~reference_ok || F_reference > F_before
            reference_failures = reference_failures+1;
            if ~reference_ok
                status = 'reference_nonfinite'; failure_message = msg_ref;
            elseif F_reference-F_before <= 128*eps*max(1,abs(F_before))
                status = 'reference_roundoff_limit';
                failure_message = 'Reference objective increased within floating-point resolution; returning the preceding verified checkpoint.';
            else
                status = 'reference_increase';
                failure_message = 'Reference objective increased; returning the preceding verified checkpoint.';
            end
            failed_check = struct('iteration',i,'checkpoint_before',F_before, ...
                'candidate_f',F_candidate,'reference_f',F_reference, ...
                'interval_sweeps',since_checkpoint);
            safeguard_time = safeguard_time+toc(safeguard_clock);
            iteration_t(i) = toc(clock_start);
            break;
        end
        % Stable arithmetic form of 2*F_candidate <= F_before+F_reference.
        keep_candidate = candidate_ok && F_candidate <= F_before+0.5*(F_reference-F_before);
        if keep_candidate
            current_F = F_candidate; current_f = f_candidate;
        else
            X = B; previous_operator = B; current_cache = reference_cache;
            current_F = F_reference; current_f = f_reference;
        end
        Z = X; F_checkpoint = current_F; f_checkpoint = current_f;
        accepted_iteration = i;
        check_record(end+1) = double(~keep_candidate);
        checkpoint_iters(end+1) = i;
        checkpoint_f(end+1) = current_F;
        checkpoint_fit(end+1) = current_f;
        candidate_f(end+1) = F_candidate;
        reference_f(end+1) = F_reference;
        checkpoint_before_f(end+1) = F_before;
        interval_sweeps(end+1) = since_checkpoint;
        since_checkpoint = 0;
        [converged,stopping] = ntcpf_stopping_test(X,previous_Z,current_f,f_before,epsilon);
        stop_now = i >= settings.min_iter && converged;
        safeguard_time = safeguard_time+toc(safeguard_clock);
        checkpoint_t(end+1) = toc(clock_start);
    elseif evaluate_accepted
        [current_F,current_f,oi,ok,msg] = checked_objective(normY2,Y_mode,X,xi,current_cache);
        objective_evaluations = objective_evaluations+1;
        objective_time = objective_time+oi.elapsed_time;
        direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
        if ~ok
            status = 'numerical_failure'; failure_message = msg;
            return_verified = true;
            iteration_t(i) = toc(clock_start);
            break;
        end
        [converged,stopping] = ntcpf_stopping_test(X,stop_X,current_f,stop_f,epsilon);
        stop_now = i >= settings.min_iter && converged;
        stop_X = X; stop_f = current_f;
        verified = X; verified_F = current_F; verified_f = current_f; verified_iteration = i;
        verified_stopping = stopping;
    elseif settings.trace_objective
        [current_F,current_f,oi,ok,msg] = checked_objective(normY2,Y_mode,X,xi,current_cache); %#ok<ASGLU>
        objective_evaluations = objective_evaluations+1;
        objective_time = objective_time+oi.elapsed_time;
        direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
        if ~ok
            diagnostic_objective_failures = diagnostic_objective_failures+1;
            current_F = NaN; current_f = NaN;
        end
    end

    if settings.trace_objective || guarded_checkpoint || observation_checkpoint || stop_now
        objective_iters(end+1) = i;
        f_trace(end+1) = current_f; F_trace(end+1) = current_F;
        t_trace(end+1) = toc(clock_start);
        trace_is_checkpoint(end+1) = guarded_checkpoint;
    end
    if isStore
        Ustore(:,:,i) = X{1}; Vstore(:,:,i) = X{2}; Wstore(:,:,i) = X{3};
    end
    iteration_t(i) = toc(clock_start);
    if stop_now
        status = 'stopping_tolerance';
        break;
    elseif at_time_limit || toc(clock_start) >= timemax
        status = 'time_limit';
        break;
    end
end

% No unchecked endpoint is returned from safeguarded mode.
if check == 1
    X = Z; final_F = F_checkpoint; final_f = f_checkpoint;
    returned_iteration = accepted_iteration;
    partial_interval_discarded = last_completed > accepted_iteration;
else
    returned_iteration = last_completed;
    final_F = verified_F; final_f = verified_f;
    if return_verified
        X = verified;
        returned_iteration = verified_iteration;
        stopping = verified_stopping;
    elseif returned_iteration > verified_iteration
        [F_end,f_end,oi,ok,msg] = checked_objective(normY2,Y_mode,X,xi,current_cache);
        objective_evaluations = objective_evaluations+1;
        objective_time = objective_time+oi.elapsed_time;
        direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
        if ok
            final_F = F_end; final_f = f_end;
            [~,stopping] = ntcpf_stopping_test(X,stop_X,final_f,stop_f,epsilon);
            if isempty(objective_iters) || objective_iters(end) ~= returned_iteration
                objective_iters(end+1) = returned_iteration;
                f_trace(end+1) = final_f; F_trace(end+1) = final_F;
                t_trace(end+1) = toc(clock_start); trace_is_checkpoint(end+1) = false;
            else
                f_trace(end) = final_f; F_trace(end) = final_F;
            end
        else
            X = verified; returned_iteration = verified_iteration;
            stopping = verified_stopping;
            status = 'numerical_failure'; failure_message = msg;
        end
    end
end
% Drop diagnostic points beyond the state actually returned on a partial run.
retain = objective_iters <= returned_iteration;
objective_iters = objective_iters(retain); f_trace = f_trace(retain);
F_trace = F_trace(retain); t_trace = t_trace(retain);
trace_is_checkpoint = trace_is_checkpoint(retain);
U_oldproj = X{1}; V_oldproj = X{2}; W_oldproj = X{3};
out.f = f_trace; out.fregu = F_trace; out.t = t_trace;
out.objective_iters = objective_iters;
out.objective_is_checkpoint = trace_is_checkpoint;
out.f0 = f0; out.initial_F = F0; out.t0 = t0;
out.final_f = final_f; out.final_F = final_F;
out.f_hat = out.f;
if numel(f_trace) > 1
    fit_change = abs(diff(f_trace));
    current_fit = f_trace(2:end);
    out.rela_f = fit_change./current_fit;
    out.rela_f(current_fit==0 & fit_change==0) = 0;
else
    out.rela_f = zeros(1,0);
end
out.rela_f_definition = 'abs(f_current-f_previous)/f_current between adjacent recorded data fits; 0/0 is zero. Sparse records need not be consecutive sweeps.';
out.iteration_t = iteration_t(1:last_completed);
out.iterations = last_completed; out.returned_iteration = returned_iteration;
out.status = status; out.failure_message = failure_message;
out.stopping = stopping;
out.stopping_iteration = returned_iteration;
out.stopping_check_scope = 'each accepted outer sweep';
if check==1, out.stopping_check_scope = 'accepted safeguard checkpoints'; end
out.trace_objective = settings.trace_objective;
out.check_interval = q; out.checkpoint_iters = checkpoint_iters;
out.checkpoint_f = checkpoint_f; out.checkpoint_fit = checkpoint_fit;
out.checkpoint_t = checkpoint_t; out.candidate_f = candidate_f;
out.reference_f = reference_f; out.checkpoint_before_f = checkpoint_before_f;
out.checkpoint_interval_sweeps = interval_sweeps;
out.check_record = check_record; out.num_rollbacks = sum(check_record);
out.num_checks = num_checks; out.num_completed_checks = numel(check_record);
out.reference_failures = reference_failures; out.failed_check = failed_check;
out.partial_interval_discarded = partial_interval_discarded;
out.reference_time = reference_time; out.safeguard_time = safeguard_time;
out.objective_time = objective_time; out.coefficient_time = coefficient_time;
out.direct_reconstructions = direct_reconstructions;
out.extra_reconstruction = direct_reconstructions;
out.objective_evaluations = objective_evaluations;
out.diagnostic_objective_failures = diagnostic_objective_failures;
out.coefficient_fallbacks = coefficient_fallbacks;
out.lambda_fallbacks = coefficient_fallbacks;
out.coefficient_calls = coefficient_calls; out.fallback_reasons = fallback_reasons;
out.lambda = lambda(1:last_completed,:); out.lambda_outside_unit_interval = outside_count;
out.base_mttkrp = base_mttkrp; out.reference_mttkrp = reference_mttkrp;
out.extra_mttkrp = extra_mttkrp; out.initialization_mttkrp = 1;
out.total_mttkrp = 1+base_mttkrp+reference_mttkrp+extra_mttkrp;
out.num_mttkrp = out.total_mttkrp;
out.base_inner_sweeps = base_inner_sweeps; out.reference_inner_sweeps = reference_inner_sweeps;
out.base_column_updates = base_column_updates; out.reference_column_updates = reference_column_updates;
out.operation_counts_complete = counts_complete;
out.reference_history = settings.reference_history;
out.reference_map = 'one cyclic HALS column sweep per factor';
out.positive_ridge_theory_eligible = check==1 && xi>0 && reference_failures==0 && ...
    any(strcmp(status,{'iteration_limit','time_limit','stopping_tolerance'}));
out.diagnostic_local = settings.diagnostic_local;
out.diagnostic_local_time = diagnostic_local_time;
if settings.diagnostic_local, out.local_extra_decrease = local_decrease(1:last_completed,:); end
if isStore
    out.Ustore = Ustore(:,:,1:returned_iteration);
    out.Vstore = Vstore(:,:,1:returned_iteration);
    out.Wstore = Wstore(:,:,1:returned_iteration);
end
out.total_runtime = toc(clock_start);
end

function value = block_value(A,P,Q,xi)
value = 0.5*sum(sum((A'*A).*Q))-sum(A(:).*P(:))+0.5*xi*norm(A,'fro')^2;
end

function [F,f,info,ok,message] = checked_objective(normY2,Y_mode,X,xi,cache)
clock_start = tic;
try
    [F,f,~,info] = ntcpf_regobjective(normY2,Y_mode,X{1},X{2},X{3},xi,cache);
    ok = true; message = '';
catch exception
    if ~numerical_exception(exception), rethrow(exception); end
    F = Inf; f = Inf; ok = false; message = exception.message;
    info = struct('extra_mttkrp',0,'extra_reconstruction',0,'elapsed_time',toc(clock_start));
end
end

function yes = numerical_exception(exception)
ids = {'BCD_blkUpdt:NonfiniteInput','BCD_blkUpdt:NonfiniteUpdate', ...
    'BCD_blkUpdt:InvalidDiagonal','halpernstep:InvalidBaseOutput', ...
    'ntcpf_regobjective:NonfiniteFactors','ntcpf_regobjective:NonfiniteObjective', ...
    'ntcpf_regobjective:NegativeResidual'};
yes = any(strcmp(exception.identifier,ids));
end
