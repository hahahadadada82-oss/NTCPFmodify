function [U,V,W,out] = herBCD(Y,r,opt)
% Adapted from the repository's HER implementation by Andersen Man Shun Ang.
% HER adapted to the common ridge objective, retaining its mixed-point rule.
% By default the last-block cache evaluates F(Uhat,Vhat,Wbase) for the decision;
% opt.her_restart_objective='fit' selects the old unregularized audit convention.
% The same cache evaluates F(Uhat,Vhat,What) when extrapolation is accepted.
% After rejection, F(Ubase,Vbase,Wbase) generally needs a NEW MTTKRP, counted.
% out.f/out.fregu ALWAYS describe the actual accepted/stored factors.
% trace_objective=false records actual objectives only every check_interval
% iterations and at the endpoint. Surrogate decisions remain per iteration.
% With epsilon>0, the paper stopping rule is checked at EVERY accepted outer
% sweep, even when recording is sparse; it uses fit and consecutive factors.
% No objective/logging time is subtracted from reported wall-clock time.

if nargin < 3 || isempty(opt), opt = struct(); end
clock_start = tic;
[U,V,W,timemax,itermax,inneritermax,~,~,~,epsilon,isStore, ...
    Ustore,Vstore,Wstore,xi,settings] = ini(opt,r);
[beta,betamax,gamma,gamma_b,eta,projMode] = ini_her(opt);
restart_objective = 'regularized';
if isfield(opt,'her_restart_objective') && ~isempty(opt.her_restart_objective)
    restart_objective = lower(char(opt.her_restart_objective));
end
if strcmp(restart_objective,'regularized')
    surrogate_xi = xi;
elseif strcmp(restart_objective,'fit')
    surrogate_xi = 0;
else
    error('herBCD:InvalidRestartObjective', ...
        'her_restart_objective must be regularized (default) or fit (legacy audit).');
end
X = {U,V,W}; paired = X;
if any([size(U,1),size(V,1),size(W,1)] ~= [size(Y,1),size(Y,2),size(Y,3)])
    error('herBCD:TensorDimensions','Factor rows must match tensor dimensions.');
end
[normY2,Y_mode] = dim_norm_mode(Y);
[F0,f0,accepted_cache,initial_info] = ntcpf_regobjective(normY2,Y_mode,U,V,W,xi);
verified = X; verified_F = F0; verified_f = f0; verified_iteration = 0;
stop_X = X; stop_f = f0;
[~,stopping] = ntcpf_stopping_test(X,{},f0,[],epsilon);
verified_stopping = stopping;
t0 = toc(clock_start);
q = settings.check_interval;
objective_iters = zeros(1,0); f_trace = zeros(1,0); F_trace = zeros(1,0);
t_trace = zeros(1,0); trace_is_checkpoint = false(1,0);
checkpoint_iters = zeros(1,0); checkpoint_f = zeros(1,0); checkpoint_t = zeros(1,0);
iteration_t = zeros(1,itermax); surrogate = NaN(1,itermax);
restart_record = false(1,itermax); accepted_extrapolation = false(1,itermax);
beta_used = NaN(1,itermax); betamax_used = NaN(1,itermax);
base_mttkrp = 0; extra_mttkrp = 0; extra_mttkrp_iters = zeros(1,0);
base_inner_sweeps = 0; base_column_updates = 0;
objective_time = initial_info.elapsed_time; objective_evaluations = 1;
direct_reconstructions = initial_info.extra_reconstruction;
accepted_objective_evaluations = 1; extrapolation_fallbacks = 0;
last_completed = 0; status = 'iteration_limit'; failure_message = '';
counts_complete = true; return_verified = false;

for i = 1:itermax
    if toc(clock_start) >= timemax
        status = 'time_limit';
        break;
    end
    base_point = X;
    trial_paired = paired;
    beta_used(i) = beta; betamax_used(i) = betamax;
    try
        for block = 1:3
            other = setdiff(1:3,block);
            Q = (trial_paired{other(1)}'*trial_paired{other(1)}).* ...
                (trial_paired{other(2)}'*trial_paired{other(2)});
            P = ntcpf_mode_rhs(block,Y_mode,trial_paired{1},trial_paired{2},trial_paired{3});
            base_mttkrp = base_mttkrp+1;
            previous_block = base_point{block};
            [base_point{block},inner_info] = BCD_blkUpdt(xi,previous_block,Q,P, ...
                inneritermax,settings.inner_tolerance);
            base_inner_sweeps = base_inner_sweeps+inner_info.sweeps;
            base_column_updates = base_column_updates+inner_info.column_updates;
            extrapolated = base_point{block}+beta*(base_point{block}-previous_block);
            if any(~isfinite(extrapolated(:)))
                extrapolated = base_point{block};
                extrapolation_fallbacks = extrapolation_fallbacks+1;
            end
            if projMode(block)==1, extrapolated = max(0,extrapolated); end
            trial_paired{block} = extrapolated;
            if block == 3
                trial_cache = struct('mode',3,'P',P,'Q',Q, ...
                    'U',trial_paired{1},'V',trial_paired{2});
            end
        end
        % Retain the mixed point and successive-surrogate comparison. Default
        % to the SAME ridge objective used by updates and reported metrics.
        % The first output includes the ridge penalty; the second is fit only.
        [surrogate_i,~,~,oi] = ntcpf_regobjective(normY2,Y_mode, ...
            trial_paired{1},trial_paired{2},base_point{3},surrogate_xi,trial_cache);
        objective_time = objective_time+oi.elapsed_time;
        direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
        objective_evaluations = objective_evaluations+1;
    catch exception
        if ~numerical_exception(exception), rethrow(exception); end
        status = 'numerical_failure'; failure_message = exception.message;
        counts_complete = false;
        break;
    end
    surrogate(i) = surrogate_i;
    if i > 1 && surrogate_i > surrogate(i-1)
        X = base_point; paired = base_point;
        restart_record(i) = true;
        betamax = beta; beta = beta/eta;
    elseif i > 1
        X = trial_paired; paired = trial_paired;
        accepted_extrapolation(i) = true;
        beta = min(betamax,beta*gamma);
        betamax = min(1,betamax*gamma_b);
    else
        % Preserve original first-iteration behavior: retain base factors and
        % keep their pairing variables for the next block sweep.
        X = base_point; paired = trial_paired;
    end
    if isequal(trial_cache.U,X{1}) && isequal(trial_cache.V,X{2})
        accepted_cache = trial_cache;
    else
        accepted_cache = [];
    end
    last_completed = i;
    at_time_limit = toc(clock_start) >= timemax;
    observation_checkpoint = mod(i,q)==0 || i==itermax || at_time_limit;
    stop_now = false;
    if epsilon>0 || settings.trace_objective || observation_checkpoint
        [current_F,current_f,new_cache,oi,ok,msg] = checked_objective( ...
            normY2,Y_mode,X,xi,accepted_cache);
        objective_evaluations = objective_evaluations+1;
        accepted_objective_evaluations = accepted_objective_evaluations+1;
        objective_time = objective_time+oi.elapsed_time;
        direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
        extra_mttkrp = extra_mttkrp+oi.extra_mttkrp;
        if oi.extra_mttkrp > 0, extra_mttkrp_iters(end+1) = i; end
        if ~ok
            status = 'numerical_failure'; failure_message = msg;
            return_verified = true;
            iteration_t(i) = toc(clock_start);
            break;
        end
        accepted_cache = new_cache;
        verified = X; verified_F = current_F; verified_f = current_f; verified_iteration = i;
        [converged,stopping] = ntcpf_stopping_test(X,stop_X,current_f,stop_f,epsilon);
        stop_now = i >= settings.min_iter && converged;
        stop_X = X; stop_f = current_f;
        verified_stopping = stopping;
        if settings.trace_objective || observation_checkpoint || stop_now
            objective_iters(end+1) = i;
            f_trace(end+1) = current_f; F_trace(end+1) = current_F;
            t_trace(end+1) = toc(clock_start);
            trace_is_checkpoint(end+1) = observation_checkpoint;
        end
        if observation_checkpoint
            checkpoint_iters(end+1) = i; checkpoint_f(end+1) = current_F;
            checkpoint_t(end+1) = toc(clock_start);
        end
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

returned_iteration = last_completed;
final_F = verified_F; final_f = verified_f;
if return_verified
    X = verified; returned_iteration = verified_iteration;
    stopping = verified_stopping;
elseif last_completed > verified_iteration
    [F_end,f_end,new_cache,oi,ok,msg] = checked_objective(normY2,Y_mode,X,xi,accepted_cache); %#ok<ASGLU>
    objective_evaluations = objective_evaluations+1;
    accepted_objective_evaluations = accepted_objective_evaluations+1;
    objective_time = objective_time+oi.elapsed_time;
    direct_reconstructions = direct_reconstructions+oi.extra_reconstruction;
    extra_mttkrp = extra_mttkrp+oi.extra_mttkrp;
    if oi.extra_mttkrp > 0, extra_mttkrp_iters(end+1) = last_completed; end
    if ok
        final_F = F_end; final_f = f_end;
        [~,stopping] = ntcpf_stopping_test(X,stop_X,final_f,stop_f,epsilon);
        objective_iters(end+1) = last_completed;
        f_trace(end+1) = final_f; F_trace(end+1) = final_F;
        t_trace(end+1) = toc(clock_start); trace_is_checkpoint(end+1) = true;
        checkpoint_iters(end+1) = last_completed;
        checkpoint_f(end+1) = final_F; checkpoint_t(end+1) = toc(clock_start);
    else
        X = verified; returned_iteration = verified_iteration;
        stopping = verified_stopping;
        status = 'numerical_failure'; failure_message = msg;
    end
end
retain = objective_iters <= returned_iteration;
objective_iters = objective_iters(retain); f_trace = f_trace(retain);
F_trace = F_trace(retain); t_trace = t_trace(retain);
trace_is_checkpoint = trace_is_checkpoint(retain);
U = X{1}; V = X{2}; W = X{3};
out.f = f_trace; out.fregu = F_trace; out.t = t_trace;
out.objective_iters = objective_iters; out.objective_is_checkpoint = trace_is_checkpoint;
out.f0 = f0; out.initial_F = F0; out.t0 = t0;
out.final_f = final_f; out.final_F = final_F;
out.f_hat = surrogate(1:last_completed); out.surrogate_iters = 1:last_completed;
if numel(f_trace) > 1
    fit_change = abs(diff(f_trace));
    current_fit = f_trace(2:end);
    out.rela_f = fit_change./current_fit;
    out.rela_f(current_fit==0 & fit_change==0) = 0;
else
    out.rela_f = zeros(1,0);
end
out.rela_f_definition = 'abs(f_current-f_previous)/f_current between adjacent recorded data fits; 0/0 is zero. Sparse records need not be consecutive sweeps.';
out.beta = beta_used(1:last_completed); out.betamax = betamax_used(1:last_completed);
out.restart_record = restart_record(1:last_completed);
out.accepted_extrapolation = accepted_extrapolation(1:last_completed);
out.num_rollbacks = sum(out.restart_record);
out.num_restart_checks = max(0,last_completed-1);
out.iteration_t = iteration_t(1:last_completed);
out.iterations = last_completed; out.returned_iteration = returned_iteration;
out.status = status; out.failure_message = failure_message;
out.stopping = stopping;
out.stopping_iteration = returned_iteration;
out.stopping_check_scope = 'each accepted outer sweep';
out.trace_objective = settings.trace_objective; out.check_interval = q;
out.checkpoint_iters = checkpoint_iters; out.checkpoint_f = checkpoint_f;
out.checkpoint_t = checkpoint_t;
out.objective_time = objective_time; out.objective_evaluations = objective_evaluations;
out.direct_reconstructions = direct_reconstructions;
out.extra_reconstruction = direct_reconstructions;
out.accepted_objective_evaluations = accepted_objective_evaluations;
out.extra_mttkrp = extra_mttkrp; out.extra_mttkrp_iters = extra_mttkrp_iters;
out.initialization_mttkrp = 1; out.base_mttkrp = base_mttkrp;
out.total_mttkrp = 1+base_mttkrp+extra_mttkrp;
out.num_mttkrp = out.total_mttkrp;
out.base_inner_sweeps = base_inner_sweeps; out.base_column_updates = base_column_updates;
out.reference_mttkrp = 0; out.reference_time = 0; out.reference_failures = 0;
out.num_checks = 0; out.coefficient_fallbacks = 0;
out.extrapolation_fallbacks = extrapolation_fallbacks;
out.operation_counts_complete = counts_complete;
out.nonnegative_pairing_projection = all(projMode==1);
out.her_restart_objective = restart_objective;
out.restart_objective = restart_objective;
out.restart_surrogate_xi = surrogate_xi;
if strcmp(restart_objective,'regularized')
    out.restart_rule = 'successive regularized F(Uhat,Vhat,Wbase) values';
else
    out.restart_rule = 'successive unregularized f(Uhat,Vhat,Wbase) values (legacy audit)';
end
if isStore
    out.Ustore = Ustore(:,:,1:returned_iteration);
    out.Vstore = Vstore(:,:,1:returned_iteration);
    out.Wstore = Wstore(:,:,1:returned_iteration);
end
out.total_runtime = toc(clock_start);
end

function [F,f,cache,info,ok,message] = checked_objective(normY2,Y_mode,X,xi,cache)
clock_start = tic;
needs_mttkrp = isempty(cache);
try
    [F,f,cache,info] = ntcpf_regobjective(normY2,Y_mode,X{1},X{2},X{3},xi,cache);
    ok = true; message = '';
catch exception
    if ~numerical_exception(exception), rethrow(exception); end
    F = Inf; f = Inf; ok = false; message = exception.message;
    info = struct('extra_mttkrp',double(needs_mttkrp),'extra_reconstruction',0,'elapsed_time',toc(clock_start));
end
end

function yes = numerical_exception(exception)
ids = {'BCD_blkUpdt:NonfiniteInput','BCD_blkUpdt:NonfiniteUpdate', ...
    'BCD_blkUpdt:InvalidDiagonal','ntcpf_regobjective:NonfiniteFactors', ...
    'ntcpf_regobjective:NonfiniteObjective','ntcpf_regobjective:NegativeResidual'};
yes = any(strcmp(exception.identifier,ids));
end
