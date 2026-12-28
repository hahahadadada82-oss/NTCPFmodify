function [U,V,W,out] = herBCD(Y,r,opt)
% HER with its native mixed-point restart and the shared per-outer-point KKT.
% The last-mode cache serves the mixed-point objective and, when valid, the
% actual extrapolated objective. Full KKT is always computed at the selected
% feasible point, with mode-1 products reused by the next compatible sweep.
% All diagnostics and acceptance work are included in wall-clock time.
if nargin<3 || isempty(opt), opt=struct(); end
clock_start=tic;
[U,V,W,timemax,itermax,inneritermax,~,~,~,epsilon,isStore, ...
    Ustore,Vstore,Wstore,xi,settings]=ini(opt,r);
[beta,betamax,gamma,gamma_b,eta,projMode]=ini_her(opt);
restart_objective='regularized';
if isfield(opt,'her_restart_objective') && ~isempty(opt.her_restart_objective)
    restart_objective=lower(char(opt.her_restart_objective));
end
if strcmp(restart_objective,'regularized')
    surrogate_xi=xi;
elseif strcmp(restart_objective,'fit')
    surrogate_xi=0;
else
    error('herBCD:InvalidRestartObjective','Use regularized or fit.');
end
X={U,V,W}; paired=X;
if any([size(U,1),size(V,1),size(W,1)]~=[size(Y,1),size(Y,2),size(Y,3)])
    error('herBCD:TensorDimensions','Factor rows must match tensor dimensions.');
end
[normY2,Y_mode]=dim_norm_mode(Y);
[F0,f0,accepted_cache,oi]=ntcpf_regobjective(normY2,Y_mode,U,V,W,xi);
[~,stopping,first_cache,ki]=ntcpf_kkt_state(Y_mode,X,xi,accepted_cache,epsilon);
initial_kkt=stopping.relative_residual;
initialization_mttkrp=oi.extra_mttkrp+ki.extra_mttkrp;
objective_time=oi.elapsed_time; kkt_time=ki.elapsed_time;
direct_reconstructions=oi.extra_reconstruction; kkt_mttkrp=ki.extra_mttkrp;
verified=X; verified_F=F0; verified_f=f0; verified_iteration=0;
verified_stopping=stopping; t0=toc(clock_start); q=settings.check_interval;
budget_endpoint=ntcpf_budget_endpoint([],X,t0,0,1,f0,F0,initial_kkt,timemax);
objective_iters=zeros(1,0); f_trace=zeros(1,0); F_trace=zeros(1,0);
kkt_trace=zeros(1,0); t_trace=zeros(1,0); trace_is_checkpoint=false(1,0);
checkpoint_iters=zeros(1,0); checkpoint_f=zeros(1,0); checkpoint_t=zeros(1,0);
iteration_t=zeros(1,itermax); surrogate=NaN(1,itermax);
restart_record=false(1,itermax); accepted_extrapolation=false(1,itermax);
beta_used=NaN(1,itermax); betamax_used=NaN(1,itermax);
base_mttkrp=0; extra_mttkrp=0; reused_mttkrp=0; extra_mttkrp_iters=zeros(1,0);
base_inner_sweeps=0; base_column_updates=0;
base_block_calls=0;
objective_evaluations=1; gradient_evaluations=1;
accepted_objective_evaluations=1; extrapolation_fallbacks=0;
last_completed=0; status='iteration_limit'; failure_message=''; counts_complete=true;

for i=1:itermax
    if stopping.satisfied && i-1>=settings.min_iter
        status='stopping_tolerance'; break;
    end
    if toc(clock_start)>=timemax, status='time_limit'; break; end
    base_point=X; trial_paired=paired;
    if isequal(paired{1},X{1}) && isequal(paired{2},X{2}) && isequal(paired{3},X{3})
        grams={accepted_cache.Ugram,accepted_cache.Vgram,accepted_cache.Wgram};
    else
        grams={paired{1}'*paired{1},paired{2}'*paired{2},paired{3}'*paired{3}};
    end
    beta_used(i)=beta; betamax_used(i)=betamax;
    try
        for block=1:3
            other=setdiff(1:3,block);
            if block==1
                [P,Q,reused]=ntcpf_first_products(Y_mode,trial_paired,first_cache);
                base_mttkrp=base_mttkrp+double(~reused);
                reused_mttkrp=reused_mttkrp+double(reused);
            else
                Q=grams{other(1)}.*grams{other(2)};
                P=ntcpf_mode_rhs(block,Y_mode,trial_paired{1},trial_paired{2},trial_paired{3});
                base_mttkrp=base_mttkrp+1;
            end
            previous_block=base_point{block};
            % Use the same ridge coordinate update and paper norm-change
            % inner stopping rule as AHALS and the Halpern variants.
            base_point{block}=BCD_blkUpdt(xi,previous_block,Q,P,inneritermax,settings.inner_tolerance);
            base_block_calls=base_block_calls+1;
            base_inner_sweeps=NaN; base_column_updates=NaN;
            extrapolated=base_point{block}+beta*(base_point{block}-previous_block);
            if any(~isfinite(extrapolated(:)))
                extrapolated=base_point{block}; extrapolation_fallbacks=extrapolation_fallbacks+1;
            end
            if projMode(block)==1, extrapolated=max(0,extrapolated); end
            trial_paired{block}=extrapolated; grams{block}=extrapolated'*extrapolated;
            if block==3
                trial_cache=struct('mode',3,'P',P,'Q',Q,'U',trial_paired{1}, ...
                    'V',trial_paired{2},'Ugram',grams{1},'Vgram',grams{2});
            end
        end
        % Original HER compares successive mixed-point surrogate values.
        [surrogate_i,~,trial_cache,oi]=ntcpf_regobjective(normY2,Y_mode, ...
            trial_paired{1},trial_paired{2},base_point{3},surrogate_xi,trial_cache);
        objective_time=objective_time+oi.elapsed_time;
        direct_reconstructions=direct_reconstructions+oi.extra_reconstruction;
        objective_evaluations=objective_evaluations+1;
    catch exception
        if ~numerical_exception(exception), rethrow(exception); end
        status='numerical_failure'; failure_message=exception.message;
        counts_complete=false; break;
    end
    surrogate(i)=surrogate_i;
    if i>1 && surrogate_i>surrogate(i-1)
        X=base_point; paired=base_point; restart_record(i)=true;
        betamax=beta; beta=beta/eta;
    elseif i>1
        X=trial_paired; paired=trial_paired; accepted_extrapolation(i)=true;
        beta=min(betamax,beta*gamma); betamax=min(1,betamax*gamma_b);
    else
        X=base_point; paired=trial_paired; % preserve native first-step behavior
    end
    if isequal(trial_cache.U,X{1}) && isequal(trial_cache.V,X{2})
        accepted_cache=trial_cache;
    else
        accepted_cache=[];
    end
    last_completed=i;
    try
        [current_F,current_f,accepted_cache,oi]=ntcpf_regobjective( ...
            normY2,Y_mode,X{1},X{2},X{3},xi,accepted_cache);
        objective_evaluations=objective_evaluations+1;
        accepted_objective_evaluations=accepted_objective_evaluations+1;
        objective_time=objective_time+oi.elapsed_time;
        direct_reconstructions=direct_reconstructions+oi.extra_reconstruction;
        extra_mttkrp=extra_mttkrp+oi.extra_mttkrp;
        if oi.extra_mttkrp>0, extra_mttkrp_iters(end+1)=i; end
        [~,stopping,first_cache,ki]=ntcpf_kkt_state(Y_mode,X,xi,accepted_cache,epsilon);
        kkt_time=kkt_time+ki.elapsed_time; kkt_mttkrp=kkt_mttkrp+ki.extra_mttkrp;
        extra_mttkrp=extra_mttkrp+ki.extra_mttkrp;
        gradient_evaluations=gradient_evaluations+1;
    catch exception
        if ~numerical_exception(exception), rethrow(exception); end
        status='numerical_failure'; failure_message=exception.message;
        counts_complete=false; iteration_t(i)=toc(clock_start); break;
    end
    verified=X; verified_F=current_F; verified_f=current_f;
    verified_iteration=i; verified_stopping=stopping;
    observation_checkpoint=mod(i,q)==0;
    objective_iters(end+1)=i; f_trace(end+1)=current_f; F_trace(end+1)=current_F;
    kkt_trace(end+1)=stopping.relative_residual; t_trace(end+1)=toc(clock_start);
    trace_is_checkpoint(end+1)=observation_checkpoint;
    budget_endpoint=ntcpf_budget_endpoint(budget_endpoint,X,t_trace(end),i, ...
        numel(t_trace)+1,current_f,current_F,stopping.relative_residual,timemax);
    if observation_checkpoint
        checkpoint_iters(end+1)=i; checkpoint_f(end+1)=current_F;
        checkpoint_t(end+1)=toc(clock_start);
    end
    if isStore
        Ustore(:,:,i)=X{1}; Vstore(:,:,i)=X{2}; Wstore(:,:,i)=X{3};
    end
    iteration_t(i)=toc(clock_start);
    if stopping.satisfied && i>=settings.min_iter
        status='stopping_tolerance'; break;
    elseif toc(clock_start)>=timemax
        status='time_limit'; break;
    end
end
X=verified; final_F=verified_F; final_f=verified_f;
returned_iteration=verified_iteration; stopping=verified_stopping;
retain=objective_iters<=returned_iteration;
objective_iters=objective_iters(retain); f_trace=f_trace(retain); F_trace=F_trace(retain);
kkt_trace=kkt_trace(retain); t_trace=t_trace(retain); trace_is_checkpoint=trace_is_checkpoint(retain);
U=X{1}; V=X{2}; W=X{3};
out.budget_endpoint=budget_endpoint;
out.f=f_trace; out.fregu=F_trace; out.t=t_trace; out.kkt_rel=kkt_trace;
out.objective_iters=objective_iters; out.objective_is_checkpoint=trace_is_checkpoint;
out.f0=f0; out.initial_F=F0; out.initial_kkt=initial_kkt; out.t0=t0;
out.final_f=final_f; out.final_F=final_F; out.final_kkt=stopping.relative_residual;
out.f_hat=surrogate(1:last_completed); out.surrogate_iters=1:last_completed;
out.rela_f=abs(diff(f_trace))./f_trace(2:end);
out.rela_f_definition='Diagnostic relative fit changes; termination uses full KKT.';
out.beta=beta_used(1:last_completed); out.betamax=betamax_used(1:last_completed);
out.restart_record=restart_record(1:last_completed);
out.accepted_extrapolation=accepted_extrapolation(1:last_completed);
out.num_rollbacks=sum(out.restart_record); out.num_restart_checks=max(0,last_completed-1);
out.iteration_t=iteration_t(1:last_completed);
out.iterations=last_completed; out.returned_iteration=returned_iteration;
out.status=status; out.failure_message=failure_message; out.stopping=stopping;
out.stopping_rule=stopping.rule; out.stopping_iteration=returned_iteration;
out.stopping_check_scope='initial point and every actual outer sweep after restart selection';
out.trace_objective=true; out.requested_trace_objective=settings.trace_objective;
out.check_interval=q; out.checkpoint_iters=checkpoint_iters;
out.checkpoint_f=checkpoint_f; out.checkpoint_t=checkpoint_t;
out.objective_time=objective_time; out.kkt_time=kkt_time;
out.objective_evaluations=objective_evaluations; out.gradient_evaluations=gradient_evaluations;
out.direct_reconstructions=direct_reconstructions; out.extra_reconstruction=direct_reconstructions;
out.accepted_objective_evaluations=accepted_objective_evaluations;
out.extra_mttkrp=extra_mttkrp; out.extra_mttkrp_iters=extra_mttkrp_iters;
out.initialization_mttkrp=initialization_mttkrp; out.base_mttkrp=base_mttkrp;
out.kkt_mttkrp=kkt_mttkrp; out.reused_mttkrp=reused_mttkrp;
out.total_mttkrp=initialization_mttkrp+base_mttkrp+extra_mttkrp;
out.num_mttkrp=out.total_mttkrp;
out.base_inner_sweeps=base_inner_sweeps; out.base_column_updates=base_column_updates;
out.base_block_calls=base_block_calls;
out.inner_solver='ridge_ahals_norm_update_v1';
out.inner_stopping_rule='ahals_norm_update_ratio_v1';
out.inner_tolerance=settings.inner_tolerance;
out.inner_work_counts_available=base_block_calls==0;
out.mttkrp_counts_complete=counts_complete;
out.reference_mttkrp=0; out.reference_time=0; out.reference_failures=0;
out.num_checks=0; out.coefficient_fallbacks=0;
out.extrapolation_fallbacks=extrapolation_fallbacks;
out.operation_counts_complete=counts_complete && out.inner_work_counts_available;
out.nonnegative_pairing_projection=all(projMode==1);
out.her_restart_objective=restart_objective; out.restart_objective=restart_objective;
out.restart_surrogate_xi=surrogate_xi;
out.restart_rule=['successive ',restart_objective,' mixed-point values'];
if isStore
    out.Ustore=Ustore(:,:,1:returned_iteration); out.Vstore=Vstore(:,:,1:returned_iteration);
    out.Wstore=Wstore(:,:,1:returned_iteration);
end
out.total_runtime=toc(clock_start);
end
function yes=numerical_exception(exception)
ids={'BCD_blkUpdt:NonfiniteInput','BCD_blkUpdt:NonfiniteUpdate', ...
    'BCD_blkUpdt:InvalidDiagonal','ntcpf_regobjective:NonfiniteFactors', ...
    'ntcpf_regobjective:NonfiniteObjective','ntcpf_regobjective:NegativeResidual', ...
    'ntcpf_kkt_state:InvalidState'};
yes=any(strcmp(exception.identifier,ids));
end
