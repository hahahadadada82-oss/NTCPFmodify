function [check_record,U_oldproj,V_oldproj,W_oldproj,out] = HalpernBCD(Y,r,check,opt)
% Halpern/ridge-HALS with optional periodic or local analytic protection.
% EVERY actual outer point is monitored by the same full KKT residual.
% check_interval controls only acceptance checks; KKT stopping may return a
% non-checkpoint point. No checkpoint-subsequence theorem is asserted for
% an arbitrary finite returned point. All monitoring work is timed.
if nargin<3 || isempty(check), check=0; end
if nargin<4 || isempty(opt), opt=struct(); end
if ~isscalar(check) || ~(check==0 || check==1)
    error('HalpernBCD:InvalidSafeguard','check must be 0 or 1.');
end
clock_start=tic;
[U,V,W,timemax,itermax,inneritermax,stepmethod,modify,history, ...
    epsilon,isStore,Ustore,Vstore,Wstore,xi,settings]=ini(opt,r);
% The local guard uses the base point and the already formed block
% quadratic (not a whole-window reference). It is a separate mode.
local_linesearch=false;
if isfield(opt,'halpern_local_linesearch')
    v=opt.halpern_local_linesearch;
    if ~(isscalar(v) && (islogical(v) || (isnumeric(v) && isreal(v) && any(v==[0,1]))))
        error('HalpernBCD:InvalidLocalLinesearch','halpern_local_linesearch must be true or false.');
    end
    local_linesearch=logical(v);
end
local_mode='minimum'; local_theta=0.5;
if local_linesearch
    if isfield(opt,'local_linesearch_mode'), local_mode=lower(char(opt.local_linesearch_mode)); end
    assert(any(strcmp(local_mode,{'minimum','descent_budget'})), ...
        'HalpernBCD:LocalMode','local_linesearch_mode must be minimum or descent_budget.');
    if isfield(opt,'local_linesearch_decrease_fraction'), local_theta=opt.local_linesearch_decrease_fraction; end
    validateattributes(local_theta,{'numeric'},{'scalar','real','finite','>',0,'<=',1}, ...
        mfilename,'local_linesearch_decrease_fraction');
    if check~=0
        error('HalpernBCD:ConflictingSafeguards','Choose either local line search or periodic protection.');
    elseif strcmp(stepmethod,'BASE')
        error('HalpernBCD:LocalLinesearchBase','The local guard applies only to Halpern methods.');
    elseif xi<=0
        error('HalpernBCD:LocalLinesearchRidge','Local line-search convergence requires xi>0.');
    end
end
X={U,V,W}; anchor=X; previous_operator=X;
if any([size(U,1),size(V,1),size(W,1)]~=[size(Y,1),size(Y,2),size(Y,3)])
    error('HalpernBCD:TensorDimensions','Factor rows must match tensor dimensions.');
end
[normY2,Y_mode]=dim_norm_mode(Y);
[F0,f0,current_cache,oi]=ntcpf_regobjective(normY2,Y_mode,U,V,W,xi);
[~,stopping,first_cache,ki]=ntcpf_kkt_state(Y_mode,X,xi,current_cache,epsilon);
initial_kkt=stopping.relative_residual;
initialization_mttkrp=oi.extra_mttkrp+ki.extra_mttkrp;
objective_time=oi.elapsed_time; kkt_time=ki.elapsed_time;
direct_reconstructions=oi.extra_reconstruction;
objective_evaluations=1; gradient_evaluations=1; kkt_mttkrp=ki.extra_mttkrp;
Z=X; F_checkpoint=F0; f_checkpoint=f0; accepted_iteration=0;
checkpoint_stopping=stopping; checkpoint_cache=current_cache;
checkpoint_first_cache=first_cache;
verified=X; verified_F=F0; verified_f=f0; verified_iteration=0;
verified_stopping=stopping;
q=settings.check_interval; theta=settings.safeguard_decrease_fraction;
t0=toc(clock_start);
budget_endpoint=ntcpf_budget_endpoint([],X,t0,0,1,f0,F0,initial_kkt,timemax);
check_record=zeros(1,0); checkpoint_iters=zeros(1,0);
checkpoint_f=zeros(1,0); checkpoint_fit=zeros(1,0); checkpoint_t=zeros(1,0);
candidate_f=zeros(1,0); reference_f=zeros(1,0);
acceptance_threshold_f=zeros(1,0);
checkpoint_before_f=zeros(1,0); interval_sweeps=zeros(1,0);
objective_iters=zeros(1,0); f_trace=zeros(1,0); F_trace=zeros(1,0);
kkt_trace=zeros(1,0); t_trace=zeros(1,0); trace_is_checkpoint=false(1,0);
iteration_t=zeros(1,itermax); lambda=NaN(itermax,3);
gamma_trace=NaN(itermax,3); adjustment_trace=NaN(itermax,3);
local_decrease=[];
if settings.diagnostic_local, local_decrease=NaN(itermax,3); end
coefficient_fallbacks=0; coefficient_calls=0; outside_count=0;
fallback_reasons=struct(); base_mttkrp=0; reference_mttkrp=0;
base_inner_sweeps=0; reference_inner_sweeps=0;
base_column_updates=0; reference_column_updates=0;
base_block_calls=0;
extra_mttkrp=0; reused_mttkrp=0; reference_reused_mttkrp=0;
num_checks=0; reference_failures=0; reference_time=0; safeguard_time=0;
coefficient_time=0; diagnostic_local_time=0; diagnostic_objective_failures=0;
local_linesearch_time=0; local_linesearch_attempts=0; local_linesearch_calls=0;
local_linesearch_alpha0=0; local_linesearch_partial=0; local_linesearch_full=0;
local_linesearch_no_direction=0; local_linesearch_numerical_fallbacks=0;
local_linesearch_reason_counts=struct(); local_linesearch_fallback_reasons=struct();
local_linesearch_last_iteration=0; local_alpha_trace=[];
if local_linesearch, local_alpha_trace=NaN(itermax,3); end
last_completed=0; since_checkpoint=0; status='iteration_limit';
failure_message=''; counts_complete=true; failed_check=struct();

for i=1:itermax
    if stopping.satisfied && i-1>=settings.min_iter
        status='stopping_tolerance'; break;
    end
    if toc(clock_start)>=timemax, status='time_limit'; break; end
    candidate=X; new_operator=previous_operator;
    grams={current_cache.Ugram,current_cache.Vgram,current_cache.Wgram};
    try
        for block=1:3
            other=setdiff(1:3,block);
            if block==1
                [P,Q,reused]=ntcpf_first_products(Y_mode,candidate,first_cache);
                base_mttkrp=base_mttkrp+double(~reused);
                reused_mttkrp=reused_mttkrp+double(reused);
            else
                Q=grams{other(1)}.*grams{other(2)};
                P=ntcpf_mode_rhs(block,Y_mode,candidate{1},candidate{2},candidate{3});
                base_mttkrp=base_mttkrp+1;
            end
            % Ridge-consistent AHALS uses the configured relative norm-change
            % tolerance. Legacy five-input kernel calls still default to 0.1.
            % It does not return inner sweep counts; do not fabricate them.
            block_input=candidate{block}; % current Gauss-Seidel block before AHALS
            base=BCD_blkUpdt(xi,block_input,Q,P,inneritermax,settings.inner_tolerance);
            base_block_calls=base_block_calls+1;
            base_inner_sweeps=NaN; base_column_updates=NaN;
            coeff_clock=tic;
            [beta,base,coefficient]=halpernstep(i,anchor{block}, ...
                previous_operator{block},X{block},base,stepmethod,modify,history);
            if beta==0
                accelerated=base;
            else
                raw=base+beta*(anchor{block}-base);
                if any(~isfinite(raw(:)))
                    beta=0; accelerated=base; coefficient.fallback=true;
                    coefficient.reason='nonfinite_combination';
                    coefficient.outside_unit_interval=false;
                else
                    accelerated=max(0,raw);
                end
            end
            coefficient_time=coefficient_time+toc(coeff_clock);
            coefficient_calls=coefficient_calls+1; lambda(i,block)=beta;
            gamma_trace(i,block)=coefficient.gamma;
            adjustment_trace(i,block)=coefficient.adjustment_norm;
            if coefficient.fallback
                coefficient_fallbacks=coefficient_fallbacks+1;
                reason=coefficient.reason;
                if ~isfield(fallback_reasons,reason), fallback_reasons.(reason)=0; end
                fallback_reasons.(reason)=fallback_reasons.(reason)+1;
            end
            outside_count=outside_count+double(coefficient.outside_unit_interval);
            if local_linesearch
                % P,Q are from the CURRENT Gauss-Seidel candidate with
                % other factors frozen; base is the feasible ridge-HALS
                % output from this block. No stale quadratic, reference
                % sweep, or additional tensor contraction is used.
                local_clock=tic;
                local_linesearch_attempts=local_linesearch_attempts+1;
                if strcmp(local_mode,'descent_budget')
                    [accelerated,alpha,local_info]= ...
                        ntcpf_local_halpern_budget(block_input,base,accelerated,Q,P,xi,local_theta);
                else
                    [accelerated,alpha,local_info]= ...
                        ntcpf_local_halpern_linesearch(base,accelerated,Q,P,xi);
                end
                local_linesearch_calls=local_linesearch_calls+1;
                local_alpha_trace(i,block)=alpha; local_linesearch_last_iteration=i;
                local_linesearch_alpha0=local_linesearch_alpha0+double(alpha==0);
                local_linesearch_partial=local_linesearch_partial+double(alpha>0 && alpha<1);
                local_linesearch_full=local_linesearch_full+double(alpha==1);
                local_linesearch_no_direction=local_linesearch_no_direction+double(local_info.no_direction);
                local_linesearch_numerical_fallbacks=local_linesearch_numerical_fallbacks+double(local_info.numerical_fallback);
                reason=local_info.reason;
                if ~isfield(local_linesearch_reason_counts,reason), local_linesearch_reason_counts.(reason)=0; end
                local_linesearch_reason_counts.(reason)=local_linesearch_reason_counts.(reason)+1;
                if local_info.numerical_fallback
                    if ~isfield(local_linesearch_fallback_reasons,reason), local_linesearch_fallback_reasons.(reason)=0; end
                    local_linesearch_fallback_reasons.(reason)=local_linesearch_fallback_reasons.(reason)+1;
                end
                local_linesearch_time=local_linesearch_time+toc(local_clock);
            end
            if settings.diagnostic_local
                diagnostic_clock=tic;
                local_decrease(i,block)=block_value(base,P,Q,xi)-block_value(accelerated,P,Q,xi);
                diagnostic_local_time=diagnostic_local_time+toc(diagnostic_clock);
            end
            candidate{block}=accelerated; new_operator{block}=base;
            grams{block}=accelerated'*accelerated;
            if block==3
                last_cache=struct('mode',3,'P',P,'Q',Q, ...
                    'U',candidate{1},'V',candidate{2}, ...
                    'Ugram',grams{1},'Vgram',grams{2}, ...
                    'current_W',candidate{3},'Wgram',grams{3});
            end
        end
    catch exception
        if ~numerical_exception(exception), rethrow(exception); end
        status='numerical_failure'; failure_message=exception.message;
        counts_complete=false; break;
    end
    X=candidate; previous_operator=new_operator; current_cache=last_cache;
    last_completed=i; since_checkpoint=since_checkpoint+1;
    guarded_checkpoint=check==1 && mod(i,q)==0;
    [current_F,current_f,current_cache,oi,candidate_ok,msg]=checked_objective( ...
        normY2,Y_mode,X,xi,current_cache);
    objective_evaluations=objective_evaluations+1;
    objective_time=objective_time+oi.elapsed_time;
    direct_reconstructions=direct_reconstructions+oi.extra_reconstruction;
    extra_mttkrp=extra_mttkrp+oi.extra_mttkrp;
    if ~candidate_ok, diagnostic_objective_failures=diagnostic_objective_failures+1; end
    if guarded_checkpoint
        safeguard_clock=tic; num_checks=num_checks+1;
        F_before=F_checkpoint;
        F_candidate=current_F;
        reference_clock=tic; reference_ok=true;
        try
            [BU,BV,BW,reference_cache,ri]=BCD_reference_sweep( ...
                Y_mode,Z{1},Z{2},Z{3},xi,inneritermax,checkpoint_first_cache);
            B={BU,BV,BW}; reference_mttkrp=reference_mttkrp+ri.mttkrp;
            reference_reused_mttkrp=reference_reused_mttkrp+ri.reused_mttkrp;
            reference_inner_sweeps=reference_inner_sweeps+ri.sweeps;
            reference_column_updates=reference_column_updates+ri.column_updates;
            [F_reference,f_reference,reference_cache,oi,reference_ok,msg_ref]= ...
                checked_objective(normY2,Y_mode,B,xi,reference_cache);
            objective_evaluations=objective_evaluations+1;
            objective_time=objective_time+oi.elapsed_time;
            direct_reconstructions=direct_reconstructions+oi.extra_reconstruction;
            extra_mttkrp=extra_mttkrp+oi.extra_mttkrp;
        catch exception
            if ~numerical_exception(exception), rethrow(exception); end
            reference_ok=false; F_reference=Inf; f_reference=Inf;
            msg_ref=exception.message; counts_complete=false;
        end
        reference_time=reference_time+toc(reference_clock);
        if ~reference_ok || F_reference>F_before
            reference_failures=reference_failures+1;
            if ~reference_ok
                status='reference_nonfinite'; failure_message=msg_ref;
            elseif F_reference-F_before<=128*eps*max(1,abs(F_before))
                status='reference_roundoff_limit';
                failure_message='Reference objective increased within floating-point resolution.';
            else
                status='reference_increase'; failure_message='Reference objective increased.';
            end
            failed_check=struct('iteration',i,'checkpoint_before',F_before, ...
                'candidate_f',F_candidate,'reference_f',F_reference, ...
                'interval_sweeps',since_checkpoint);
            verified=Z; verified_F=F_checkpoint; verified_f=f_checkpoint;
            verified_iteration=accepted_iteration; verified_stopping=checkpoint_stopping;
            current_cache=checkpoint_cache;
            safeguard_time=safeguard_time+toc(safeguard_clock);
            iteration_t(i)=toc(clock_start); break;
        end
        if theta==1
            % Direct comparison avoids cancellation in F_before+(F_reference-F_before).
            acceptance_threshold=F_reference;
            keep_candidate=candidate_ok && F_candidate<=F_reference;
        else
            required_decrease=theta*(F_before-F_reference);
            acceptance_threshold=F_before-required_decrease;
            keep_candidate=candidate_ok && F_before-F_candidate>=required_decrease;
        end
        if ~keep_candidate
            X=B; previous_operator=B; current_cache=reference_cache;
            current_F=F_reference; current_f=f_reference;
        end
        safeguard_time=safeguard_time+toc(safeguard_clock);
    elseif ~candidate_ok
        status='numerical_failure'; failure_message=msg;
        iteration_t(i)=toc(clock_start); break;
    end
    % The gradient and stop refer to the FINAL point selected above.
    try
        [~,stopping,first_cache,ki]=ntcpf_kkt_state(Y_mode,X,xi,current_cache,epsilon);
    catch exception
        if ~numerical_exception(exception), rethrow(exception); end
        status='numerical_failure'; failure_message=exception.message;
        counts_complete=false; iteration_t(i)=toc(clock_start); break;
    end
    kkt_time=kkt_time+ki.elapsed_time;
    kkt_mttkrp=kkt_mttkrp+ki.extra_mttkrp;
    extra_mttkrp=extra_mttkrp+ki.extra_mttkrp;
    gradient_evaluations=gradient_evaluations+1;
    verified=X; verified_F=current_F; verified_f=current_f;
    verified_iteration=i; verified_stopping=stopping;
    if guarded_checkpoint
        check_record(end+1)=double(~keep_candidate);
        checkpoint_iters(end+1)=i; checkpoint_f(end+1)=current_F;
        checkpoint_fit(end+1)=current_f; candidate_f(end+1)=F_candidate;
        reference_f(end+1)=F_reference; checkpoint_before_f(end+1)=F_before;
        acceptance_threshold_f(end+1)=acceptance_threshold;
        interval_sweeps(end+1)=since_checkpoint; since_checkpoint=0;
        Z=X; F_checkpoint=current_F; f_checkpoint=current_f; accepted_iteration=i;
        checkpoint_stopping=stopping; checkpoint_cache=current_cache;
        checkpoint_first_cache=first_cache; checkpoint_t(end+1)=toc(clock_start);
    end
    % KKT-target performance profiles require every actual outer record.
    objective_iters(end+1)=i; f_trace(end+1)=current_f; F_trace(end+1)=current_F;
    kkt_trace(end+1)=stopping.relative_residual;
    t_trace(end+1)=toc(clock_start); trace_is_checkpoint(end+1)=guarded_checkpoint;
    budget_endpoint=ntcpf_budget_endpoint(budget_endpoint,X,t_trace(end),i, ...
        numel(t_trace)+1,current_f,current_F,stopping.relative_residual,timemax);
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
% Return the point whose KKT was actually checked. An intermediate point
% meeting tolerance is not overwritten by an older safeguard checkpoint.
X=verified; final_F=verified_F; final_f=verified_f;
stopping=verified_stopping; returned_iteration=verified_iteration;
retain=objective_iters<=returned_iteration;
objective_iters=objective_iters(retain); f_trace=f_trace(retain); F_trace=F_trace(retain);
kkt_trace=kkt_trace(retain); t_trace=t_trace(retain); trace_is_checkpoint=trace_is_checkpoint(retain);
% A failed reference may return an earlier checkpoint and remove subsequent
% records. Keep the quality endpoint on that same retained actual trajectory.
if isfinite(budget_endpoint.iteration) && budget_endpoint.iteration>returned_iteration
    endpoint_iters=[0,objective_iters]; endpoint_times=[t0,t_trace];
    endpoint_index=find(endpoint_iters==returned_iteration,1,'last');
    budget_endpoint=ntcpf_budget_endpoint([],X,endpoint_times(endpoint_index), ...
        returned_iteration,endpoint_index,final_f,final_F,stopping.relative_residual,timemax);
end
U_oldproj=X{1}; V_oldproj=X{2}; W_oldproj=X{3};
out.budget_endpoint=budget_endpoint;
out.f=f_trace; out.fregu=F_trace; out.t=t_trace; out.kkt_rel=kkt_trace;
out.objective_iters=objective_iters; out.objective_is_checkpoint=trace_is_checkpoint;
out.f0=f0; out.initial_F=F0; out.initial_kkt=initial_kkt; out.t0=t0;
out.final_f=final_f; out.final_F=final_F; out.final_kkt=stopping.relative_residual;
out.f_hat=out.f; out.rela_f=abs(diff(f_trace))./f_trace(2:end);
out.rela_f_definition='Diagnostic relative fit changes; termination uses full KKT.';
out.iteration_t=iteration_t(1:last_completed);
out.iterations=last_completed; out.returned_iteration=returned_iteration;
out.status=status; out.failure_message=failure_message; out.stopping=stopping;
out.stopping_iteration=returned_iteration; out.stopping_rule=stopping.rule;
out.stopping_check_scope='initial point and every actual outer sweep after any acceptance decision';
out.trace_objective=true; out.requested_trace_objective=settings.trace_objective;
out.check_interval=q; out.checkpoint_iters=checkpoint_iters;
out.safeguard_decrease_fraction=theta;
out.safeguard_acceptance_rule='reference_descent_fraction_v1';
out.acceptance_threshold_f=acceptance_threshold_f;
out.checkpoint_f=checkpoint_f; out.checkpoint_fit=checkpoint_fit; out.checkpoint_t=checkpoint_t;
out.candidate_f=candidate_f; out.reference_f=reference_f;
out.checkpoint_before_f=checkpoint_before_f; out.checkpoint_interval_sweeps=interval_sweeps;
out.check_record=check_record; out.num_rollbacks=sum(check_record);
out.num_checks=num_checks; out.num_completed_checks=numel(check_record);
out.reference_failures=reference_failures; out.failed_check=failed_check;
out.partial_interval_discarded=last_completed>returned_iteration;
out.returned_is_checkpoint=check==1 && returned_iteration==accepted_iteration;
out.last_safeguard_iteration=accepted_iteration;
out.reference_time=reference_time; out.safeguard_time=safeguard_time;
out.objective_time=objective_time; out.kkt_time=kkt_time; out.coefficient_time=coefficient_time;
out.direct_reconstructions=direct_reconstructions; out.extra_reconstruction=direct_reconstructions;
out.objective_evaluations=objective_evaluations; out.gradient_evaluations=gradient_evaluations;
out.diagnostic_objective_failures=diagnostic_objective_failures;
out.coefficient_fallbacks=coefficient_fallbacks; out.lambda_fallbacks=coefficient_fallbacks;
out.coefficient_calls=coefficient_calls; out.fallback_reasons=fallback_reasons;
out.lambda=lambda(1:last_completed,:); out.lambda_outside_unit_interval=outside_count;
out.gamma=gamma_trace(1:last_completed,:); out.adjustment_norm=adjustment_trace(1:last_completed,:);
valid_gamma=out.gamma(isfinite(out.gamma));
out.gamma_nonzero_calls=sum(valid_gamma>0); out.gamma_max=0; out.gamma_mean=0;
if ~isempty(valid_gamma), out.gamma_max=max(valid_gamma); out.gamma_mean=mean(valid_gamma); end
valid_adjustment=out.adjustment_norm(isfinite(out.adjustment_norm)); out.adjustment_norm_max=0;
if ~isempty(valid_adjustment), out.adjustment_norm_max=max(valid_adjustment); end
out.modification=modify; out.gamma_rule='previous_correction_budget_v1';
out.base_mttkrp=base_mttkrp; out.reference_mttkrp=reference_mttkrp;
out.extra_mttkrp=extra_mttkrp; out.kkt_mttkrp=kkt_mttkrp;
out.reused_mttkrp=reused_mttkrp; out.reference_reused_mttkrp=reference_reused_mttkrp;
out.initialization_mttkrp=initialization_mttkrp;
out.total_mttkrp=initialization_mttkrp+base_mttkrp+reference_mttkrp+extra_mttkrp;
out.num_mttkrp=out.total_mttkrp;
out.base_inner_sweeps=base_inner_sweeps; out.reference_inner_sweeps=reference_inner_sweeps;
out.base_column_updates=base_column_updates; out.reference_column_updates=reference_column_updates;
out.base_block_calls=base_block_calls;
out.inner_solver='ridge_ahals_norm_update_v1';
out.inner_stopping_rule='ahals_norm_update_ratio_v1';
out.inner_tolerance=settings.inner_tolerance;
out.inner_work_counts_available=base_block_calls==0;
out.mttkrp_counts_complete=counts_complete;
out.operation_counts_complete=counts_complete && out.inner_work_counts_available;
out.reference_history=settings.reference_history;
out.reference_map='one cyclic ridge-HALS column sweep per factor';
% Matching the ridge objective is an implementation fact. This runtime
% flag does not certify all assumptions of a manuscript convergence theorem.
out.halpern_local_linesearch=local_linesearch;
out.local_linesearch_mode='none'; out.local_linesearch_decrease_fraction=NaN;
if local_linesearch
    out.local_linesearch_mode=local_mode;
    if strcmp(local_mode,'descent_budget'), out.local_linesearch_decrease_fraction=local_theta; end
end
out.local_linesearch_time=local_linesearch_time;
out.local_linesearch_attempts=local_linesearch_attempts;
out.local_linesearch_calls=local_linesearch_calls;
out.local_linesearch_alpha0=local_linesearch_alpha0;
out.local_linesearch_partial=local_linesearch_partial;
out.local_linesearch_full=local_linesearch_full;
out.local_linesearch_no_direction=local_linesearch_no_direction;
out.local_linesearch_numerical_fallbacks=local_linesearch_numerical_fallbacks;
out.local_linesearch_reason_counts=local_linesearch_reason_counts;
out.local_linesearch_fallback_reasons=local_linesearch_fallback_reasons;
if local_linesearch
    out.local_linesearch_alpha_trace=local_alpha_trace(1:local_linesearch_last_iteration,:);
end
out.positive_ridge_theory_eligible=false;
out.theory_scope=['Coordinate updates minimize the ridge subproblem; whole-factor solves are inexact. ', ...
    'No automatic theorem certification; stopping uses the common regularized KKT residual.'];
if local_linesearch && strcmp(local_mode,'descent_budget')
    out.theory_scope=['Descent-budget local protection: retain a fixed positive fraction of the base block descent in exact arithmetic. ', ...
        'No automatic theorem certification; floating-point fallback and finite stopping do not certify convergence.'];
elseif local_linesearch
    out.theory_scope=['Local analytic segment minimization from the base ridge-HALS block update. ', ...
        'In exact arithmetic with xi>0, complete cyclic HALS sweeps and uniformly bounded inner work, ', ...
        'cluster points of an infinite uninterrupted sequence are stationary. ', ...
        'Floating-point fallback and finite stopping are not a theorem certificate.'];
end
out.diagnostic_local=settings.diagnostic_local; out.diagnostic_local_time=diagnostic_local_time;
if settings.diagnostic_local, out.local_extra_decrease=local_decrease(1:last_completed,:); end
if isStore
    out.Ustore=Ustore(:,:,1:returned_iteration);
    out.Vstore=Vstore(:,:,1:returned_iteration); out.Wstore=Wstore(:,:,1:returned_iteration);
end
out.total_runtime=toc(clock_start);
end

function value=block_value(A,P,Q,xi)
value=0.5*sum(sum((A'*A).*Q))-sum(A(:).*P(:))+0.5*xi*norm(A,'fro')^2;
end
function [F,f,cache,info,ok,message]=checked_objective(normY2,Y_mode,X,xi,cache)
clock_start=tic; needs_mttkrp=isempty(cache);
try
    [F,f,cache,info]=ntcpf_regobjective(normY2,Y_mode,X{1},X{2},X{3},xi,cache);
    ok=true; message='';
catch exception
    if ~numerical_exception(exception), rethrow(exception); end
    F=Inf; f=Inf; ok=false; message=exception.message;
    info=struct('extra_mttkrp',double(needs_mttkrp),'extra_reconstruction',0,'elapsed_time',toc(clock_start));
end
end
function yes=numerical_exception(exception)
ids={'BCD_blkUpdt:NonfiniteInput','BCD_blkUpdt:NonfiniteUpdate', ...
    'BCD_blkUpdt:InvalidDiagonal','halpernstep:InvalidBaseOutput', ...
    'ntcpf_regobjective:NonfiniteFactors','ntcpf_regobjective:NonfiniteObjective', ...
    'ntcpf_regobjective:NegativeResidual','ntcpf_kkt_state:InvalidState'};
yes=any(strcmp(exception.identifier,ids));
end
