function result = r4_run_block(problem,U0,opts,method)
% Common adapter: one online full KKT test at every actual outer point.
% Initial objective/gradient are evaluated ONCE in the core. Saved objective,
% gradient residual, timing and factors all refer to the same actual point.
run_clock=tic; opts=r4_options(opts);
legacy_history='BF';
if isfield(opts,'history'), legacy_history=opts.history; end
spec=r4_method_spec(method,legacy_history);
if spec.is_external, error('R4:BlockMethod','Use the external adapter for %s.',spec.id); end
r4_validate_start(U0,problem);
safeguard=false;
if isfield(opts,'halpern_safeguard'), safeguard=opts.halpern_safeguard; end
assert(isscalar(safeguard) && (islogical(safeguard) || ...
    (isnumeric(safeguard) && isreal(safeguard) && any(safeguard==[0,1]))), ...
    'R4:SafeguardFlag','halpern_safeguard must be scalar true or false.');
safeguard=logical(safeguard) && spec.is_halpern;
local=opts.halpern_local_linesearch && spec.is_halpern;
assert(~(local && safeguard),'R4:LocalLinesearchConflict','Local and periodic acceptance are mutually exclusive.');
if local
    validateattributes(problem.xi,{'numeric'},{'real','finite','scalar','positive'}, ...
        mfilename,'xi (local line-search ridge)');
end
capture=opts.store_trace_factors;
opt.U=U0{1}; opt.V=U0{2}; opt.W=U0{3};
opt.xi=problem.xi; opt.itermax=opts.max_iters;
opt.inneritermax=opts.inner_iters; opt.inner_tolerance=opts.inner_tolerance;
opt.epsilon=opts.stop_tolerance; opt.isStore=double(capture);
opt.check_interval=opts.check_interval; opt.trace_objective=opts.trace_objective;
opt.safeguard_decrease_fraction=opts.safeguard_decrease_fraction;
opt.halpern_local_linesearch=local; % mask off for both AHALS and HER baseline calls
opt.local_linesearch_mode=opts.local_linesearch_mode;
opt.local_linesearch_decrease_fraction=opts.local_linesearch_decrease_fraction;
opt.modify=spec.modification; opt.projchoose='BF';
if spec.is_halpern, opt.projchoose=spec.history; end
core_offset=toc(run_clock);
opt.timemax=max(realmin,opts.max_time-core_offset);
if strcmp(spec.family,'HER')
    acceptance_mode='her_native_restart';
    opt.her_restart_objective='regularized'; % same F_xi as solving and KKT
    [A,B,C,out]=herBCD(problem.Y,problem.rank,opt);
elseif strcmp(spec.family,'AHALS')
    acceptance_mode='ahals_native'; opt.stepmethod='BASE';
    [~,A,B,C,out]=HalpernBCD(problem.Y,problem.rank,0,opt);
else
    opt.stepmethod=spec.family; acceptance_mode='halpern_unchecked';
    if safeguard, acceptance_mode='halpern_periodic_safeguard'; end
    if local, acceptance_mode='local_linesearch'; end
    [~,A,B,C,out]=HalpernBCD(problem.Y,problem.rank,double(safeguard),opt);
end
result.factors={A,B,C}; result.method=spec.id; result.method_family=spec.family;
result.method_history=spec.history; result.method_modification=spec.modification;
result.gamma_rule=spec.gamma_rule; result.method_canonical_id=spec.canonical_id;
result.method_spec=spec; result.halpern_safeguard=safeguard;
result.halpern_local_linesearch=local;
result.local_linesearch_mode='none'; result.local_linesearch_decrease_fraction=NaN;
if local
    result.local_linesearch_mode=opts.local_linesearch_mode;
    if strcmp(opts.local_linesearch_mode,'descent_budget')
        result.local_linesearch_decrease_fraction=opts.local_linesearch_decrease_fraction;
    end
end
result.acceptance_mode=acceptance_mode;
result.safeguard_decrease_fraction=opts.safeguard_decrease_fraction;
result.inner_solver='ridge_ahals_norm_update_v1';
result.inner_stopping_rule='ahals_norm_update_ratio_v1';
result.inner_tolerance=out.inner_tolerance;
result.budget_endpoint=out.budget_endpoint;
if isfinite(result.budget_endpoint.time)
    result.budget_endpoint.time=result.budget_endpoint.time+core_offset;
end
out=rmfield(out,'budget_endpoint'); % retain one copy, outside duplicate details
result.trace.t=core_offset+[out.t0,reshape(out.t,1,[])];
result.trace.F=[out.initial_F,reshape(out.fregu,1,[])];
result.trace.fit=[out.f0,reshape(out.f,1,[])];
result.trace.kkt_rel=[out.initial_kkt,reshape(out.kkt_rel,1,[])];
result.trace.iter=[0,reshape(out.objective_iters,1,[])];
% Intermediate protected-mode states are actual outer iterates too. They
% remain in the trajectory and can meet KKT between acceptance checkpoints.
result.trace.is_accepted=true(size(result.trace.t));
result.trace.is_checkpoint=[true,reshape(out.objective_is_checkpoint,1,[])];
result.trace.t(end+1)=NaN; result.trace.F(end+1)=out.final_F;
result.trace.fit(end+1)=out.final_f; result.trace.kkt_rel(end+1)=out.final_kkt;
result.trace.iter(end+1)=out.returned_iteration; result.trace.is_accepted(end+1)=true;
result.trace.is_checkpoint(end+1)=safeguard && ...
    (out.returned_iteration==0 || ismember(out.returned_iteration,out.checkpoint_iters));
if capture
    assert(all(isfield(out,{'Ustore','Vstore','Wstore'})), ...
        'R4:TraceStorage','The core did not return its requested factor history.');
    initial_x=r4_pack(U0);
    result.trace.x=zeros(numel(initial_x),numel(result.trace.t));
    for j=1:numel(result.trace.t)-1
        iteration=result.trace.iter(j);
        if iteration==0
            result.trace.x(:,j)=initial_x;
        else
            assert(iteration<=size(out.Ustore,3), ...
                'R4:TraceStorage','Actual trace iteration is absent from the core history.');
            result.trace.x(:,j)=r4_pack({out.Ustore(:,:,iteration), ...
                out.Vstore(:,:,iteration),out.Wstore(:,:,iteration)});
        end
    end
    result.trace.x(:,end)=r4_pack(result.factors);
    out=rmfield(out,{'Ustore','Vstore','Wstore'});
end
out.method_family=spec.family; out.method_history=spec.history;
out.method_modification=spec.modification; out.modification=spec.modification;
out.gamma_rule=spec.gamma_rule; out.method_canonical_id=spec.canonical_id;
out.halpern_safeguard=safeguard; out.acceptance_mode=acceptance_mode;
out.halpern_local_linesearch=local;
out.local_linesearch_mode=result.local_linesearch_mode;
out.local_linesearch_decrease_fraction=result.local_linesearch_decrease_fraction;
out.safeguard_decrease_fraction=opts.safeguard_decrease_fraction;
out.trace_storage=struct('enabled',capture,'overhead_in_runtime',true, ...
    'policy','All actual outer points; final duplicate is the returned state.');
out.adapter_setup_time=core_offset; out.adapter_initial_objective_evaluations=0;
out.requested_max_time=opts.max_time; out.core_time_budget=opt.timemax;
out.stop_tolerance=opts.stop_tolerance; out.stopping_rule='projected_kkt_relative_v1';
result.stopping=out.stopping; result.details=out;
result.runtime=toc(run_clock); result.trace.t(end)=result.runtime;
result.budget_endpoint=ntcpf_budget_endpoint(result.budget_endpoint,result.factors, ...
    result.trace.t(end),out.returned_iteration,numel(result.trace.t), ...
    out.final_f,out.final_F,out.final_kkt,opts.max_time);
result.diagnostic_trace=result.trace;
validation_clock=tic; result.metrics=r4_metrics(result.factors,problem);
result.validation_time=toc(validation_clock);
% Independent offline validation NEVER overwrites a timed online point.
result.status=out.status;
result.work=struct('mttkrp',out.total_mttkrp, ...
    'function_evaluations',out.objective_evaluations, ...
    'gradient_evaluations',out.gradient_evaluations, ...
    'reused_mttkrp',out.reused_mttkrp,'kkt_mttkrp',out.kkt_mttkrp, ...
    'validation_mttkrp',problem.order,'validation_reconstructions',1);
end
