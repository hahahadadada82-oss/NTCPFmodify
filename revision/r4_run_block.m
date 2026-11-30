function result = r4_run_block(problem,U0,opts,method)
% Common adapter for the corrected alternating algorithms.
run_clock=tic;
legacy_history='BF';
if isfield(opts,'history'), legacy_history=opts.history; end
spec=r4_method_spec(method,legacy_history);
if spec.is_external
    error('R4:BlockMethod','Use the external adapter for %s.',spec.id);
end
safeguard=false;
if isfield(opts,'halpern_safeguard'), safeguard=opts.halpern_safeguard; end
assert(isscalar(safeguard) && (islogical(safeguard) || ...
    (isnumeric(safeguard) && isreal(safeguard) && any(safeguard==[0,1]))), ...
    'R4:SafeguardFlag','halpern_safeguard must be scalar true or false.');
safeguard=logical(safeguard) && spec.is_halpern;
capture=false;
if isfield(opts,'store_trace_factors'), capture=opts.store_trace_factors; end
assert(isscalar(capture) && (islogical(capture) || ...
    (isnumeric(capture) && isreal(capture) && any(capture==[0,1]))), ...
    'R4:TraceStorage','store_trace_factors must be scalar true or false.');
capture=logical(capture);
opt.U=max(0,U0{1}); opt.V=max(0,U0{2}); opt.W=max(0,U0{3});
opt.xi=problem.xi; opt.timemax=opts.max_time; opt.itermax=opts.max_iters;
opt.inneritermax=opts.inner_iters; opt.inner_tolerance=opts.inner_tolerance;
opt.epsilon=opts.stop_tolerance; opt.isStore=double(capture);
opt.check_interval=opts.check_interval;
% In check=0 mode these evaluations record the trajectory; they do not
% compare an update with a reference or decide whether it is accepted.
opt.trace_objective=opts.trace_objective;
opt.modify='N'; opt.projchoose='BF';
if spec.is_halpern, opt.projchoose=spec.history; end
initial=r4_objective(r4_pack(U0),problem);
core_offset=toc(run_clock);
% Apply the same whole-run budget as external adapters: the common initial
% evaluation and adapter setup already consumed core_offset seconds.
opt.timemax=max(realmin,opts.max_time-core_offset);
if strcmp(spec.family,'HER')
    acceptance_mode='her_native_restart';
    [A,B,C,out]=herBCD(problem.Y,problem.rank,opt);
elseif strcmp(spec.family,'AHALS')
    acceptance_mode='ahals_native';
    opt.stepmethod='BASE';
    [~,A,B,C,out]=HalpernBCD(problem.Y,problem.rank,0,opt);
else
    opt.stepmethod=spec.family;
    acceptance_mode='halpern_unchecked';
    if safeguard, acceptance_mode='halpern_periodic_safeguard'; end
    [~,A,B,C,out]=HalpernBCD(problem.Y,problem.rank,double(safeguard),opt);
end
result.factors={A,B,C};
result.method=spec.id; result.method_family=spec.family;
result.method_history=spec.history; result.method_canonical_id=spec.canonical_id;
result.method_spec=spec;
result.halpern_safeguard=safeguard; result.acceptance_mode=acceptance_mode;
result.trace.t=[0,core_offset+reshape(out.t,1,[])];
result.trace.F=[initial,reshape(out.fregu,1,[])];
result.trace.fit=[initial-penalty(U0,problem.xi),reshape(out.f,1,[])];
if isfield(out,'objective_iters')
    result.trace.iter=[0,reshape(out.objective_iters,1,[])];
else
    result.trace.iter=0:numel(out.fregu);
end
% Unchecked Halpern updates are actual iterates and are all retained.
% Only the explicit safeguarded mechanism filters to accepted checkpoints.
result.trace.is_accepted=true(size(result.trace.t));
if safeguard
    result.trace.is_accepted=[true,ismember(result.trace.iter(2:end),out.checkpoint_iters)];
end
result.diagnostic_trace=result.trace;
if safeguard
    keep=result.trace.is_accepted;
    result.trace.t=result.trace.t(keep);
    result.trace.F=result.trace.F(keep);
    result.trace.fit=result.trace.fit(keep);
    result.trace.iter=result.trace.iter(keep);
    result.trace.is_accepted=result.trace.is_accepted(keep);
end
% The last record is the actual returned state, including a repeated final
% checkpoint. Factor snapshots follow precisely these accepted trace records.
result.trace.t(end+1)=NaN;
result.trace.F(end+1)=out.final_F;
result.trace.fit(end+1)=out.final_f;
result.trace.iter(end+1)=out.returned_iteration;
result.trace.is_accepted(end+1)=true;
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
                'R4:TraceStorage','Accepted trace iteration is absent from the core history.');
            point={out.Ustore(:,:,iteration),out.Vstore(:,:,iteration),out.Wstore(:,:,iteration)};
            result.trace.x(:,j)=r4_pack(point);
        end
    end
    result.trace.x(:,end)=r4_pack(result.factors);
    out=rmfield(out,{'Ustore','Vstore','Wstore'});
end
out.method_family=spec.family; out.method_history=spec.history;
out.method_canonical_id=spec.canonical_id;
out.halpern_safeguard=safeguard; out.acceptance_mode=acceptance_mode;
out.trace_storage=struct('enabled',capture,'overhead_in_runtime',true, ...
    'policy','trace.x contains only trace-aligned accepted factors; final duplicate is the returned state.');
out.adapter_setup_time=core_offset;
out.requested_max_time=opts.max_time;
out.core_time_budget=opt.timemax;
result.stopping=out.stopping;
result.details=out;
result.runtime=toc(run_clock);
result.trace.t(end)=result.runtime;
validation_clock=tic;
result.metrics=r4_metrics(result.factors,problem);
result.validation_time=toc(validation_clock);
result.trace.F(end)=result.metrics.objective;
result.trace.fit(end)=result.metrics.fit;
result.status='completed_budget_or_native_stop';
if isfield(out,'status'), result.status=out.status; end
result.work=struct('mttkrp',NaN,'function_evaluations',NaN,'gradient_evaluations',NaN);
if isfield(out,'total_mttkrp')
    result.work.mttkrp=out.total_mttkrp+1; % adapter's initial objective
elseif isfield(out,'num_mttkrp')
    result.work.mttkrp=out.num_mttkrp+1;
end
if isfield(out,'objective_evaluations')
    result.work.function_evaluations=out.objective_evaluations+1;
end
result.work.validation_mttkrp=problem.order;
result.work.validation_reconstructions=1;
end

function p=penalty(U,xi)
p=0;
for j=1:numel(U), p=p+0.5*xi*sum(U{j}(:).^2); end
end
