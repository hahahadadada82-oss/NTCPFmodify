function result = r4_run_block(problem,U0,opts,method)
% Common adapter for the corrected alternating algorithms.
run_clock=tic;
opt.U=max(0,U0{1}); opt.V=max(0,U0{2}); opt.W=max(0,U0{3});
opt.xi=problem.xi; opt.timemax=opts.max_time; opt.itermax=opts.max_iters;
opt.inneritermax=opts.inner_iters; opt.inner_tolerance=opts.inner_tolerance;
opt.epsilon=opts.stop_tolerance; opt.isStore=0;
opt.check_interval=opts.check_interval;
opt.trace_objective=opts.trace_objective;
opt.modify='N'; opt.projchoose=opts.history;
initial=r4_objective(r4_pack(U0),problem);
core_offset=toc(run_clock);
if strcmp(method,'HER')
    [A,B,C,out]=herBCD(problem.Y,problem.rank,opt);
elseif strcmp(method,'AHALS')
    opt.stepmethod='BASE';
    [~,A,B,C,out]=HalpernBCD(problem.Y,problem.rank,0,opt);
else
    opt.stepmethod=method;
    [~,A,B,C,out]=HalpernBCD(problem.Y,problem.rank,1,opt);
end
result.runtime=toc(run_clock);
result.factors={A,B,C};
result.details=out;
result.trace.t=[0,core_offset+reshape(out.t,1,[])];
result.trace.F=[initial,reshape(out.fregu,1,[])];
result.trace.fit=[initial-penalty(U0,problem.xi),reshape(out.f,1,[])];
if isfield(out,'objective_iters')
    result.trace.iter=[0,reshape(out.objective_iters,1,[])];
else
    result.trace.iter=0:numel(out.fregu);
end
% Keep all feasible candidates as diagnostics; performance profiles for
% safeguarded methods use the accepted checkpoint sequence only.
result.diagnostic_trace=result.trace;
if ~any(strcmp(method,{'AHALS','HER'}))
    keep=[true,ismember(result.trace.iter(2:end),out.checkpoint_iters)];
    result.trace.t=result.trace.t(keep);
    result.trace.F=result.trace.F(keep);
    result.trace.fit=result.trace.fit(keep);
    result.trace.iter=result.trace.iter(keep);
end
validation_clock=tic;
result.metrics=r4_metrics(result.factors,problem);
result.validation_time=toc(validation_clock);
result.trace.t(end+1)=result.runtime;
result.trace.F(end+1)=result.metrics.objective;
result.trace.fit(end+1)=result.metrics.fit;
result.trace.iter(end+1)=result.trace.iter(end);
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
