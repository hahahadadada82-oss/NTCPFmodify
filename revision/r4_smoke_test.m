function report = r4_smoke_test(include_external)
% Small scientific correctness checks; no benchmark performance claims.
if nargin<1, include_external=false; end
r4_setup();
saved_rng=rng; rng_guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(35512,'twister');
U={rand(5,2),rand(6,2),rand(4,2)};
Y=tensorForm([5,6,4],U{1},U{2},U{3});
problem=r4_problem(Y,2,1e-4);
delta=r4_reconstruct(U,problem)-Y;
assert(norm(delta(:))<1e-12,'Legacy and shared tensor conventions disagree.');
report.gradients=r4_check_gradients();
report.kkt_cache=r4_check_kkt_cache();
report.original_ahals=r4_check_original_ahals();
report.method_dispatch=r4_check_methods(true); % 19 defaults plus legacy HC alias checks
report.common_stopping=r4_check_stopping(include_external);
U0={rand(5,2),rand(6,2),rand(4,2)};
[~,modes]=dim_norm_mode(Y);
m0=r4_metrics(U0,problem);
% The preserved original kernel uses xi only in its denominator. Check
% reference data-fit descent at xi=0; this makes no positive-ridge claim.
reference_problem=r4_problem(Y,2,0);
[A,B,C]=BCD_reference_sweep(modes,U0{1},U0{2},U0{3},0,100);
reference_initial=r4_metrics(U0,reference_problem);
mb=r4_metrics({A,B,C},reference_problem);
assert(mb.fit<=reference_initial.fit+1e-12,'Unregularized reference data fit increased.');
assert(all(A(:)>=0) && all(B(:)>=0) && all(C(:)>=0),'Reference infeasible.');
[beta,~]=halpernstep(1,U0{1},U0{1},U0{1},U0{1},'HFB','N','BF');
assert(isfinite(beta),'Degenerate Halpern coefficient is not safeguarded.');
cfg=r4_config('smoke'); cfg.max_time=Inf; cfg.max_iters=5;
cfg.methods={'AHALS','HER'}; % the 19 default Halpern configurations were checked above
cfg.store_trace_factors=true;
for k=1:numel(cfg.methods)
    method=cfg.methods{k};
    result=r4_run_block(problem,U0,cfg,method);
    assert(result.metrics.finite && result.metrics.nonnegative,'Invalid returned solution.');
    assert(numel(result.trace.t)==numel(result.trace.F),'Trace lengths disagree.');
    assert(all(diff(result.trace.t)>=0),'Time trace is not monotone.');
    report.([method,'_trace'])=r4_check_trace_factors(result,problem,U0);
    report.(method)=result.metrics;
end
[~,rho,ratios]=r4_performance_profile([1,2;Inf,1;Inf,Inf],[1,2,10]);
assert(abs(rho(end,1)-1/3)<1e-12 && abs(rho(end,2)-2/3)<1e-12, ...
    'Failed problems were dropped or profiles were forced to one.');
assert(isinf(ratios(3,1)) && isinf(ratios(3,2)));
if include_external
    a=r4_run_lbfgsb(problem,U0,cfg);
    b=r4_run_tensorlab_gn(problem,U0,cfg);
    assert(a.metrics.finite && a.metrics.nonnegative);
    assert(b.metrics.finite && b.metrics.nonnegative);
    assert(a.metrics.objective<=m0.objective+1e-8);
    assert(b.metrics.objective<=m0.objective+1e-8);
    report.LBFGSB_trace=r4_check_trace_factors(a,problem,U0);
    report.GN_trace=r4_check_trace_factors(b,problem,U0);
    report.LBFGSB=a.metrics; report.GN=b.metrics;
end
report.passed=true;
report.covered_methods=r4_method_ids();
if ~include_external
    specs=r4_method_specs(report.covered_methods);
    report.covered_methods=report.covered_methods(~[specs.is_external]);
end
disp(report);
end
