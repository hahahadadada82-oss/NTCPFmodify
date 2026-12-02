function report = r4a_check_block(bases)
%R4A_CHECK_BLOCK Verify unified metadata leaves original block trajectories.
% Uses a tiny positive-ridge problem, direct original-adapter comparison,
% and independent residual/KKT validation. No external packages are needed.
if nargin<1 || isempty(bases), bases={'AHALS','HER'}; end
if ischar(bases) || isstring(bases), bases=cellstr(bases); end
assert(all(ismember(bases,{'AHALS','HER'})),'Select AHALS and/or HER.');
r4a_setup();
kernel_report=r4_check_regularized_ahals();
assert(kernel_report.passed,'R4U:BlockKernel','The preserved regularized AHALS kernel check failed.');
saved_rng=rng; guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(3551202,'twister');
dimensions=[5,6,4]; rank=2;
truth=cell(1,3); U0=cell(1,3);
for n=1:3
    truth{n}=0.1+rand(dimensions(n),rank);
    U0{n}=0.1+rand(dimensions(n),rank);
end
Y=r4_reconstruct(truth);
problem=r4_problem(Y,rank,0.05);
opts=r4_config('smoke');
opts.max_iters=4; opts.max_time=Inf; opts.stop_tolerance=0;
opts.inner_iters=3; opts.inner_tolerance=0.1; opts.check_interval=2;
opts.trace_objective=true; opts.store_trace_factors=true;
methods={};
if any(strcmp(bases,'AHALS'))
    methods={'AHALS','AHALS-HFA-E-BF','AHALS-HFB-R-AF'};
end
if any(strcmp(bases,'HER')), methods{end+1}='HER'; end
checked=0; worst_objective_error=0; worst_kkt_error=0;
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k});
    guards=false;
    if spec.is_halpern, guards=[false,true]; end
    for guarded=guards
        opts.halpern_safeguard=guarded;
        actual=r4a_run_block(problem,U0,opts,spec);
        legacy=spec.base_method;
        if spec.is_halpern, legacy=spec.halpern_method; end
        original=r4_run_block(problem,U0,opts,legacy);
        assert(isequaln(actual.factors,original.factors) && ...
            isequaln(actual.trace.x,original.trace.x), ...
            'R4U:BlockEquivalence','The unified wrapper changed the original block trajectory.');
        if isfield(original.details,'lambda')
            assert(isequaln(actual.details.lambda,original.details.lambda), ...
                'R4U:BlockEquivalence','The unified wrapper changed the original coefficients.');
        end
        assert(strcmp(actual.method,spec.id) && strcmp(actual.base_method,spec.base_method));
        if guarded
            assert(strcmp(actual.window_reference,'exact_column_scan') && ...
                strcmp(actual.acceptance_mode,'periodic_window') && ...
                isequaln(actual.details.reference_f,original.details.reference_f), ...
                'R4U:BlockReference','The original reference scan was not preserved.');
        else
            assert(strcmp(actual.window_reference,'none') && strcmp(actual.acceptance_mode,'always'));
        end
        for j=1:size(actual.trace.x,2)
            independent=r4_metrics(r4_unpack(actual.trace.x(:,j),problem),problem);
            ef=abs(actual.trace.F(j)-independent.objective)/max(1,abs(independent.objective));
            ek=abs(actual.trace.kkt_rel(j)-independent.kkt_rel)/max(1,abs(independent.kkt_rel));
            worst_objective_error=max(worst_objective_error,ef);
            worst_kkt_error=max(worst_kkt_error,ek);
            assert(ef<1e-8 && ek<1e-8,'R4U:BlockMetrics', ...
                'A stored regularized objective or KKT does not match the actual iterate.');
        end
        checked=checked+1;
    end
end
report=struct('passed',true,'checked_runs',checked, ...
    'original_trajectory_preserved',true,'reference_scan_preserved',true, ...
    'worst_objective_error',worst_objective_error,'worst_kkt_error',worst_kkt_error, ...
    'validation_xi',problem.xi);
report.kernel=kernel_report;
end
