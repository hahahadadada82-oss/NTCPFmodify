function report = r4a_check_budget_endpoint()
%R4A_CHECK_BUDGET_ENDPOINT Check quality-factor alignment and budget overruns.
% Exercises real block trajectories, independently reconstructs their saved
% endpoint fits, and replays a budget cut through an actual trajectory. No
% external solver or large tensor is required.
r4a_setup();
saved_rng=rng; guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(3551228,'twister');
dims=[5,6,4]; rank=2; truth=cell(1,3); U0=truth;
for n=1:3
    truth{n}=0.1+rand(dims(n),rank);
    U0{n}=0.1+rand(dims(n),rank);
end
problem=r4_problem(r4_reconstruct(truth),rank,0.05);
opts=r4_config('smoke');
opts.max_iters=4; opts.max_time=Inf; opts.stop_tolerance=0;
opts.inner_iters=3; opts.inner_tolerance=0.1;
opts.check_interval=2; opts.halpern_safeguard=true;
opts.trace_objective=true; opts.store_trace_factors=true;
methods={'AHALS','HER','AHALS-HFB-E-AF'};
checked=0; worst_fit_error=0;
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k});
    r=r4a_run_block(problem,U0,opts,spec);
    r=r4a_attach_factor_recovery(r,truth,opts.max_time);
    e=r.budget_endpoint;
    assert(e.valid && e.trace_index==numel(r.trace.t) && ...
        isequal(r4_pack(e.factors),r.trace.x(:,e.trace_index)), ...
        'R4A:EndpointCheck','A saved factor tuple does not match its scalar record.');
    reconstructed=r4_reconstruct(e.factors);
    independent_fit=0.5*sum((problem.Y(:)-reconstructed(:)).^2);
    fit_error=abs(e.fit-independent_fit)/max(1,independent_fit);
    worst_fit_error=max(worst_fit_error,fit_error);
    assert(fit_error<1e-10,'R4A:EndpointCheck', ...
        'The endpoint objective differs from an independent direct residual.');

    % Reproduce the prior failure mode: later terminal factors exist, but
    % the final budget-valid record is an earlier, distinct actual iterate.
    cut_index=2;
    assert(numel(r.trace.t)>cut_index+1 && r.trace.t(cut_index+1)>r.trace.t(cut_index));
    cut=(r.trace.t(cut_index)+r.trace.t(cut_index+1))/2;
    replay=ntcpf_budget_endpoint();
    for j=1:numel(r.trace.t)
        factors=r4_unpack(r.trace.x(:,j),problem);
        replay=ntcpf_budget_endpoint(replay,factors,r.trace.t(j), ...
            r.trace.iter(j),j,r.trace.fit(j),r.trace.F(j),r.trace.kkt_rel(j),cut);
    end
    assert(replay.valid && replay.trace_index==cut_index && ...
        isequal(r4_pack(replay.factors),r.trace.x(:,cut_index)), ...
        'R4A:EndpointBudget','A late terminal point replaced the in-budget factors.');
    limited=r; limited.budget_endpoint=replay;
    limited=r4a_attach_factor_recovery(limited,truth,cut);
    expected=r4_factor_error(r4_unpack(r.trace.x(:,cut_index),problem),truth);
    assert(isequaln(limited.factor_recovery,expected), ...
        'R4A:EndpointRecovery','Recovery used the returned terminal factors.');
    checked=checked+1;
end

% A tiny real budget excludes even initialization. There must be no invented
% recovery result based on the terminal validation performed after timing.
opts.max_time=realmin;
r=r4a_run_block(problem,U0,opts,r4a_method_spec('AHALS'));
r=r4a_attach_factor_recovery(r,truth,opts.max_time);
assert(~r.budget_endpoint.valid && isnan(r.factor_recovery.direction_error) && ...
    isnan(r.factor_recovery.weight_error), ...
    'R4A:EndpointMissing','An over-budget initialization was reported as a quality endpoint.');
report=struct('passed',true,'block_runs',checked,'budget_replays',checked, ...
    'no_in_budget_point_checked',true,'worst_direct_fit_error',worst_fit_error, ...
    'external_adapters_executed',false);
fprintf('In-budget quality endpoint checks passed: %d block runs and budget replays.\n',checked);
end
