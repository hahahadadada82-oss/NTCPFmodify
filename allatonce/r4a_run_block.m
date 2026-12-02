function result = r4a_run_block(problem,U0,opts,spec)
%R4A_RUN_BLOCK Unified result identity around the unchanged block adapter.
% AHALS-H applies H after each factor block, as in the existing manuscript.
% GN/L-BFGS-B-H remain whole-variable updates in their separate adapters.
% This wrapper changes metadata only; BCD_blkUpdt/HalpernBCD/herBCD and
% their timed computations, stopping tests and reference scans are intact.
if ~any(strcmp(spec.base_method,{'AHALS','HER'}))
    error('R4U:BlockBase','Use AHALS or HER in the block adapter.');
end
opts=r4_options(opts);
if ~isfield(opts,'inner_iters'), opts.inner_iters=500; end
if ~isfield(opts,'inner_tolerance'), opts.inner_tolerance=0.1; end
if ~isfield(opts,'check_interval'), opts.check_interval=5; end
if ~isfield(opts,'trace_objective'), opts.trace_objective=true; end
if ~isfield(opts,'halpern_safeguard'), opts.halpern_safeguard=false; end
validateattributes(opts.inner_iters,{'numeric'}, ...
    {'real','finite','scalar','integer','positive'},mfilename,'inner_iters');
assert(isequal(opts.inner_tolerance,0.1),'R4U:InnerTolerance', ...
    'The preserved AHALS inner kernel uses the norm-change ratio 0.1.');
if spec.is_halpern
    assert(strcmp(spec.base_method,'AHALS'),'R4U:BlockBase', ...
        'HER is an independent comparator, not an additional Halpern base.');
    legacy_id=spec.halpern_method;
else
    legacy_id=spec.base_method;
end
opts.history=spec.history;
result=r4_run_block(problem,U0,opts,legacy_id);
legacy_spec=result.method_spec;
native_mode=result.acceptance_mode;
guarded=result.halpern_safeguard;
reference='none'; mode='always';
if guarded, reference='exact_column_scan'; mode='periodic_window'; end
result.legacy_method=legacy_id;
result.native_acceptance_mode=native_mode;
result.method=spec.id; result.method_spec=spec;
result.base_method=spec.base_method; result.halpern_method=spec.halpern_method;
result.method_canonical_id=spec.id;
result.algorithm_scope='blockwise';
result.acceptance_mode=mode; result.window_reference=reference;
result.details.legacy_method=legacy_id;
result.details.legacy_method_spec=legacy_spec;
result.details.native_acceptance_mode=native_mode;
result.details.window_reference=reference;
result.details.algorithm_scope='blockwise';
result.details.operator_definition='Existing AHALS factor-block update, with the original cyclic organization.';
result.details.reference_policy='No Halpern checkpoint reference is active.';
if guarded
    result.details.reference_policy=[ ...
        'Preserve the original cyclic exact-column reference sweep at checkpoints. ', ...
        'No whole-variable projected-gradient certificate is substituted.'];
elseif strcmp(spec.base_method,'HER')
    result.details.reference_policy='Preserve the native HER restart using its regularized objective.';
end
% Keep the core's original details.acceptance_mode and all reference arrays.
% The normalized top-level labels let one analyzer combine both architectures.
result.work.halpern_calls=field_or(result.details,'coefficient_calls',0);
result.work.coefficient_fallbacks=field_or(result.details,'coefficient_fallbacks',0);
result.work.window_checks=0; result.work.window_rejections=0;
if guarded
    result.work.window_checks=field_or(result.details,'num_checks',0);
    result.work.window_rejections=field_or(result.details,'num_rollbacks',0);
end
if strcmp(spec.base_method,'HER')
    result.work.her_restart_checks=field_or(result.details,'num_restart_checks',0);
    result.work.her_restarts=field_or(result.details,'num_rollbacks',0);
end
% Whole-variable native-candidate reuse is not the same quantity as reused
% block MTTKRP products. Preserve the latter under its existing work field.
result.work.window_reference_reuses=NaN;
result.work.reference_certifications=NaN;
result.work.reference_pg_evaluations=0;
result.work.reference_backtracks=0;
result.work.reference_pg_fallbacks=0;
result.work.reference_native_certified=NaN;
result.work.native_iterations=result.details.returned_iteration;
result.work.native_recovery_entries=0;
result.work.recovery_checkpoints=0;
end

function value=field_or(container,field,fallback)
value=fallback;
if isfield(container,field), value=container.(field); end
end
