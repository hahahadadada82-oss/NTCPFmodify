function row = rr2_absolute_row(r,cfg,outdir)
%RR2_ABSOLUTE_ROW One saved run's original absolute-quality CSV fields.
% Shared by the profile analyzer and standalone exporter; no recomputation.
[method_spec,method_source,acceptance]=rr2_result_method(r,cfg);
row.problem=r.problem_id; row.method=r.method; row.class_id=r.class_id;
row.method_family=method_spec.family; row.method_history=method_spec.history;
row.method_modification=method_spec.modification; row.gamma_rule=method_spec.gamma_rule;
row.method_canonical_id=method_spec.canonical_id; row.method_metadata_source=method_source;
row.halpern_safeguard=acceptance.halpern_safeguard;
row.acceptance_mode=acceptance.acceptance_mode;
row.dataset=r.dataset; row.start=r.start; row.xi=r.xi;
row.f_data=r.metrics.fit; row.F_xi=r.metrics.objective;
row.absolute_residual=r.metrics.residual_norm;
row.relative_residual=r.metrics.relerr;
row.kkt_absolute=r.metrics.kkt_abs; row.kkt_relative=r.metrics.kkt_rel;
row.feasible=r.metrics.nonnegative; row.finite=r.metrics.finite;
row.runtime=r.runtime; row.validation_time=r.validation_time;
row.budget_overrun=max(0,r.runtime-cfg.max_time);
row.direction_error=NaN; row.weight_error=NaN; row.directions_defined=false;
if isfield(r,'factor_recovery')
    row.direction_error=r.factor_recovery.direction_error;
    row.weight_error=r.factor_recovery.weight_error;
    row.directions_defined=r.factor_recovery.no_zero_columns;
end
row.no_observation_noise=all(r.spec.noise_levels==0);
row.status=r.status; row.source_directory=outdir;
row.stopping_rule='legacy_unspecified'; row.stop_tolerance=NaN;
row.stopping_value=NaN; row.stopping_satisfied=false;
if isfield(r,'stopping')
    row.stopping_rule=r.stopping.rule; row.stop_tolerance=r.stopping.tolerance;
    if isfield(r.stopping,'relative_residual'), row.stopping_value=r.stopping.relative_residual;
    elseif isfield(r.stopping,'max_change'), row.stopping_value=r.stopping.max_change; end
    row.stopping_satisfied=r.stopping.satisfied;
end
end
