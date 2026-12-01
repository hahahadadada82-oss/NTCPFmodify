function quality = rr2_export_absolute(outdirs,filename)
%RR2_EXPORT_ABSOLUTE Export direct absolute diagnostics already saved by runs.
% No solver rerun, no data rescaling, no subtraction of a best-observed error.
if ischar(outdirs) || isstring(outdirs), outdirs=cellstr(outdirs); end
if nargin<2, filename=fullfile(outdirs{1},'absolute_quality_by_run.csv'); end
rows=struct([]); count=0;
for d=1:numel(outdirs)
    manifest=load(fullfile(outdirs{d},'manifest.mat'),'cfg'); cfg=manifest.cfg;
    files=dir(fullfile(outdirs{d},'runs','*.mat'));
    files=files(~contains({files.name},'.partial.'));
    for k=1:numel(files)
        saved=load(fullfile(files(k).folder,files(k).name),'result'); r=saved.result;
        [method_spec,method_source,acceptance]=rr2_result_method(r,cfg);
        count=count+1;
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
        row.status=r.status; row.source_directory=outdirs{d};
        row.stopping_rule='legacy_unspecified'; row.stop_tolerance=NaN;
        row.stopping_value=NaN; row.stopping_satisfied=false;
        if isfield(r,'stopping')
            row.stopping_rule=r.stopping.rule; row.stop_tolerance=r.stopping.tolerance;
            if isfield(r.stopping,'relative_residual'), row.stopping_value=r.stopping.relative_residual;
            elseif isfield(r.stopping,'max_change'), row.stopping_value=r.stopping.max_change; end
            row.stopping_satisfied=r.stopping.satisfied;
        end
        if count==1
            rows=row;
        else
            rows(count)=row; %#ok<AGROW>
        end
    end
end
assert(count>0,'No completed result MAT files found.');
quality=struct2table(rows);
writetable(quality,filename);
end
