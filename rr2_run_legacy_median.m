function [outdir,plots] = rr2_run_legacy_median(instance_dir,selected_methods,outdir,options)
%RR2_RUN_LEGACY_MEDIAN Reuse one archived Y and its saved starts, then rerun.
% [outdir,plots]=rr2_run_legacy_median(instance_dir,chosen,outdir,options)
% Inputs: Y.mat, X_true.mat, initialset.mat. No new tensor/start is generated.
% This independent diagnostic does not require or manufacture a stage-1 run.
% Defaults: every saved start, KKT<=1e-6, 1000 outer iterations, 60 seconds,
% Original AHALS squared-update delta=0.1, inner_iters=500, xi=1e-30,
% unchecked Halpern steps. The original inner kernel is never rewritten.
% options.start_indices selects original saved starts before any solver runs.
% options.project_initials=true uniformly clips negative initial entries to
% zero; the raw and used starts and the changed-entry counts are all saved.
% options.variable_names maps fields Y, X_true, initialset to MAT variables.
% Unknown noise metadata remains unknown; a folder name is only a label.
% Root-level driver/loader hashes are included in this diagnostic's manifest.
% Existing stage-1/stage-2 source and resume checks are not modified.

if nargin<4, options=struct; end
assert(isstruct(options) && isscalar(options),'options must be a scalar struct.');
assert(nargin>=3 && ~isempty(outdir),'Supply a separate output directory.');
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'revision')); r4_setup();
allowed={'start_indices','project_initials','variable_names','max_iters','max_time', ...
    'inner_iters','inner_tolerance','stop_tolerance','xi','halpern_safeguard', ...
    'check_interval','seed','case_id','resume','noise_levels','noise_distribution', ...
    'collinearity','zero_fraction','selection_reason'};
keys=fieldnames(options);
assert(all(ismember(keys,allowed)), ...
    'Unknown legacy-median option: %s.',strjoin(setdiff(keys,allowed),', '));
assert(nargin>=2 && ~isempty(selected_methods), ...
    'Supply the methods you selected; this entry point never selects methods automatically.');
selected_methods=reshape(cellstr(string(selected_methods)),1,[]);
specs=r4_method_specs(selected_methods,'BF');
assert(~any([specs.legacy_alias]),'Use complete method IDs such as HFA-N-BF.');
% New execution/output names always include N, even for a historical alias.
selected_methods={specs.display_id};
specs=r4_method_specs(selected_methods,'BF');
assert(numel(unique({specs.trajectory_id}))==numel(specs), ...
    'Do not repeat equivalent HC configurations; select HC-N-BF once.');

cfg=rr2_config('legacy-paper','paper',1);
cfg.methods=selected_methods;
cfg.datasets=1;
cfg.store_trace_factors=true;
cfg.trace_objective=true;
copy_fields={'max_iters','max_time','inner_iters','inner_tolerance','stop_tolerance', ...
    'xi','halpern_safeguard','check_interval','seed','resume'};
for k=1:numel(copy_fields)
    name=copy_fields{k};
    if isfield(options,name), cfg.(name)=options.(name); end
end
cfg=r4_options(cfg);
assert(isfinite(cfg.max_time),'Use a finite common max_time for the median plots.');
assert(cfg.stop_tolerance>0,'This entry point uses a positive common KKT tolerance.');
assert(valid_integer(cfg.inner_iters,1) && valid_integer(cfg.check_interval,1), ...
    'inner_iters and check_interval must be positive integers.');
assert(isnumeric(cfg.inner_tolerance) && isreal(cfg.inner_tolerance) && ...
    isscalar(cfg.inner_tolerance) && isfinite(cfg.inner_tolerance) && ...
    cfg.inner_tolerance==0.1, ...
    'Keep inner_tolerance=0.1: the original AHALS kernel fixes its squared-update delta.');
assert(valid_integer(cfg.seed,0) && cfg.seed<=2^32-1,'seed must be an integer in [0,2^32-1].');
assert(valid_flag(cfg.resume),'resume must be scalar true or false.');
cfg.resume=logical(cfg.resume);
case_id=201;
if isfield(options,'case_id'), case_id=options.case_id; end
assert(valid_integer(case_id,1),'case_id must be a positive integer.');
cfg.kkt_target=cfg.stop_tolerance;
cfg=rr2_resolve_methods(cfg);
loader_options=struct;
for name={'start_indices','project_initials','variable_names'}
    if isfield(options,name{1}), loader_options.(name{1})=options.(name{1}); end
end
data=rr2_load_legacy_instance(instance_dir,loader_options);
cfg.starts=numel(data.initialset);
problem=r4_problem(data.Y,data.rank,cfg.xi);
[~,instance_label]=fileparts(data.source.instance_dir);
noise_levels=[NaN,NaN]; noise_distribution='unknown_legacy';
collinearity=NaN; zero_fraction=NaN;
if isfield(options,'noise_levels'), noise_levels=options.noise_levels; end
assert(isnumeric(noise_levels) && isreal(noise_levels) && numel(noise_levels)==2 && ...
    (all(isnan(noise_levels(:))) || all(isfinite(noise_levels(:)) & noise_levels(:)>=0)), ...
    'noise_levels must be two known nonnegative values, or [NaN,NaN] for unknown.');
noise_levels=reshape(noise_levels,1,[]);
if isfield(options,'noise_distribution'), noise_distribution=char(string(options.noise_distribution)); end
if isfield(options,'collinearity'), collinearity=options.collinearity; end
if isfield(options,'zero_fraction'), zero_fraction=options.zero_fraction; end
assert(valid_fraction_or_unknown(collinearity) && valid_fraction_or_unknown(zero_fraction), ...
    'collinearity and zero_fraction must be scalar values in [0,1], or NaN.');
spec=struct('id',case_id,'name',instance_label,'kind','legacy_import', ...
    'dims',data.dims,'rank',data.rank,'collinearity',collinearity, ...
    'zero_fraction',zero_fraction,'noise_levels',noise_levels, ...
    'noise_distribution',noise_distribution);
cfg.cases=spec;
cfg.suite='legacy_instance_median'; cfg.rr2_suite=cfg.suite;
cfg.rr2_family='legacy_median_diagnostic';
cfg.rr2_stopping_policy='common_kkt_each_outer_iterate_with_shared_budgets';
cfg.rr2_note='Archived observations/starts; current algorithms and genuine new metric histories.';
cfg.rr2_source=data.source;
cfg.rr2_source_start_indices=data.source_start_indices;
cfg.rr2_project_initials=true;
if isfield(options,'project_initials'), cfg.rr2_project_initials=logical(options.project_initials); end
cfg.rr2_initialization_audit=data.initialization_audit;
cfg.rr2_driver_sha256=rr2_file_sha256([mfilename('fullpath'),'.m']);
cfg.rr2_loader_sha256=rr2_file_sha256(fullfile(root,'rr2_load_legacy_instance.m'));
cfg.selection_reason='Author-supplied method list for an archived-instance diagnostic.';
if isfield(options,'selection_reason'), cfg.selection_reason=char(string(options.selection_reason)); end
assert(isrow(cfg.selection_reason) && ~isempty(strtrim(cfg.selection_reason)), ...
    'selection_reason must be nonempty text.');
outdir=canonical_path(outdir);
assert(~strcmpi(outdir,data.source.instance_dir), ...
    'Use a new output directory, not the archived input directory.');
cfg.output_dir=outdir;
r4_dependencies(cfg.methods,true,cfg.history);
source_signature=r4_source_signature(root);
signature=rmfield(cfg,{'output_dir','resume'});

clean=r4_reconstruct(data.Utrue,problem);
deviation=norm(data.Y(:)-clean(:)); clean_norm=norm(clean(:));
relative_deviation=NaN;
if clean_norm>0, relative_deviation=deviation/clean_norm; end
metadata=struct('dataset_name',instance_label,'preprocessing','No data rescaling or clipping.', ...
    'objective_space','Original saved observation scale.', ...
    'noise_metadata_known',all(isfinite(noise_levels)), ...
    'truth_observation_deviation',deviation,'truth_tensor_norm',clean_norm, ...
    'relative_truth_observation_deviation',relative_deviation, ...
    'source',data.source,'available_starts',data.available_starts, ...
    'source_start_indices',data.source_start_indices, ...
    'initialization_audit',data.initialization_audit);
clear clean;
if metadata.noise_metadata_known && all(noise_levels==0)
    assert(deviation<=1e-12*max([norm(data.Y(:)),clean_norm,realmin]), ...
        'Declared noiseless data disagree with CP(X_true); check the supplied metadata.');
end
manifest_file=fullfile(outdir,'manifest.mat');
if isfile(manifest_file)
    old=load(manifest_file,'signature','source_signature');
    assert(cfg.resume && isfield(old,'signature') && isequaln(old.signature,signature), ...
        'Inputs, starts, methods or options differ; choose a new output directory.');
    assert(isfield(old,'source_signature') && strcmp(old.source_signature,source_signature), ...
        'Computational source differs; do not mix implementations in a result directory.');
else
    if isfolder(outdir)
        entries=dir(outdir); entries=entries(~ismember({entries.name},{'.','..'}));
        assert(isempty(entries),'An existing nonempty directory without this manifest cannot be reused.');
    else
        mkdir(outdir);
    end
    environment=struct('matlab',version,'computer',computer,'packages',ver, ...
        'lbfgsb',which('lbfgsb_wrapper'),'tensorlab',which('nlsb_gndl'),'created',datestr(now,30));
    policy=[ ...
        'One archived tensor, selected saved starts and explicitly selected methods; no stage-one run is fabricated. ', ...
        'The same feasible initial factors are passed to every method. Raw/used starts and source indices are retained. ', ...
        'All methods use the common online KKT tolerance and common budgets. ', ...
        'Accepted-factor logging is timed; offline recovery metrics are separately timed. ', ...
        'These diagnostic timings do not replace the full-method stage-one profile. ', ...
        'Unknown noise metadata is not declared noiseless. Budget-limited returns are not claimed converged.'];
    temporary=[manifest_file,'.partial.mat'];
    save(temporary,'cfg','signature','source_signature','environment','metadata','policy');
    movefile(temporary,manifest_file,'f');
end
for folder={'runs','instances'}
    if ~isfolder(fullfile(outdir,folder{1})), mkdir(fullfile(outdir,folder{1})); end
end
instance_file=fullfile(outdir,'instances',sprintf('c%02d_d001.mat',case_id));
if isfile(instance_file)
    saved=load(instance_file,'Y','Utrue','initialset','original_initialset','source_start_indices');
    assert(isfield(saved,'Y') && isfield(saved,'Utrue') && isfield(saved,'initialset') && ...
        isfield(saved,'original_initialset') && isfield(saved,'source_start_indices') && ...
        isequaln(saved.Y,data.Y) && isequaln(saved.Utrue,data.Utrue) && ...
        isequaln(saved.initialset,data.initialset) && ...
        isequaln(saved.original_initialset,data.original_initialset) && ...
        isequaln(saved.source_start_indices,data.source_start_indices), ...
        'Saved diagnostic inputs no longer agree with the archived source.');
    clear saved;
else
    Y=data.Y; Utrue=data.Utrue; initialset=data.initialset;
    original_initialset=data.original_initialset; source_start_indices=data.source_start_indices;
    temporary=[instance_file,'.partial.mat'];
    save(temporary,'Y','Utrue','initialset','original_initialset','source_start_indices','metadata','-v7.3');
    movefile(temporary,instance_file,'f');
    clear Y Utrue initialset original_initialset source_start_indices;
end
writetable(struct2table(data.initialization_audit),fullfile(outdir,'initialization_audit.csv'));
fprintf('Legacy instance: %s; size [%s], rank %d, %d/%d saved starts.\n', ...
    instance_label,num2str(data.dims),data.rank,cfg.starts,data.available_starts);
fprintf('Projected negative entries across selected starts: %d. Y is unchanged.\n', ...
    sum([data.initialization_audit.negative_entries]));
fprintf('All methods: KKT <= %.0e, max_iters=%d, max_time=%g s; Halpern check=%d.\n', ...
    cfg.stop_tolerance,cfg.max_iters,cfg.max_time,cfg.halpern_safeguard);
original_rng=rng; rng_guard=onCleanup(@()rng(original_rng)); %#ok<NASGU>
for j=1:cfg.starts
    U0=data.initialset{j};
    id=sprintf('c%02d_d001_i%03d',case_id,j);
    order_seed=mod(double(cfg.seed)+700000+1000*double(case_id)+j,2^32);
    rng(order_seed,'twister'); order=randperm(numel(cfg.methods));
    for m=order
        method=cfg.methods{m}; method_spec=cfg.method_specs(m);
        filename=fullfile(outdir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
        if isfile(filename)
            saved=load(filename,'result');
            assert(isfield(saved,'result'),'Missing result in %s.',filename);
            prior=saved.result;
            assert(strcmp(prior.problem_id,id) && strcmp(prior.method,method) && ...
                prior.dataset==1 && prior.start==j && ...
                isequaln(prior.U0,U0) && prior.source_start_index==data.source_start_indices(j), ...
                'Existing result identity or initialization differs: %s.',filename);
            rr2_result_method(prior,cfg);
            clear prior saved;
            continue;
        end
        fprintf('%s (saved start %d) | %s\n',id,data.source_start_indices(j),method);
        method_cfg=cfg;
        if method_spec.is_halpern, method_cfg.history=method_spec.history; end
        switch method_spec.family
            case 'L-BFGS-B', result=r4_run_lbfgsb(problem,U0,method_cfg);
            case 'GN', result=r4_run_tensorlab_gn(problem,U0,method_cfg);
            otherwise, result=r4_run_block(problem,U0,method_cfg,method);
        end
        result.problem_id=id; result.method=method; result.class_id=case_id;
        result.dataset=1; result.start=j; result.U0=U0;
        result.init_seed=NaN; result.data_seed=NaN;
        result.source_start_index=data.source_start_indices(j);
        result.initialization_audit=data.initialization_audit(j);
        result.spec=spec; result.xi=cfg.xi;
        result.method_spec=method_spec;
        result.method_family=method_spec.family;
        result.method_history=method_spec.history;
        result.method_modification=method_spec.modification;
        result.gamma_rule=method_spec.gamma_rule;
        result.method_trajectory_id=method_spec.trajectory_id;
        result.method_canonical_id=method_spec.canonical_id;
        result.factor_recovery=r4_factor_error(result.factors,data.Utrue);
        result.experiment_role='legacy_instance_median_diagnostic';
        result=rr2_trace_metrics(result,problem,data.Utrue);
        % Metrics now describe the real snapshots; do not save a redundant
        % full factor-history copy left by the block solver's diagnostics.
        if isfield(result,'diagnostic_trace') && isfield(result.diagnostic_trace,'x')
            result.diagnostic_trace=rmfield(result.diagnostic_trace,'x');
        end
        temporary=[filename,'.partial.mat'];
        save(temporary,'result','-v7.3'); movefile(temporary,filename,'f');
        clear result;
    end
end
rr2_export_absolute(outdir,fullfile(outdir,'absolute_quality_by_run.csv'));
plots=rr2_plot_accuracy(outdir,1,cfg.methods);
fprintf('Archived-instance median plots: %s\n',plots.directory);
end

function yes=valid_integer(value,minimum)
yes=isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value) && ...
    value>=minimum && value==fix(value);
end

function yes=valid_flag(value)
yes=(islogical(value) || isnumeric(value)) && isreal(value) && isscalar(value) && ...
    isfinite(value) && any(value==[0,1]);
end

function yes=valid_fraction_or_unknown(value)
yes=isnumeric(value) && isreal(value) && isscalar(value) && ...
    (isnan(value) || (isfinite(value) && value>=0 && value<=1));
end

function path=canonical_path(path)
if isstring(path), assert(isscalar(path)); path=char(path); end
assert(ischar(path) && isrow(path) && ~isempty(path),'Supply a scalar directory path.');
entry=java.io.File(path); path=char(entry.getCanonicalPath());
end
