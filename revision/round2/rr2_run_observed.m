function outdir = rr2_run_observed(input_file,rank_value,profile,outdir,options)
%RR2_RUN_OBSERVED Run all configured methods on a prepared third-order tensor.
% input_file must contain numeric Y and metadata fields dataset_name,
% preprocessing, objective_space. Optional labels support COIL classification.
% It does NOT invent neuronal Tucker compression or Enron tensor construction.
if nargin<3 || isempty(profile), profile='legacy-paper'; end
if nargin<4 || isempty(outdir), error('RR2:Output','Supply an explicit output directory.'); end
if nargin<5, options=struct; end
root=r4_setup();
cfg=rr2_config(profile,'paper',1);
cfg.datasets=1; cfg.starts=20; cfg.suite='observed'; cfg.output_dir=outdir;
cfg.rr2_family='observed';
cfg.input_file=char(input_file);
cfg.input_sha256=rr2_file_sha256(input_file);
cfg.observed_driver_sha256=rr2_file_sha256([mfilename('fullpath'),'.m']);
allowed={'methods','starts','seed','max_time','max_iters','inner_iters', ...
    'inner_tolerance','check_interval','history','halpern_safeguard','trace_objective', ...
    'gtol','ftol','xtol','stop_tolerance','profile_target','kkt_target', ...
    'gap_fraction','resume','case_id'};
keys=fieldnames(options);
assert(all(ismember(keys,allowed)),'Unknown observed-data option.');
case_id=101;
for k=1:numel(keys)
    if strcmp(keys{k},'case_id'), case_id=options.case_id;
    else, cfg.(keys{k})=options.(keys{k}); end
end
if isfield(options,'stop_tolerance') && ~isfield(options,'kkt_target') && cfg.stop_tolerance>0
    cfg.kkt_target=cfg.stop_tolerance;
end
cfg.rr2_stopping_policy='common_kkt_each_outer_iterate_with_shared_budgets';
if cfg.stop_tolerance==0, cfg.rr2_stopping_policy='common_budgets_only_explicit'; end
cfg=rr2_resolve_methods(cfg);
assert(isscalar(case_id) && isfinite(case_id) && case_id>=1 && case_id==floor(case_id));
S=load(input_file);
assert(isfield(S,'Y') && isfield(S,'metadata'), ...
    'Prepared file must contain Y and metadata; see the workflow.');
metadata=S.metadata;
assert(isstruct(metadata) && all(isfield(metadata, ...
    {'dataset_name','preprocessing','objective_space'})), ...
    'Describe dataset_name, preprocessing, and objective_space explicitly.');
Y=double(S.Y); labels=[];
if isfield(S,'labels'), labels=S.labels(:); end
clear S;
assert(ndims(Y)<=3,'Prepare the original third-order task explicitly.');
raw_norm=norm(Y(:)); data_scale=1;
if cfg.normalize_data, data_scale=max(raw_norm,realmin); Y=Y/data_scale; end
problem=r4_problem(Y,rank_value,cfg.xi);
dims=problem.dims;
assert(isempty(labels) || numel(labels)==dims(3),'Labels must match mode-3 rows.');
spec=struct('id',case_id,'name',char(metadata.dataset_name),'kind','observed', ...
    'dims',dims,'rank',rank_value,'collinearity',NaN,'zero_fraction',NaN, ...
    'noise_levels',[NaN,NaN],'noise_distribution','not_synthetic');
cfg.cases=spec;
r4_dependencies(cfg.methods,true,cfg.history);
source_signature=r4_source_signature(root);
signature=rmfield(cfg,{'output_dir','resume'});
if ~exist(outdir,'dir'), mkdir(outdir); end
if ~exist(fullfile(outdir,'runs'),'dir'), mkdir(fullfile(outdir,'runs')); end
manifestfile=fullfile(outdir,'manifest.mat');
if exist(manifestfile,'file')
    old=load(manifestfile,'signature','source_signature');
    assert(cfg.resume && isequaln(old.signature,signature), ...
        'Configuration or prepared data changed; choose a new output directory.');
    assert(strcmp(old.source_signature,source_signature), ...
        'Core MATLAB source changed; do not mix implementations.');
else
    environment=struct('matlab',version,'computer',computer,'packages',ver, ...
        'lbfgsb',which('lbfgsb_wrapper'),'tensorlab',which('nlsb_gndl'), ...
        'created',datestr(now,30));
    method_specs=cfg.method_specs;
    save(manifestfile,'cfg','signature','source_signature','environment','method_specs', ...
        'metadata','labels','data_scale','raw_norm');
end
for j=1:cfg.starts
    init_seed=cfg.seed+100000*case_id+j;
    rng(init_seed,'twister');
    U0=cell(1,3);
    for n=1:3, U0{n}=rand(dims(n),rank_value); end
    X0=r4_reconstruct(U0,problem);
    scale=(norm(Y(:))/max(norm(X0(:)),realmin))^(1/3);
    for n=1:3, U0{n}=scale*U0{n}; end
    clear X0;
    order=randperm(numel(cfg.methods));
    for k=order
        method=cfg.methods{k}; id=sprintf('c%02d_d001_i%03d',case_id,j);
        method_spec=cfg.method_specs(k);
        method_cfg=cfg;
        if method_spec.is_halpern, method_cfg.history=method_spec.history; end
        filename=fullfile(outdir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
        if cfg.resume && exist(filename,'file'), continue; end
        switch method_spec.family
            case 'L-BFGS-B', result=r4_run_lbfgsb(problem,U0,method_cfg);
            case 'GN', result=r4_run_tensorlab_gn(problem,U0,method_cfg);
            otherwise, result=r4_run_block(problem,U0,method_cfg,method_spec.id);
        end
        result.problem_id=id; result.method=method; result.class_id=case_id;
        result.method_family=method_spec.family;
        result.method_history=method_spec.history;
        result.method_modification=method_spec.modification;
        result.gamma_rule=method_spec.gamma_rule;
        result.method_trajectory_id=method_spec.trajectory_id;
        result.method_canonical_id=method_spec.canonical_id;
        result.method_spec=method_spec;
        result.dataset=1; result.start=j; result.init_seed=init_seed;
        result.data_seed=NaN; result.U0=U0; result.spec=spec; result.xi=cfg.xi;
        result.factor_recovery=struct('direction_error',NaN,'weight_error',NaN, ...
            'no_zero_columns',false);
        temporary=[filename,'.partial.mat'];
        r4_save_result(temporary,result); movefile(temporary,filename,'f');
        clear result
    end
end
r4_analyze(outdir);
rr2_export_absolute(outdir,fullfile(outdir,'absolute_quality_by_run.csv'));
end
