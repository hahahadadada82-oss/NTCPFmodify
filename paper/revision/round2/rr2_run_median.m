function outdirs = rr2_run_median(main_dirs,selected_methods,output_root,options)
%RR2_RUN_MEDIAN Stage two: author-selected methods, fixed tensor, all starts.
% outdirs=rr2_run_median(main_dirs(1:6),chosen,median_root)
% Reruns ONLY dataset 1 using the exact saved Y and U0 from the main batch.
% Accepted factors are temporarily recorded, then evaluated offline for the
% original and new median metrics. This is a diagnostic-timing experiment;
% its times never replace the main 23-configuration performance profile.
% Default: inherit the parent KKT tolerance and budgets for every method.
% Explicit options.fixed_budget=true disables accuracy stopping for ALL
% selected methods in a separate, labelled diagnostic directory.
% Call rr2_plot_accuracy(outdirs{k},1,chosen) after completion.

if nargin<4, options=struct; end
assert(isstruct(options) && isscalar(options) && ...
    all(ismember(fieldnames(options),{'fixed_budget'})), ...
    'Only the explicit fixed_budget option is supported.');
fixed_budget=false;
if isfield(options,'fixed_budget'), fixed_budget=options.fixed_budget; end
assert(isscalar(fixed_budget) && ...
    (islogical(fixed_budget) || (isnumeric(fixed_budget) && any(fixed_budget==[0,1]))), ...
    'fixed_budget must be scalar true or false.');
fixed_budget=logical(fixed_budget);
root=r4_setup();
if ischar(main_dirs) || isstring(main_dirs), main_dirs=cellstr(main_dirs); end
selected_methods=cellstr(string(selected_methods(:))).';
assert(~isempty(selected_methods) && numel(unique(selected_methods))==numel(selected_methods), ...
    'Explicitly supply the distinct methods you chose after reviewing the tau plot.');
assert(~isempty(main_dirs),'Supply at least one main class directory.');
source_signature=r4_source_signature(root);
r4_dependencies(selected_methods,true);
outdirs=cell(size(main_dirs)); classes=[];
common_parent_methods={};

for c=1:numel(main_dirs)
    parent_dir=main_dirs{c}; parent_file=fullfile(parent_dir,'manifest.mat');
    parent=load(parent_file,'cfg','source_signature');
    completed=load(fullfile(parent_dir,'analysis_coverage.mat'),'coverage');
    assert(completed.coverage.formal_batch_complete, ...
        'Complete the main paired experiment before the selected-method diagnostic.');
    assert(strcmp(parent.source_signature,source_signature), ...
        'Core source differs from the parent experiment; do not mix implementations.');
    cfg=parent.cfg;
    assert(numel(cfg.cases)==1 && strcmp(cfg.rr2_family,'synthetic'), ...
        'Supply the classwise synthetic directories from rr2_run_synthetic.');
    assert(all(ismember(selected_methods,cfg.methods)), ...
        'Every selected method must have actually run in the parent experiment.');
    if c==1, common_parent_methods=cfg.methods;
    else
        assert(isequal(cfg.methods,common_parent_methods), ...
            'Parent classes do not have the same screening method list.');
    end
    spec=cfg.cases; class_id=spec.id;
    assert(~ismember(class_id,classes),'Repeated class directory.');
    classes(end+1)=class_id; %#ok<AGROW>
    parent_cfg=cfg;
    cfg.methods=selected_methods;
    cfg.method_specs=r4_method_specs(selected_methods,cfg.history);
    cfg.datasets=1;
    cfg.store_trace_factors=true;
    cfg.trace_objective=true;
    assert(strcmp(cfg.stopping_rule,'projected_kkt_relative_v1') && ...
        strcmp(cfg.gamma_rule,'previous_correction_budget_v1'), ...
        'Use a new KKT and N/E/R parent batch, not archived results.');
    cfg.rr2_median_fixed_budget=fixed_budget;
    cfg.rr2_stopping_policy='common_kkt_each_outer_iterate_with_shared_budgets';
    if fixed_budget
        cfg.stop_tolerance=0;
        cfg.rr2_stopping_policy='common_budgets_only_median_explicit';
    end
    cfg.rr2_family='median_diagnostic';
    cfg.rr2_suite='author_selected_median';
    cfg.suite='author_selected_median';
    cfg.rr2_parent_manifest_sha256=rr2_file_sha256(parent_file);
    cfg.rr2_median_driver_sha256=rr2_file_sha256([mfilename('fullpath'),'.m']);
    cfg.rr2_trace_metrics_sha256=rr2_file_sha256(fullfile(fileparts(mfilename('fullpath')),'rr2_trace_metrics.m'));
    cfg.output_dir=fullfile(output_root,sprintf('class_%02d',class_id));
    cfg.resume=true;
    outdir=cfg.output_dir; outdirs{c}=outdir;
    signature=rmfield(cfg,{'output_dir','resume'});
    if ~isfolder(outdir), mkdir(outdir); end
    if ~isfolder(fullfile(outdir,'runs')), mkdir(fullfile(outdir,'runs')); end
    if ~isfolder(fullfile(outdir,'instances')), mkdir(fullfile(outdir,'instances')); end
    manifest_file=fullfile(outdir,'manifest.mat');
    if isfile(manifest_file)
        prior=load(manifest_file,'signature','source_signature');
        assert(isequaln(prior.signature,signature) && strcmp(prior.source_signature,source_signature), ...
            'Median directory belongs to a different selection, configuration or implementation.');
    else
        environment=struct('matlab',version,'computer',computer,'packages',ver, ...
            'created',datestr(now,30));
        policy=[ ...
            'Fixed parent dataset 1 and every parent start; the author-selected subset is used unchanged. ', ...
            'Same Y/U0, objective, acceptance rules and parent time/iteration budgets. ', ...
            'By default the parent common per-outer-iterate KKT tolerance is retained. ', ...
            'Only explicit rr2_median_fixed_budget=true disables accuracy stopping for every selected method together. ', ...
            'Accepted-factor logging is enabled for this diagnostic; numerical stops remain explicit and histories are not extrapolated. ', ...
            'Offline metrics have separate timing; the complete main profile remains the speed-screening result.'];
        save(manifest_file,'cfg','parent_cfg','parent_dir','selected_methods','signature', ...
            'source_signature','environment','policy');
    end
    instance_name=sprintf('c%02d_d001.mat',class_id);
    instance_source=fullfile(parent_dir,'instances',instance_name);
    instance_copy=fullfile(outdir,'instances',instance_name);
    assert(isfile(instance_source),'Parent instance is missing.');
    if isfile(instance_copy)
        assert(strcmp(rr2_file_sha256(instance_source),rr2_file_sha256(instance_copy)), ...
            'Saved median tensor differs from the parent tensor.');
    else
        copyfile(instance_source,instance_copy);
    end
    data=load(instance_source,'Y','Utrue');
    assert(isfield(data,'Y') && isfield(data,'Utrue'),'Synthetic parent must retain Y and true factors.');
    problem=r4_problem(data.Y,spec.rank,cfg.xi);
    fprintf('Median class %d: dataset 1, %d starts, selected %s.\n', ...
        class_id,cfg.starts,strjoin(selected_methods,', '));

    for j=1:cfg.starts
        problem_id=sprintf('c%02d_d001_i%03d',class_id,j);
        % Method order is reproducible and independent of achieved quality.
        rng(cfg.seed+700000+1000*class_id+j,'twister');
        order=randperm(numel(selected_methods));
        shared_U0={};
        for m=order
            method=selected_methods{m};
            filename=[problem_id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat'];
            parent_result_file=fullfile(parent_dir,'runs',filename);
            parent_run=load(parent_result_file,'result'); base=parent_run.result;
            assert(strcmp(base.problem_id,problem_id) && strcmp(base.method,method) && ...
                base.dataset==1 && base.start==j,'Parent result identity mismatch.');
            if isempty(shared_U0), shared_U0=base.U0;
            else, assert(isequaln(shared_U0,base.U0),'Selected methods had different parent initializations.'); end
            output_file=fullfile(outdir,'runs',filename);
            if isfile(output_file), continue; end
            [method_spec,~]=rr2_result_method(base,parent_cfg);
            method_cfg=cfg;
            if method_spec.is_halpern, method_cfg.history=method_spec.history; end
            switch method_spec.family
                case 'L-BFGS-B'
                    result=r4_run_lbfgsb(problem,base.U0,method_cfg);
                case 'GN'
                    result=r4_run_tensorlab_gn(problem,base.U0,method_cfg);
                otherwise
                    result=r4_run_block(problem,base.U0,method_cfg,method);
            end
            result.problem_id=problem_id; result.method=method;
            result.class_id=class_id; result.dataset=1; result.start=j;
            result.U0=base.U0; result.init_seed=base.init_seed; result.data_seed=base.data_seed;
            result.spec=base.spec; result.xi=base.xi;
            result.method_spec=method_spec;
            result.method_family=method_spec.family;
            result.method_history=method_spec.history;
            result.method_modification=method_spec.modification;
            result.gamma_rule=method_spec.gamma_rule;
            result.method_trajectory_id=method_spec.trajectory_id;
            result.method_canonical_id=method_spec.canonical_id;
            result.factor_recovery=r4_factor_error(result.factors,data.Utrue);
            result.parent_result_sha256=rr2_file_sha256(parent_result_file);
            result.parent_runtime=base.runtime;
            result.experiment_role='selected_method_median_diagnostic';
            result=rr2_trace_metrics(result,problem,data.Utrue);
            temporary=[output_file,'.partial.mat'];
            r4_save_result(temporary,result);
            movefile(temporary,output_file,'f');
            clear result
        end
    end
    rr2_export_absolute(outdir,fullfile(outdir,'absolute_quality_by_run.csv'));
end
end
