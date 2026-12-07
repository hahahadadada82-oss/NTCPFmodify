function report = r4u_run_guard_ablation(settings,root,plan)
%R4U_RUN_GUARD_ABLATION Fresh paired off/on runs without reusing old results.
% Existing screen files supply only the exact tensors and initial factors.
% The new ablation freezes its plan, input manifests and numerical/workflow
% signatures. Analysis never launches a solver; resume preserves the normal
% driver checks and skips completed solver files with matching provenance.
if nargin<2 || isempty(root), root=fileparts(mfilename('fullpath')); end
if nargin<3 || isempty(plan), plan=r4u_guard_ablation_plan(settings,root); end
assert(isstruct(plan) && isscalar(plan) && ...
    strcmp(plan.schema,'reference_dominating_guard_ablation_v1') && ...
    strcmp(plan.stage,'safeguard_ablation'),'R4U:GuardAblationPlan', ...
    'Supply a plan from r4u_guard_ablation_plan.');
action=lower(char(value(settings,'action','new')));
assert(any(strcmp(action,{'new','resume','analyze','plan'})), ...
    'R4U:GuardAblationAction','Use new, resume, analyze or plan for this ablation.');
print_plan(plan);
report=struct('plan',plan,'directory',plan.stage_directory, ...
    'completed_jobs',0,'analyzed_comparisons',0,'summary',table(), ...
    'by_run',table(),'solver_called',false);
if strcmp(action,'plan'), return; end
filename=fullfile(plan.stage_directory,'ablation_manifest.mat');
saved=[];
if isfile(filename)
    saved=load(filename);
    assert(isfield(saved,'plan') && isfield(saved.plan,'identity') && ...
        isequaln(saved.plan.identity,plan.identity),'R4U:GuardAblationChanged', ...
        ['This ablation name already freezes another subset, method list, input source, ', ...
         'budget, check interval or decrease fraction. Keep those settings to resume, ', ...
         'or use a new study_ablation_name for the chosen theta and sample size.']);
    if strcmp(action,'new')
        error('R4U:GuardAblationExists', ...
            'This matching ablation already exists. Set action=''resume'' or ''analyze'': %s',filename);
    end
    required={'inputs','numerical_source_signature','workflow_signature','states'};
    assert(all(isfield(saved,required)),'R4U:GuardAblationManifest', ...
        'The saved ablation manifest is incomplete; do not adopt or overwrite it: %s',filename);
elseif ~strcmp(action,'new')
    error('R4U:GuardAblationMissingManifest', ...
        'No ablation manifest exists. Use action=''new'' for the new name: %s',filename);
elseif exist(plan.stage_directory,'file')~=0
    assert(isfolder(plan.stage_directory) && folder_empty(plan.stage_directory), ...
        'R4U:GuardAblationDirectory', ...
        'The destination is not an empty new directory; choose a new study_ablation_name: %s',plan.stage_directory);
end

% Validate every requested input before creating output directories or
% executing any solver. Missing originals must never generate replacement
% tensors or seeds. The unchanged driver additionally checks actual values.
inputs=inspect_inputs(plan);
if ~isempty(saved)
    assert(isequaln(saved.inputs,inputs),'R4U:GuardAblationInputsChanged', ...
        'An original input manifest changed. Keep the recorded input bank or use a new ablation name.');
end
if ~strcmp(action,'analyze')
    numerical_source_signature=r4a_source_signature(root);
    workflow_signature=workflow_identity(root);
    if ~isempty(saved)
        assert(strcmp(saved.numerical_source_signature,numerical_source_signature), ...
            'R4U:GuardAblationSourceChanged', ...
            'Numerical sources changed after this ablation began. Use a new study_ablation_name.');
        assert(isequaln(saved.workflow_signature,workflow_signature), ...
            'R4U:GuardAblationWorkflowChanged', ...
            'Ablation planner/executor/driver changed. Use a new study_ablation_name.');
        states=saved.states;
    else
        states=repmat(struct('key','','status','pending','finished','','error',''),numel(plan.jobs),1);
        for k=1:numel(states), states(k).key=plan.jobs(k).key; end
        if ~isfolder(plan.stage_directory), mkdir(plan.stage_directory); end
        persist_manifest(filename,plan,inputs,numerical_source_signature,workflow_signature,states);
    end
    assert(numel(states)==numel(plan.jobs) && ...
        isequal({states.key},{plan.jobs.key}),'R4U:GuardAblationManifest', ...
        'The saved job state does not match the frozen ablation plan.');
    for k=1:numel(plan.jobs)
        job=plan.jobs(k);
        fprintf('\n[guard ablation] Job %d/%d: %s\n%s\n',k,numel(plan.jobs),job.key,job.cfg.output_dir);
        states(k).status='running'; states(k).error='';
        persist_manifest(filename,plan,inputs,numerical_source_signature,workflow_signature,states);
        try
            % cfg.resume=true retains the driver's per-result resume checks.
            r4u_run_class1(job.cfg);
            report.solver_called=true;
            verify_results(job,numerical_source_signature);
            states(k).status='complete'; states(k).finished=datestr(now,30);
            report.completed_jobs=report.completed_jobs+1;
            persist_manifest(filename,plan,inputs,numerical_source_signature,workflow_signature,states);
        catch exception
            states(k).status='failed'; states(k).error=[exception.identifier,': ',exception.message];
            persist_manifest(filename,plan,inputs,numerical_source_signature,workflow_signature,states);
            rethrow(exception);
        end
    end
else
    numerical_source_signature=saved.numerical_source_signature;
    states=saved.states;
end

% Refresh explicitly requested analyses; ordinary solves already analyze
% their completed files in r4u_run_class1. A partial analysis uses only
% completed paired data and labels its actual and planned coverage.
ready=false(1,numel(plan.jobs));
for k=1:numel(plan.jobs)
    job=plan.jobs(k);
    ready(k)=verify_results(job,numerical_source_signature);
    if ready(k) && strcmp(action,'analyze'), r4a_analyze(job.cfg.output_dir); end
end
summary=table(); by_run=table(); comparison_directories={};
for k=1:numel(plan.jobs)
    job=plan.jobs(k);
    if ~job.cfg.halpern_safeguard, continue; end
    off=find([plan.jobs.case_id]==job.case_id & strcmp({plan.jobs.mode},'off'),1);
    if ~ready(k) || isempty(off) || ~ready(off) || ...
            ~has_shared_saved_pair(job.cfg,plan.jobs(off).cfg)
        fprintf('[guard ablation] Comparison pending: %s (no complete common-method input pair yet).\n',job.key);
        continue;
    end
    destination=fullfile(plan.stage_directory,job.case_tag,'comparisons', ...
        sprintf('q%03d',job.cfg.check_interval));
    paired=r4a_compare_guarded(job.cfg.output_dir,job.off_dir,destination);
    current=label_summary(paired,job);
    if isempty(summary), summary=current; else, summary=[summary;current]; end %#ok<AGROW>
    current=label_pairs(paired.pairs,job);
    if isempty(by_run), by_run=current; else, by_run=[by_run;current]; end %#ok<AGROW>
    comparison_directories{end+1}=destination; %#ok<AGROW>
    report.analyzed_comparisons=report.analyzed_comparisons+1;
end
if isempty(summary)
    summary=table(strings(0,1),strings(0,1),'VariableNames',{'case_tag','method'});
end
if isempty(by_run)
    by_run=table(strings(0,1),strings(0,1),'VariableNames',{'case_tag','method'});
end
writetable(summary,fullfile(plan.stage_directory,'guard_ablation_summary.csv'));
writetable(by_run,fullfile(plan.stage_directory,'guard_ablation_by_run.csv'));
report.summary=summary; report.by_run=by_run; report.states=states;
report.comparison_directories=comparison_directories;
report.time_policy='Paired on/off time ratios use jointly KKT-successful pairs; all success/failure counts remain explicit.';
report.quality_policy='All finite last-in-budget endpoints enter paired fit/recovery comparisons, including KKT failures.';
save(fullfile(plan.stage_directory,'guard_ablation_analysis.mat'),'report','-v7');
fprintf('[guard ablation] %d comparisons; summary: %s\n', ...
    report.analyzed_comparisons,fullfile(plan.stage_directory,'guard_ablation_summary.csv'));
end

function inputs=inspect_inputs(plan)
inputs=repmat(struct('case_id',0,'directory','','manifest_sha256',''),numel(plan.case_ids),1);
for k=1:numel(plan.case_ids)
    id=plan.case_ids(k); index=find([plan.jobs.case_id]==id,1);
    cfg=plan.jobs(index).cfg; directory=cfg.source_class_dir;
    file=fullfile(directory,'manifest.mat');
    assert(isfile(file),'R4U:GuardAblationSource', ...
        'Missing original screen manifest for C%02d: %s. Complete or select the correct original input bank.',id,file);
    loaded=load(file,'cfg');
    assert(isfield(loaded,'cfg') && isstruct(loaded.cfg) && isscalar(loaded.cfg) && ...
        isfield(loaded.cfg,'cases') && isscalar(loaded.cfg.cases), ...
        'R4U:GuardAblationSource','Invalid original screen configuration: %s',file);
    old=loaded.cfg;
    for name={'dims','rank','kind','collinearity','zero_fraction','noise_levels','noise_distribution'}
        field=name{1};
        assert(isfield(old.cases,field) && isequaln(old.cases.(field),cfg.cases.(field)), ...
            'R4U:GuardAblationInputMismatch','Original C%02d %s differs from the requested data: %s',id,field,directory);
    end
    assert(strcmp(r4_collinearity_mode(old.cases),r4_collinearity_mode(cfg.cases)), ...
        'R4U:GuardAblationInputMismatch','Original column-collinearity definition differs: %s',directory);
    for name={'seed','xi','normalize_data'}
        field=name{1};
        assert(isfield(old,field) && isequaln(old.(field),cfg.(field)), ...
            'R4U:GuardAblationInputMismatch','Original C%02d %s differs: %s',id,field,directory);
    end
    assert(isfield(old,'datasets') && isfield(old,'starts') && ...
        old.datasets>=cfg.datasets && old.starts>=cfg.starts, ...
        'R4U:GuardAblationInputPairs','Original C%02d has fewer instances or starts than requested.',id);
    for d=1:cfg.datasets
        instance=fullfile(directory,'instances',sprintf('c%02d_d%03d.mat',cfg.cases.id,d));
        assert(isfile(instance),'R4U:GuardAblationMissingInstance', ...
            'Missing original instance %d for C%02d: %s. No substitute tensor will be generated.',d,id,instance);
        for j=1:cfg.starts
            pair=sprintf('c%02d_d%03d_i%03d',cfg.cases.id,d,j);
            files=dir(fullfile(directory,'runs',[pair,'_*.mat']));
            files=files(~contains({files.name},'.partial.'));
            assert(~isempty(files),'R4U:GuardAblationMissingInitial', ...
                ['No completed original result supplies the saved U0 for C%02d/%s. ', ...
                 'Complete that original pair; no replacement seed will be used.'],id,pair);
        end
    end
    inputs(k)=struct('case_id',id,'directory',directory,'manifest_sha256',rr2_file_sha256(file));
end
end

function signature=workflow_identity(root)
names={'r4u_guard_ablation_plan.m','r4u_run_guard_ablation.m','r4u_run_class1.m'};
signature=struct('schema','guard_ablation_workflow_v1','files',{names},'sha256',{{}});
signature.sha256=cellfun(@(name)rr2_file_sha256(fullfile(root,name)),names,'UniformOutput',false);
end

function persist_manifest(filename,plan,inputs,numerical_source_signature,workflow_signature,states)
temporary=[tempname(fileparts(filename)),'.mat'];
cleanup=onCleanup(@()remove_if_exists(temporary)); %#ok<NASGU>
save(temporary,'plan','inputs','numerical_source_signature','workflow_signature','states','-v7');
[ok,message]=movefile(temporary,filename,'f');
assert(ok,'R4U:GuardAblationSave','Could not save the ablation manifest: %s',message);
end

function ready=verify_results(job,expected_source)
cfg=job.cfg; ready=false; manifest=fullfile(cfg.output_dir,'manifest.mat');
files=dir(fullfile(cfg.output_dir,'runs','*.mat'));
files=files(~contains({files.name},'.partial.'));
if ~isfile(manifest)
    assert(isempty(files),'R4U:GuardAblationRunManifest', ...
        'Saved solver results lack their manifest: %s',cfg.output_dir);
    return;
end
saved=load(manifest,'cfg','signature','source_signature');
assert(isfield(saved,'cfg') && isfield(saved,'source_signature') && ...
    strcmp(saved.source_signature,expected_source), ...
    'R4U:GuardAblationRunSource','Ablation results do not use the frozen numerical source: %s',cfg.output_dir);
expected=rmfield(cfg,{'output_dir','resume'});
assert(isfield(saved,'signature') && isequaln(saved.signature,expected), ...
    'R4U:GuardAblationRunPolicy','Saved solver inputs or budgets differ from the frozen job: %s',cfg.output_dir);
assert(isfield(saved.cfg,'safeguard_decrease_fraction') && ...
    isequaln(saved.cfg.safeguard_decrease_fraction,cfg.safeguard_decrease_fraction) && ...
    saved.cfg.halpern_safeguard==cfg.halpern_safeguard && ...
    saved.cfg.check_interval==cfg.check_interval, ...
    'R4U:GuardAblationRunPolicy','Saved solver configuration differs from the ablation guard policy: %s',cfg.output_dir);
for k=1:numel(files)
    path=fullfile(files(k).folder,files(k).name); loaded=load(path,'result');
    assert(isfield(loaded,'result') && isstruct(loaded.result) && isscalar(loaded.result), ...
        'R4U:GuardAblationRunData','Invalid saved solver result: %s',path);
    result=loaded.result;
    assert(isfield(result,'method') && any(strcmp(cfg.methods,result.method)) && ...
        isfield(result,'dataset') && isfield(result,'start') && ...
        ismember(result.dataset,1:cfg.datasets) && ismember(result.start,1:cfg.starts), ...
        'R4U:GuardAblationRunData','Saved method or input pair is outside the frozen ablation: %s',path);
    assert(isfield(result,'halpern_safeguard') && ...
        result.halpern_safeguard==cfg.halpern_safeguard, ...
        'R4U:GuardAblationRunPolicy','Saved guard enable flag differs from the configuration: %s',path);
    recorded=false;
    if isfield(result,'safeguard_decrease_fraction')
        assert(isequaln(result.safeguard_decrease_fraction,cfg.safeguard_decrease_fraction), ...
            'R4U:GuardAblationRunFraction','Saved top-level decrease fraction differs: %s',path);
        recorded=true;
    end
    if isfield(result,'details') && isstruct(result.details) && ...
            isfield(result.details,'safeguard_decrease_fraction')
        assert(isequaln(result.details.safeguard_decrease_fraction,cfg.safeguard_decrease_fraction), ...
            'R4U:GuardAblationRunFraction','Saved core decrease fraction differs: %s',path);
        recorded=true;
    end
    assert(recorded,'R4U:GuardAblationRunFraction', ...
        'Result lacks decrease-fraction metadata; do not relabel results under another theta: %s',path);
end
for d=1:cfg.datasets
    for j=1:cfg.starts
        id=sprintf('c%02d_d%03d_i%03d',cfg.cases.id,d,j);
        complete=true;
        for k=1:numel(cfg.methods)
            file=[id,'_',regexprep(cfg.methods{k},'[^a-zA-Z0-9]','_'),'.mat'];
            complete=complete && isfile(fullfile(cfg.output_dir,'runs',file));
        end
        if complete, ready=true; return; end
    end
end
end

function yes=has_shared_saved_pair(on,off)
yes=false;
for d=1:on.datasets
    for j=1:on.starts
        id=sprintf('c%02d_d%03d_i%03d',on.cases.id,d,j);
        for k=1:numel(on.methods)
            file=[id,'_',regexprep(on.methods{k},'[^a-zA-Z0-9]','_'),'.mat'];
            if isfile(fullfile(on.output_dir,'runs',file)) && ...
                    isfile(fullfile(off.output_dir,'runs',file))
                yes=true; return;
            end
        end
    end
end
end

function tab=label_summary(paired,job)
tab=paired.summary; n=height(tab); cfg=job.cfg;
tab.method=string(tab.method);
tab.case_id=repmat(job.case_id,n,1); tab.case_tag=repmat(string(job.case_tag),n,1);
tab.check_interval=repmat(cfg.check_interval,n,1);
tab.safeguard_decrease_fraction=repmat(cfg.safeguard_decrease_fraction,n,1);
tab.planned_pairs=repmat(cfg.datasets*cfg.starts,n,1);
tab.complete_pair_coverage=tab.pairs==tab.planned_pairs;
tab.on_success_fraction=tab.on_success./tab.pairs;
tab.off_success_fraction=tab.off_success./tab.pairs;
tab.on_directory=repmat(string(cfg.output_dir),n,1);
tab.off_directory=repmat(string(job.off_dir),n,1);
fields={'on_completed_checks','on_rejected_checks','on_rejection_fraction', ...
    'on_zero_rejection_checked_fraction','on_safeguard_time_fraction_median', ...
    'on_counter_valid_runs','on_reference_failures','on_guard_runs','on_f_data_median', ...
    'off_f_data_median','on_factor_direction_error_median','off_factor_direction_error_median', ...
    'on_factor_weight_error_median','off_factor_weight_error_median'};
for k=1:numel(fields), tab.(fields{k})=NaN(n,1); end
guard_file=fullfile(cfg.output_dir,'safeguard_summary.csv');
assert(isfile(guard_file),'R4U:GuardAblationGuardSummary','Missing fresh safeguard summary: %s',guard_file);
guard=readtable(guard_file,'TextType','string');
source_fields={'completed_checks','rejected_checks','pooled_rejection_fraction', ...
    'zero_rejection_checked_fraction','safeguard_time_fraction_median', ...
    'counter_valid_runs','known_reference_failures','runs'};
for k=1:n
    index=find(strcmp(string(guard.method),string(tab.method(k))),1);
    assert(~isempty(index),'R4U:GuardAblationGuardSummary','Missing guard counters for %s.',char(tab.method(k)));
    assert(guard.check_interval(index)==cfg.check_interval,'R4U:GuardAblationGuardSummary', ...
        'Guard-summary interval differs from the frozen job.');
    for j=1:numel(source_fields)
        if ismember(source_fields{j},guard.Properties.VariableNames)
            tab.(fields{j})(k)=guard.(source_fields{j})(index);
        end
    end
    part=paired.pairs(strcmp(string(paired.pairs.method),string(tab.method(k))),:);
    tab.on_f_data_median(k)=finite_median(part.on_f_data);
    tab.off_f_data_median(k)=finite_median(part.off_f_data);
    tab.on_factor_direction_error_median(k)=finite_median(part.on_factor_direction_error);
    tab.off_factor_direction_error_median(k)=finite_median(part.off_factor_direction_error);
    tab.on_factor_weight_error_median(k)=finite_median(part.on_factor_weight_error);
    tab.off_factor_weight_error_median(k)=finite_median(part.off_factor_weight_error);
end
end

function tab=label_pairs(tab,job)
n=height(tab); tab.case_id=repmat(job.case_id,n,1);
tab.case_tag=repmat(string(job.case_tag),n,1);
tab.check_interval=repmat(job.cfg.check_interval,n,1);
tab.safeguard_decrease_fraction=repmat(job.cfg.safeguard_decrease_fraction,n,1);
end

function value=finite_median(x)
x=x(isfinite(x)); value=NaN;
if ~isempty(x), value=median(x); end
end

function print_plan(plan)
fprintf('\nReference-decrease safeguard ablation: %s\n',plan.ablation_name);
fprintf(['Acceptance: F(checkpoint)-F(candidate) >= theta*[F(checkpoint)-F(reference)], ', ...
    'theta=%.12g. KKT is checked at every actual iterate.\n'],plan.safeguard_decrease_fraction);
fprintf('Original screen inputs only; ALL solver results are computed with the new source.\n');
fprintf('Only selected AHALS-Halpern methods are included; standalone controls remain in the original study.\n');
fprintf('%d jobs; %d planned solver runs; %.2f nominal cap-hours (not a runtime prediction).\n', ...
    numel(plan.jobs),plan.planned_solver_runs,plan.nominal_cap_hours);
for k=1:numel(plan.jobs)
    job=plan.jobs(k); cfg=job.cfg;
    fprintf('  %s | %dx%d pairs | %d methods | guard=%d q=%d theta=%.12g\n', ...
        job.key,cfg.datasets,cfg.starts,numel(cfg.methods),cfg.halpern_safeguard, ...
        cfg.check_interval,cfg.safeguard_decrease_fraction);
    fprintf('    Methods: %s\n    Output: %s\n',strjoin(cfg.methods,', '),cfg.output_dir);
end
end

function yes=folder_empty(directory)
entries=dir(directory); names={entries.name};
yes=all(ismember(names,{'.','..'}));
end

function remove_if_exists(file)
if isfile(file), delete(file); end
end

function result=value(s,name,fallback)
if isfield(s,name), result=s.(name); else, result=fallback; end
end
