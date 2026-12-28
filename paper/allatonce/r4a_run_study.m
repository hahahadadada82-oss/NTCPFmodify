function report = r4a_run_study(settings,root,plan)
%R4A_RUN_STUDY Execute exactly one manually selected experiment stage.
% No automatic stage progression or winner selection. The full tensor is
% saved in the screen/rank25 bank once; derived runs retain checked links.
if nargin<2 || isempty(root), root=fileparts(fileparts(mfilename('fullpath'))); end
if nargin<3 || isempty(plan), plan=r4a_study_plan(settings,root); end
action=lower(char(setting(settings,'action','new')));
assert(any(strcmp(action,{'new','resume','analyze','plan','median'})), ...
    'R4A:StudyAction','Use new, resume, analyze or plan for a study stage.');
print_plan(plan);
report=struct('plan',plan,'outdirs',{{plan.jobs.cfg}},'completed_jobs',0);
report.outdirs=arrayfun(@(j)j.cfg.output_dir,plan.jobs,'UniformOutput',false);
if strcmp(action,'plan'), return; end
offline=strcmp(action,'analyze') || strcmp(plan.stage,'median') || strcmp(action,'median');
if ~offline
    freeze_protocol(plan);
    if ~isfolder(plan.stage_directory), mkdir(plan.stage_directory); end
end
state_file=fullfile(plan.stage_directory,'stage_manifest.mat');
all_plan=plan;
if isfile(state_file)
    saved=load(state_file,'states','plan');
    all_plan=merge_plans(saved.plan,plan);
end
states=repmat(struct('key','','status','pending','reused_results',0,'finished','','error',''),numel(all_plan.jobs),1);
for k=1:numel(states), states(k).key=all_plan.jobs(k).key; end
if isfile(state_file)
    for k=1:numel(states)
        match=find(strcmp({saved.states.key},states(k).key),1);
        if ~isempty(match), states(k)=saved.states(match); end
    end
end
for k=1:numel(plan.jobs)
    job=plan.jobs(k); cfg=job.cfg;
    state_index=find(strcmp({states.key},job.key),1);
    fprintf('\n[study %s] Job %d/%d: %s\n%s\n',plan.stage,k,numel(plan.jobs),job.key,cfg.output_dir);
    if strcmp(job.operation,'median') || strcmp(action,'median')
        assert(isfile(fullfile(job.source_dir,'manifest.mat')),'R4A:StudyMissingStage', ...
            'Run the selected source stage first: %s',job.source_dir);
        options=struct('axis',setting(settings,'median_axis','time'),'output_dir',cfg.output_dir);
        methods=cfg.methods;
        explicit=setting(settings,'study_median_methods',{});
        if ~isempty(explicit), methods=explicit; end
        r4a_plot_median(job.source_dir,methods,setting(settings,'median_dataset',1),options);
        states(state_index).status='analyzed'; report.completed_jobs=report.completed_jobs+1;
        continue;
    end
    if strcmp(action,'analyze')
        if isfile(fullfile(cfg.output_dir,'manifest.mat'))
            r4a_analyze(cfg.output_dir);
            states(state_index).status='analyzed'; report.completed_jobs=report.completed_jobs+1;
        else
            warning('R4A:StudyMissingStage','No results yet for %s.',job.key);
        end
        continue;
    end
    try
        validate_destination(cfg);
        if ~isempty(job.source_dir), validate_source_pairs(job.source_dir,cfg); end
        if strcmp(plan.stage,'main')
            guarded=guarded_main_source(plan,cfg);
            validate_source_pairs(guarded,cfg);
            require_methods(guarded,cfg,plan.selected_methods);
        end
        if ~isempty(job.reuse_methods)
            assert(isfile(fullfile(job.reuse_dir,'manifest.mat')), ...
                'R4A:StudyMissingStage','Complete the preceding stage first: %s',job.reuse_dir);
            states(state_index).reused_results=states(state_index).reused_results+ ...
                r4a_reuse_study_runs(job.reuse_dir,cfg,job.reuse_methods);
        end
        states(state_index).status='running'; save_state(state_file,all_plan,states);
        r4a_run_class1(cfg);
        states(state_index).status='complete'; states(state_index).finished=datestr(now,30); states(state_index).error='';
        report.completed_jobs=report.completed_jobs+1;
        save_state(state_file,all_plan,states);
    catch exception
        states(state_index).status='failed'; states(state_index).error=[exception.identifier,': ',exception.message];
        save_state(state_file,all_plan,states);
        rethrow(exception);
    end
end
report.states=states;
if ~strcmp(plan.stage,'median')
    report.summary=r4a_study_analyze(all_plan);
    compare_available_pairs(all_plan);
end

function merged=merge_plans(old,current)
assert(strcmp(old.schema,current.schema) && strcmp(old.stage,current.stage), ...
    'R4A:StudyManifest','Saved stage identity differs.');
merged=current; merged.jobs=old.jobs;
for k=1:numel(current.jobs)
    job=current.jobs(k); index=find(strcmp({merged.jobs.key},job.key),1);
    if isempty(index)
        merged.jobs(end+1,1)=job;
    else
        assert(isequaln(merged.jobs(index).cfg,job.cfg), ...
            'R4A:StudyJobChanged','Existing job %s has another configuration; use a new study_name.',job.key);
    end
end
merged.cfgs={merged.jobs.cfg}; merged.case_ids=unique([merged.jobs.case_id],'stable');
end
fprintf('\nFinished only stage "%s". Review its results before selecting the next stage.\n',plan.stage);
end

function freeze_protocol(plan)
directory=plan.root_directory;
if ~isfolder(directory), mkdir(directory); end
filename=fullfile(directory,'study_protocol.mat'); protocol=plan.protocol;
if isfile(filename)
    previous=load(filename,'protocol');
    assert(isequaln(previous.protocol,protocol),'R4A:StudyProtocolChanged', ...
        ['This study_name already has another data/solver protocol. Keep its settings ', ...
        'or choose a new study_name; never overwrite existing scientific results.']);
else
    save(filename,'protocol','-v7');
end
if ~strcmp(plan.stage,'screen')
    filename=fullfile(directory,'selected_methods.mat'); selected_methods=plan.selected_methods;
    if isfile(filename)
        previous=load(filename,'selected_methods');
        assert(isequal(previous.selected_methods,selected_methods),'R4A:StudySelectionChanged', ...
            'The post-screen selection is already frozen in this study. Use a new study_name for another selection.');
    else
        save(filename,'selected_methods','-v7');
    end
end
end

function validate_destination(cfg)
file=fullfile(cfg.output_dir,'manifest.mat');
if ~isfile(file), return; end
saved=load(file,'signature','source_signature');
signature=rmfield(cfg,{'output_dir','resume'});
assert(isfield(saved,'signature') && isequaln(signature,saved.signature), ...
    'R4A:ConfigurationChanged','Existing job settings differ. Use a new study_name or restore the recorded settings.');
assert(isfield(saved,'source_signature') && strcmp(saved.source_signature,r4a_source_signature()), ...
    'R4A:SourceChanged','MATLAB sources changed since this job began. Start a new study_name.');
end

function validate_source_pairs(directory,cfg)
filename=fullfile(directory,'manifest.mat');
assert(isfile(filename),'R4A:StudyMissingStage','Complete the preceding stage first: %s',directory);
saved=load(filename,'cfg'); old=saved.cfg;
assert(isequaln(old.cases,cfg.cases) && old.seed==cfg.seed && ...
    old.xi==cfg.xi && old.normalize_data==cfg.normalize_data, ...
    'R4A:StudyInputMismatch','The source must have exactly the same tensor/noise/rank/seed/scale.');
assert(old.datasets>=cfg.datasets && old.starts>=cfg.starts,'R4A:StudyInputPairs','The source contains too few pairs.');
for d=1:cfg.datasets
    assert(isfile(fullfile(directory,'instances',sprintf('c01_d%03d.mat',d))), ...
        'R4A:StudyMissingInstance','Missing source instance %d in %s.',d,directory);
end
% Every stage includes AHALS. Its completed record supplies the exact U0.
require_methods(directory,cfg,{'AHALS'});
end

function require_methods(directory,cfg,methods)
for d=1:cfg.datasets
    for j=1:cfg.starts
        for k=1:numel(methods)
            name=sprintf('c01_d%03d_i%03d_%s.mat',d,j,regexprep(methods{k},'[^a-zA-Z0-9]','_'));
            assert(isfile(fullfile(directory,'runs',name)),'R4A:StudyIncompleteSource', ...
                'Complete the preceding stage; missing %s.',fullfile(directory,'runs',name));
        end
    end
end
end

function directory=guarded_main_source(plan,cfg)
directory=fullfile(plan.root_directory,'02_safeguard', ...
    sprintf('q%03d',cfg.check_interval),cfg.study_case_tag);
end

function compare_available_pairs(plan)
if exist('r4a_compare_guarded','file')~=2, return; end
for k=1:numel(plan.jobs)
    cfg=plan.jobs(k).cfg; on=''; off=''; destination='';
    if strcmp(plan.stage,'main')
        on=guarded_main_source(plan,cfg); off=cfg.output_dir;
        destination=fullfile(plan.root_directory,'comparisons','guard_on_off',cfg.study_case_tag);
    elseif strcmp(plan.stage,'safeguard')
        on=cfg.output_dir; off=fullfile(plan.root_directory,'01_screen',cfg.study_case_tag);
        destination=fullfile(plan.root_directory,'comparisons',sprintf('guard_q%03d_vs_screen',cfg.check_interval),cfg.study_case_tag);
    elseif strcmp(plan.stage,'rank25') && ~cfg.halpern_safeguard
        on=cfg.source_class_dir; off=cfg.output_dir;
        destination=fullfile(plan.root_directory,'comparisons','rank25_guard_on_off',cfg.study_case_tag);
    end
    if ~isempty(on) && isfile(fullfile(on,'quality_by_run.csv')) && isfile(fullfile(off,'quality_by_run.csv'))
        r4a_compare_guarded(on,off,destination);
    end
end
end

function save_state(filename,plan,states)
temporary=[filename,'.partial.mat']; save(temporary,'plan','states','-v7'); movefile(temporary,filename,'f');
end

function print_plan(plan)
fprintf('\nOrdered experiment study: %s\nStage: %s\nRoot: %s\n', ...
    plan.study_name,plan.stage,plan.root_directory);
fprintf('%d jobs; %d result records; at most %d planned new solver runs (%.2f cap-hours).\n', ...
    numel(plan.jobs),plan.nominal_result_count,plan.planned_solver_runs,plan.nominal_cap_hours);
for k=1:numel(plan.jobs)
    j=plan.jobs(k); c=j.cfg;
    fprintf('  %s | R=%d | %dx%d pairs | %d methods | guard=%d q=%d | inner=%.6g\n', ...
        j.case_tag,c.cases.rank,c.datasets,c.starts,numel(c.methods),c.halpern_safeguard,c.check_interval,c.inner_tolerance);
    fprintf('    %s\n',c.output_dir);
    if ~isempty(j.reuse_methods), fprintf('    Reuse unchanged results: %s\n',strjoin(j.reuse_methods,', ')); end
end
end

function v=setting(s,name,fallback)
v=fallback; if isfield(s,name), v=s.(name); end
end
