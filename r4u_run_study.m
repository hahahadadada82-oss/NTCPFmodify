function report = r4u_run_study(settings,root,plan)
%R4U_RUN_STUDY Execute an explicitly selected method list for each case.
% Numerical solvers and existing reuse/input/source checks are preserved.
% An ordinary plan is delegated unchanged to the original study executor.
% Selection metadata and outputs live outside the parent screening study.
if nargin<2 || isempty(root), root=fileparts(mfilename('fullpath')); end
if nargin<3 || isempty(plan), plan=r4u_study_plan(settings,root); end
if ~isfield(plan,'methods_by_case')
    report=r4a_run_study(settings,root,plan);
    return;
end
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
            require_methods(guarded,cfg,halpern_methods(cfg.methods));
        end
        if ~isempty(job.reuse_methods)
            assert(isfile(fullfile(job.reuse_dir,'manifest.mat')), ...
                'R4A:StudyMissingStage','Complete the preceding stage first: %s',job.reuse_dir);
            validate_reuse_driver(job.reuse_dir);
            states(state_index).reused_results=states(state_index).reused_results+ ...
                r4a_reuse_study_runs(job.reuse_dir,cfg,job.reuse_methods);
        end
        states(state_index).status='running'; save_state(state_file,all_plan,states);
        r4u_run_class1(cfg);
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
    report.summary=analyze_by_case(all_plan);
    compare_available_pairs(all_plan);
end

function merged=merge_plans(old,current)
assert(strcmp(old.schema,current.schema) && strcmp(old.stage,current.stage), ...
    'R4A:StudyManifest','Saved stage identity differs.');
assert(isfield(old,'methods_by_case') && ...
    isequaln(old.methods_by_case,current.methods_by_case) && ...
    strcmp(old.parent_study_directory,current.parent_study_directory) && ...
    strcmp(old.selection_name,current.selection_name), ...
    'R4U:StudySelectionChanged','The saved per-case selection differs. Use a new selection_name.');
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
parent=plan.parent_study_directory;
parent_file=fullfile(parent,'study_protocol.mat');
assert(isfile(parent_file),'R4U:StudyMissingParent', ...
    'Complete the parent screening study first: %s',parent_file);
previous=load(parent_file,'protocol'); protocol=plan.protocol;
assert(isfield(previous,'protocol') && isequaln(previous.protocol,protocol), ...
    'R4A:StudyProtocolChanged', ...
    'Keep the parent screen data/solver protocol, including seed, budget and noise.');
directory=plan.root_directory;
assert(~same_directory(directory,parent),'R4U:StudySelectionRoot', ...
    'Per-case selected results need their own directory; the parent study is read-only.');
if ~isfolder(directory), mkdir(directory); end
filename=fullfile(directory,'study_protocol.mat');
if isfile(filename)
    saved=load(filename,'protocol');
    assert(isfield(saved,'protocol') && isequaln(saved.protocol,protocol), ...
        'R4A:StudyProtocolChanged', ...
        'This selection already has another protocol. Use a new selection_name.');
else
    save(filename,'protocol','-v7');
end
filename=fullfile(directory,'selected_methods_by_case.mat');
selection=struct('schema','per_case_method_selection_v1', ...
    'selection_name',plan.selection_name,'parent_study_directory',parent, ...
    'methods_by_case',plan.methods_by_case);
if isfile(filename)
    saved=load(filename,'selection');
    assert(isfield(saved,'selection') && isequaln(saved.selection,selection), ...
        'R4U:StudySelectionChanged', ...
        'The per-case method lists or parent study changed. Use a new selection_name.');
else
    save(filename,'selection','-v7');
end
end

function validate_destination(cfg)
file=fullfile(cfg.output_dir,'manifest.mat');
if ~isfile(file), return; end
saved=load(file,'signature','source_signature','driver_signature');
signature=rmfield(cfg,{'output_dir','resume'});
assert(isfield(saved,'signature') && isequaln(signature,saved.signature), ...
    'R4A:ConfigurationChanged','Existing job settings differ. Use a new study_name or restore the recorded settings.');
assert(isfield(saved,'source_signature') && strcmp(saved.source_signature,r4a_source_signature()), ...
    'R4A:SourceChanged','MATLAB sources changed since this job began. Start a new study_name.');
driver=struct('schema','explicit_method_driver_v1', ...
    'source_file','r4u_run_class1.m', ...
    'source_sha256',rr2_file_sha256(fullfile(fileparts(mfilename('fullpath')),'r4u_run_class1.m')));
assert(isfield(saved,'driver_signature') && isequaln(saved.driver_signature,driver), ...
    'R4U:DriverChanged','The explicit-method driver changed. Use a new selection_name.');
end

function validate_reuse_driver(directory)
% Original screening manifests have no root-driver identity. They still
% undergo the unchanged numerical-source and engine checks in the reuse API.
filename=fullfile(directory,'manifest.mat');
variables=whos('-file',filename);
if ~any(strcmp({variables.name},'driver_signature')), return; end
saved=load(filename,'driver_signature');
driver=struct('schema','explicit_method_driver_v1', ...
    'source_file','r4u_run_class1.m', ...
    'source_sha256',rr2_file_sha256(fullfile(fileparts(mfilename('fullpath')),'r4u_run_class1.m')));
assert(isequaln(saved.driver_signature,driver),'R4U:ReuseDriverChanged', ...
    'Source results use another explicit-method driver. Use matching source results; do not mix driver versions.');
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
% The unchanged driver imports the first complete result in filename order.
% Validate that exact source without imposing an unrequested AHALS control.
for d=1:cfg.datasets
    for j=1:cfg.starts
        id=sprintf('c01_d%03d_i%03d',d,j);
        candidates=dir(fullfile(directory,'runs',[id,'_*.mat']));
        candidates=candidates(~contains({candidates.name},'.partial.'));
        assert(~isempty(candidates),'R4A:StudyIncompleteSource', ...
            'No completed source result supplies U0 for %s.',id);
        [~,order]=sort({candidates.name}); candidate=candidates(order(1));
        loaded=load(fullfile(candidate.folder,candidate.name),'result');
        assert(isfield(loaded,'result') && isstruct(loaded.result) && ...
            isscalar(loaded.result),'R4U:StudySourceResult', ...
            'Invalid completed source result for %s.',id);
        result=loaded.result;
        required={'method','problem_id','dataset','start','class_id','U0'};
        assert(all(isfield(result,required)) && ...
            any(strcmp(old.methods,result.method)) && strcmp(result.problem_id,id) && ...
            result.dataset==d && result.start==j && result.class_id==1, ...
            'R4U:StudySourceResult','Source method or pair identifiers differ for %s.',id);
        expected=[id,'_',regexprep(result.method,'[^a-zA-Z0-9]','_'),'.mat'];
        assert(strcmp(candidate.name,expected),'R4U:StudySourceResult', ...
            'Source filename does not match its saved method for %s.',id);
        U0=result.U0;
        assert(iscell(U0) && numel(U0)==numel(cfg.cases.dims), ...
            'R4U:StudySourceInitial','Source U0 has the wrong number of modes for %s.',id);
        for n=1:numel(U0)
            A=U0{n};
            assert(isnumeric(A) && isreal(A) && ...
                isequal(size(A),[cfg.cases.dims(n),cfg.cases.rank]) && ...
                all(isfinite(A(:))) && all(A(:)>=0), ...
                'R4U:StudySourceInitial','Source U0 is invalid for %s, mode %d.',id,n);
        end
        initial_file=fullfile(directory,'initials',[id,'.mat']);
        if isfile(initial_file)
            initial=load(initial_file,'U0');
            assert(isfield(initial,'U0') && isequaln(initial.U0,U0), ...
                'R4U:StudySourceInitial','Saved initial factors disagree with the source result for %s.',id);
        end
    end
end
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
        on=cfg.output_dir; off=plan.jobs(k).source_dir;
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

function methods=halpern_methods(all_methods)
methods={};
for k=1:numel(all_methods)
    spec=r4a_method_spec(all_methods{k});
    if spec.is_halpern, methods{end+1}=spec.id; end %#ok<AGROW>
end
end

function yes=same_directory(a,b)
a=char(java.io.File(a).getCanonicalPath());
b=char(java.io.File(b).getCanonicalPath());
if ispc, yes=strcmpi(a,b); else, yes=strcmp(a,b); end
end

function report=analyze_by_case(plan)
% Different displayed method sets have different profile denominators.
% Reuse the original statistics within each case and combine labelled CSVs.
destination=fullfile(plan.stage_directory,'summary');
if ~isfolder(destination), mkdir(destination); end
ids=unique([plan.jobs.case_id],'stable'); reports=cell(1,numel(ids));
names={'all_cases_quality_by_run.csv','all_cases_quality_summary.csv', ...
    'all_cases_safeguard_summary.csv','all_cases_safeguard_by_run.csv', ...
    'inner_sensitivity_summary.csv','rank_comparison_summary.csv'};
combined=cell(size(names));
for k=1:numel(ids)
    id=ids(k); current=plan;
    current.jobs=plan.jobs([plan.jobs.case_id]==id);
    current.cfgs={current.jobs.cfg}; current.case_ids=id;
    current.stage_directory=fullfile(plan.stage_directory,'by_case',sprintf('C%02d',id));
    reports{k}=r4a_study_analyze(current);
    source=reports{k}.directory;
    for f=1:numel(names)
        filename=fullfile(source,names{f});
        if ~isfile(filename), continue; end
        tab=readtable(filename,'TextType','string');
        if isempty(tab), continue; end
        if ismember('study_case_id',tab.Properties.VariableNames)
            assert(all(tab.study_case_id==id),'R4U:SummaryCase', ...
                'A per-case summary contains another case identifier.');
        elseif ismember('case_id',tab.Properties.VariableNames)
            assert(all(tab.case_id==id),'R4U:SummaryCase', ...
                'A per-case summary contains another case identifier.');
        else
            tab.study_case_id=repmat(id,height(tab),1);
        end
        if isempty(combined{f}), combined{f}=tab;
        else, combined{f}=[combined{f};tab]; end %#ok<AGROW>
    end
    if strcmp(plan.stage,'inner')
        name=sprintf('C%02d_inner_sensitivity.pdf',id);
        filename=fullfile(source,name);
        if isfile(filename)
            [ok,message]=copyfile(filename,fullfile(destination,name),'f');
            assert(ok,'R4U:SummaryCopy','Cannot copy sensitivity figure: %s',message);
        end
    end
end
for f=1:numel(names)
    if ~isempty(combined{f}), writetable(combined{f},fullfile(destination,names{f})); end
end
report=struct('directory',destination,'case_ids',ids,'by_case',{reports}, ...
    'methods_by_case',plan.methods_by_case, ...
    'profile_policy','Each class has its own exact method list; no heterogeneous cross-class performance profile is pooled.');
save(fullfile(destination,'selected_study_analysis.mat'),'report','-v7');
fprintf('[selected study summary] %s\n',destination);
end

