function report = r4u_run_study(settings,root,plan)
%R4U_RUN_STUDY Execute an explicitly selected method list for each case.
% Numerical solvers and existing reuse/input/source checks are preserved.
% An ordinary plan is delegated unchanged to the original study executor.
% Selection metadata and outputs live outside the parent screening study.
if nargin<2 || isempty(root), root=fileparts(mfilename('fullpath')); end
if nargin<3 || isempty(plan), plan=r4u_study_plan(settings,root); end
% Check even a caller-supplied/legacy plan before delegating, freezing a
% protocol, creating a directory, copying a result or starting any solver.
validate_supplement_policy(settings,plan);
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
            if r4u_inner_reuse_policy(plan,job)
                validate_reuse_driver(job.reuse_dir);
                states(state_index).reused_results=states(state_index).reused_results+ ...
                    r4a_reuse_study_runs(job.reuse_dir,cfg,job.reuse_methods);
            else
                fprintf(['[study reuse] Screen MATLAB sources differ from the current version. ', ...
                    'Importing the original tensors and initial factors only; ', ...
                    'no old solver results will be copied.\n']);
                fprintf(['[study reuse] Recompute inner=%.6g with %d paired starts x %d methods ', ...
                    '(%d records); compatible results already in this destination are retained.\n'], ...
                    cfg.inner_tolerance,cfg.datasets*cfg.starts,numel(job.reuse_methods), ...
                    cfg.datasets*cfg.starts*numel(job.reuse_methods));
            end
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
    summary_plan=all_plan;
    if strcmp(plan.stage,'inner')
        % A removed tolerance is no longer requested, even if its interrupted
        % job remains in the stage ledger. Do not use a partial rerun as the
        % old screen baseline or let an omitted job empty common-success sets.
        requested_deltas=unique(arrayfun(@(j)j.cfg.inner_tolerance,plan.jobs));
        include=arrayfun(@(j)ismember(j.cfg.inner_tolerance,requested_deltas),all_plan.jobs);
        summary_plan.jobs=all_plan.jobs(include);
        summary_plan.cfgs={summary_plan.jobs.cfg};
        summary_plan.case_ids=unique([summary_plan.jobs.case_id],'stable');
        fprintf('[study inner] Summary uses only requested tolerances: %s.\n', ...
            mat2str(requested_deltas));
    end
    report.summary=analyze_by_case(summary_plan);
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

function validate_supplement_policy(settings,plan)
stage=lower(char(setting(settings,'study_stage',setting(plan,'stage',''))));
if ~any(strcmp(stage,{'inner','rank25'})), return; end
field='study_inner_safeguard';
if strcmp(stage,'rank25'), field='study_rank25_safeguard'; end
enabled=setting(settings,field,false);
assert(valid_flag(enabled),'R4U:SupplementSafeguard', ...
    '%s must be scalar true or false.',field);
enabled=logical(enabled);
message=['The requested supplementary safeguard policy was not applied. ', ...
    'Update the root run_experiments.m, r4u_study_plan.m and r4u_run_study.m ', ...
    'together and check their active MATLAB paths. No solver has started.'];
assert(isfield(plan,'stage') && strcmpi(plan.stage,stage) && ...
    isfield(plan,'jobs') && ~isempty(plan.jobs), ...
    'R4U:SupplementPolicyMismatch','%s Requested %s=%d.',message,field,enabled);
guarded=false(1,numel(plan.jobs));
for k=1:numel(plan.jobs)
    cfg=plan.jobs(k).cfg;
    assert(isfield(cfg,'halpern_safeguard') && valid_flag(cfg.halpern_safeguard) && ...
        isfield(cfg,'acceptance'),'R4U:SupplementPolicyMismatch', ...
        '%s A job lacks its actual acceptance policy.',message);
    guarded(k)=logical(cfg.halpern_safeguard);
    mode='always'; if guarded(k), mode='periodic_window'; end
    assert(strcmp(cfg.acceptance,mode),'R4U:SupplementPolicyMismatch', ...
        '%s A job has inconsistent guard and acceptance fields.',message);
end
if enabled
    if strcmp(stage,'inner')
        assert(all(guarded),'R4U:SupplementPolicyMismatch', ...
            '%s Explicit guarded inner settings require guarded jobs.',message);
    else
        cases=unique([plan.jobs.case_id]);
        for id=cases
            selected=[plan.jobs.case_id]==id;
            assert(sum(selected)==2 && sum(guarded(selected))==1, ...
                'R4U:SupplementPolicyMismatch', ...
                '%s Explicit guarded rank25 settings require one on/off pair per case.',message);
        end
    end
    return;
end
expected='04_inner_off';
if strcmp(stage,'rank25'), expected='05_rank25_off'; end
assert(~any(guarded) && isfield(plan,'unchecked_supplement') && ...
    isequal(plan.unchecked_supplement,true) && isfield(plan,'root_directory') && ...
    isfield(plan,'stage_directory') && ...
    strcmp(plan.stage_directory,fullfile(plan.root_directory,expected)), ...
    'R4U:SupplementPolicyMismatch', ...
    '%s Requested %s=false; every job must have guard=0 in %s.',message,field,expected);
for k=1:numel(plan.jobs)
    job=plan.jobs(k); cfg=job.cfg;
    assert(startsWith(cfg.output_dir,[plan.stage_directory,filesep]) && ...
        endsWith(job.key,'_guard0') && isempty(job.dependency), ...
        'R4U:SupplementPolicyMismatch', ...
        '%s An unchecked job retains a guarded output/dependency.',message);
    if strcmp(stage,'inner')
        source=fullfile(plan.parent_study_directory,'01_screen',cfg.study_case_tag);
        assert(strcmp(job.source_dir,source) && strcmp(cfg.source_class_dir,source), ...
            'R4U:SupplementPolicyMismatch', ...
            '%s Unchecked inner jobs must import their original screen inputs.',message);
        if cfg.inner_tolerance==plan.protocol.inner_tolerance
            assert(strcmp(job.reuse_dir,source) && isequal(job.reuse_methods,cfg.methods), ...
                'R4U:SupplementPolicyMismatch', ...
                '%s Default-tolerance unchecked result reuse must target screen, not safeguard.',message);
        else
            assert(isempty(job.reuse_dir) && isempty(job.reuse_methods), ...
                'R4U:SupplementPolicyMismatch', ...
                '%s A different inner tolerance requires fresh solver results.',message);
        end
    else
        assert(isempty(job.source_dir) && isempty(cfg.source_class_dir) && ...
            isempty(job.reuse_dir) && isempty(job.reuse_methods), ...
            'R4U:SupplementPolicyMismatch', ...
            '%s Unchecked rank25 must own its input bank without an on-arm dependency.',message);
    end
end
if strcmp(stage,'rank25')
    assert(numel(unique([plan.jobs.case_id]))==numel(plan.jobs), ...
        'R4U:SupplementPolicyMismatch', ...
        '%s Unchecked rank25 requires exactly one off job per case.',message);
end
end

function yes=valid_flag(value)
yes=isscalar(value) && (islogical(value) || ...
    (isnumeric(value) && isreal(value) && isfinite(value) && any(value==[0 1])));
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
% An unchecked-only rank study generates its own inputs; it has no on arm.
if unchecked_rank_study(plan), return; end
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
fprintf('%d jobs; %d result records; %d planned new solver runs if result reuse is compatible (%.2f cap-hours).\n', ...
    numel(plan.jobs),plan.nominal_result_count,plan.planned_solver_runs,plan.nominal_cap_hours);
if strcmp(plan.stage,'inner') && isfield(plan,'unchecked_supplement') && plan.unchecked_supplement
    fprintf(['Old-source default-tolerance results are recomputed on the saved inputs; ', ...
        'up to %d solver runs in total before skipping completed destination results.\n'], ...
        plan.nominal_result_count);
end
for k=1:numel(plan.jobs)
    j=plan.jobs(k); c=j.cfg;
    fprintf('  %s | R=%d | %dx%d pairs | %d methods | guard=%d q=%d | inner=%.6g\n', ...
        j.case_tag,c.cases.rank,c.datasets,c.starts,numel(c.methods),c.halpern_safeguard,c.check_interval,c.inner_tolerance);
    fprintf('    %s\n',c.output_dir);
    if ~isempty(j.reuse_methods)
        fprintf('    Planned result reuse (subject to compatibility): %s\n',strjoin(j.reuse_methods,', '));
    end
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
    analysis_plan=current;
    if unchecked_rank_study(current)
        % Preserve generic profiles/tables, but bypass the legacy rank helper
        % that also appends R5 guarded results from 02_safeguard.
        analysis_plan.stage='rank25_unchecked';
    end
    reports{k}=r4a_study_analyze(analysis_plan);
    source=reports{k}.directory;
    if unchecked_rank_study(current)
        reports{k}.rank_comparison=unchecked_rank_comparison(current,source);
    end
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

function yes=unchecked_rank_study(plan)
yes=strcmp(plan.stage,'rank25') && isfield(plan,'unchecked_supplement') && ...
    isequal(plan.unchecked_supplement,true);
end

function report=unchecked_rank_comparison(plan,destination)
% Use the matching unchecked R5 screen summaries only. This is a read-only
% comparison of existing analyses; missing source summaries are not solved.
assert(numel(plan.jobs)==1,'R4U:RankSummaryCases', ...
    'Unchecked rank comparison must receive one case at a time.');
cfg=plan.jobs(1).cfg;
assert(~cfg.halpern_safeguard && isempty(cfg.source_class_dir), ...
    'R4U:RankSummaryMode','An unchecked-only rank job must generate its own inputs.');
rank5_tag=regexprep(cfg.study_case_tag,'_R[0-9]+$', ...
    sprintf('_R%d',plan.protocol.rank));
source=fullfile(plan.parent_study_directory,'01_screen',rank5_tag);
report=struct('source_directory',source,'source_status','missing_manifest', ...
    'source_error','','rank5_rows',0,'current_rank_rows',0, ...
    'rank5_planned_runs_per_method',NaN,'rank5_observed_runs',[], ...
    'policy','Compare selected methods at R5 and the current rank, both unchecked; no guarded R5 rows are appended.');
current_file=fullfile(destination,'all_cases_quality_summary.csv');
combined=table();
if isfile(current_file)
    combined=readtable(current_file,'TextType','string');
    if ~isempty(combined)
        assert(all(combined.study_rank==cfg.cases.rank) && ...
            all(combined.study_case_id==cfg.study_case_id) && ...
            all(ismember(lower(string(combined.study_guarded)),["0","false"])) && ...
            all(ismember(string(combined.method),string(cfg.methods))), ...
            'R4U:RankSummaryMode','Current rank summary has another case, rank, guard policy or method.');
    end
    report.current_rank_rows=height(combined);
end
manifest=fullfile(source,'manifest.mat');
if isfile(manifest)
    try
    saved=load(manifest,'cfg','source_signature','engine_signature');
    validate_rank_source(saved,cfg,plan);
    summary_file=fullfile(source,'quality_summary.csv');
    if isfile(summary_file)
        original=readtable(summary_file,'TextType','string');
        if ~isempty(original)
            assert(ismember('method',original.Properties.VariableNames), ...
                'R4U:RankSummarySource','R5 source summary lacks method identities.');
            original=original(ismember(string(original.method),string(cfg.methods)),:);
            original=label_rank_summary(original,saved.cfg);
            report.rank5_rows=height(original);
            report.rank5_planned_runs_per_method=saved.cfg.datasets*saved.cfg.starts;
            if ismember('runs',original.Properties.VariableNames)
                report.rank5_observed_runs=original.runs;
            end
            if isempty(combined), combined=original;
            elseif ~isempty(original), combined=[combined;original]; end
        end
        report.source_status='available';
        if report.rank5_rows<numel(cfg.methods) || ...
                any(report.rank5_observed_runs<report.rank5_planned_runs_per_method)
            report.source_status='partial_summary';
            warning('R4U:RankSummaryPartial', ...
                'R5 summary is partial (%d/%d selected methods; observed runs %s). Available rows retain their actual counts: %s', ...
                report.rank5_rows,numel(cfg.methods),mat2str(report.rank5_observed_runs.'),summary_file);
        end
    else
        report.source_status='missing_summary';
        warning('R4U:RankSummaryMissing', ...
            'No R5 quality summary at %s. Run r4a_analyze on the source directory to generate it; no solver rerun is needed.',summary_file);
    end
    catch exception
        % An unavailable/incompatible R5 comparison must not invalidate a
        % completed R25 run. Keep only the verified current-rank summary.
        report.source_status='unavailable_or_incompatible';
        report.source_error=[exception.identifier,': ',exception.message];
        report.rank5_rows=0; report.rank5_observed_runs=[];
        if ~isempty(combined), combined=combined(combined.study_rank==cfg.cases.rank,:); end
        warning('R4U:RankSummarySkipped', ...
            'R5 comparison was skipped; current-rank results are retained. %s',report.source_error);
    end
else
    warning('R4U:RankSummaryMissing','No R5 source manifest at %s; reporting available current-rank results only.',manifest);
end
if ~isempty(combined)
    writetable(combined,fullfile(destination,'rank_comparison_summary.csv'));
end
save(fullfile(destination,'unchecked_rank_comparison.mat'),'report','-v7');
end

function validate_rank_source(saved,cfg,plan)
assert(all(isfield(saved,{'cfg','source_signature','engine_signature'})), ...
    'R4U:RankSummarySource','R5 source manifest lacks its configuration or implementation identity.');
old=saved.cfg;
assert(isfield(old,'halpern_safeguard') && ~old.halpern_safeguard && ...
    old.study_case_id==cfg.study_case_id && old.cases.rank==plan.protocol.rank && ...
    all(ismember(cfg.methods,old.methods)), ...
    'R4U:RankSummarySource','R5 source must contain the selected methods in the matching unchecked screen case.');
fields={'xi','normalize_data','seed','max_iters','max_time','stop_tolerance', ...
    'kkt_target','stopping_rule','inner_iters','inner_tolerance','check_interval', ...
    'datasets','starts','lbfgs_memory','cg_max_iters','cg_tol','max_total_iters'};
for k=1:numel(fields)
    name=fields{k};
    assert(isfield(old,name) && isfield(cfg,name) && isequaln(old.(name),cfg.(name)), ...
        'R4U:RankSummaryProtocol','R5/R25 comparison setting differs: %s.',name);
end
assert(isequaln(setting(old,'gn_delta',[]),setting(cfg,'gn_delta',[])), ...
    'R4U:RankSummaryProtocol','R5/R25 GN initial trust radius differs.');
fields={'dims','kind','collinearity','zero_fraction','noise_levels','noise_distribution'};
for k=1:numel(fields)
    name=fields{k};
    assert(isfield(old.cases,name) && isfield(cfg.cases,name) && ...
        isequaln(old.cases.(name),cfg.cases.(name)), ...
        'R4U:RankSummaryProtocol','R5/R25 tensor setting differs: %s.',name);
end
assert(strcmp(r4_collinearity_mode(old.cases),r4_collinearity_mode(cfg.cases)), ...
    'R4U:RankSummaryProtocol','R5/R25 column-cosine definitions differ.');
current_manifest=fullfile(cfg.output_dir,'manifest.mat');
if ~isfile(current_manifest), return; end
current=load(current_manifest,'source_signature','engine_signature');
assert(all(isfield(current,{'source_signature','engine_signature'})) && ...
    strcmp(saved.source_signature,current.source_signature), ...
    'R4U:RankSummarySource','R5/R25 numerical source identities differ.');
fields={'matlab_version','platform'};
for k=1:numel(fields)
    name=fields{k};
    assert(isfield(saved.engine_signature,name) && isfield(current.engine_signature,name) && ...
        isequaln(saved.engine_signature.(name),current.engine_signature.(name)), ...
        'R4U:RankSummaryEnvironment','R5/R25 environment differs: %s.',name);
end
for k=1:numel(cfg.methods)
    spec=r4a_method_spec(cfg.methods{k}); engine='';
    if strcmp(spec.base_method,'GN'), engine='GN'; end
    if strcmp(spec.base_method,'L-BFGS-B'), engine='LBFGSB'; end
    if isempty(engine), continue; end
    assert(isfield(saved.engine_signature,engine) && isfield(current.engine_signature,engine) && ...
        isequaln(saved.engine_signature.(engine),current.engine_signature.(engine)), ...
        'R4U:RankSummaryEngine','R5/R25 %s engine identities differ.',spec.base_method);
end
end

function tab=label_rank_summary(tab,cfg)
n=height(tab);
tab.study_case_id=repmat(cfg.study_case_id,n,1);
tab.study_case_tag=repmat(string(cfg.study_case_tag),n,1);
tab.study_rank=repmat(cfg.cases.rank,n,1);
tab.study_inner_tolerance=repmat(cfg.inner_tolerance,n,1);
tab.study_guarded=repmat(cfg.halpern_safeguard,n,1);
tab.study_check_interval=repmat(cfg.check_interval,n,1);
end

