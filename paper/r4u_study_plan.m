function plan = r4u_study_plan(s,root)
%R4U_STUDY_PLAN Exact per-case method lists at the editable launcher layer.
% Without study_methods_by_case, and for screen, preserve the original plan.
% Per-case supplementary results have a separate selection namespace; the
% original screen bank, R5 protocol, numerical kernels and source checks stay
% unchanged. This function only builds configuration; it runs no solver.
% Inner and rank25 default to unchecked stages in their own directories.
% Explicit true retains the historical guarded comparison plans.
% study_rank25_inner_tolerance optionally overrides only rank25 jobs,
% leaving the original screen protocol and other stages unchanged.
if nargin<2 || isempty(root), root=fileparts(mfilename('fullpath')); end
stage=lower(char(value(s,'study_stage','screen')));
raw=value(s,'study_methods_by_case',struct());
empty_mapping=isempty(raw) || (isstruct(raw) && isscalar(raw) && isempty(fieldnames(raw)));
unchecked=unchecked_requested(s,stage);
if strcmp(stage,'screen') || empty_mapping
    assert(~unchecked,'R4U:UncheckedCaseMethods', ...
        'Unchecked supplementary stages require complete study_methods_by_case lists.');
    plan=legacy_plan(s,root);
    plan=rank25_inner_override(plan,s);
    return;
end
assert(any(strcmp(stage,{'safeguard','main','inner','rank25'})), ...
    'R4U:CaseMethodStage','Per-case method lists support safeguard, main, inner and rank25.');
r4a_setup();
[mapping,available_ids,halpern]=normalize_mapping(raw);
requested=value(s,'study_case_ids',[]);
if isempty(requested), requested=available_ids; end
validateattributes(requested,{'numeric'}, ...
    {'real','finite','vector','integer','>=',1,'<=',6},mfilename,'study_case_ids');
requested=unique(reshape(requested,1,[]),'stable');
assert(all(ismember(requested,available_ids)),'R4U:CaseMethodsMissing', ...
    'Every requested study_case_ids entry needs its own complete C01..C06 method list.');

% The legacy builder supplies all scientific settings and stage dependencies.
% Its temporary H choice only constructs templates; filtering below is exact.
temporary=s; temporary.study_case_ids=requested;
temporary.study_selected_methods=halpern;
if isempty(halpern), temporary.study_selected_methods={'AHALS-HFA-N-BF'}; end
plan=legacy_plan(temporary,root);
parent=plan.root_directory;
name=value(s,'study_selection_name','');
assert((ischar(name) && (isrow(name) || isempty(name))) || ...
    (isstring(name) && isscalar(name)),'R4U:SelectionName', ...
    'study_selection_name must be one character vector or string scalar.');
name=char(name);
if isempty(name)
    identity=struct('parent_study_name',plan.study_name, ...
        'parent_study_directory',strrep(parent,'\','/'), ...
        'protocol',orderfields(plan.protocol),'methods_by_case',mapping);
    digest=text_sha256(jsonencode(identity));
    name=['case_methods_',digest(1:12)];
end
assert(~isempty(regexp(name,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'R4U:SelectionName','study_selection_name must contain only letters, digits, underscore or hyphen.');
destination=fullfile(root,'allatonce','results','selected',name);
plan.parent_study_directory=parent;
plan.root_directory=destination;
plan.stage_directory=relocate(plan.stage_directory,parent,destination,false);
plan.schema='reviewer4_case_method_study_v1';
plan.selection_name=name;
plan.methods_by_case=mapping;
plan.selected_methods=halpern;
plan.selection_policy='Exact ordered per-case method lists; no automatic baseline insertion.';
plan.profile_policy='Per-case profiles only; distinct method lists are never pooled.';

for k=1:numel(plan.jobs)
    job=plan.jobs(k); cfg=job.cfg;
    methods=mapping.(sprintf('C%02d',job.case_id));
    job.source_dir=relocate(job.source_dir,parent,destination,true);
    job.reuse_dir=relocate(job.reuse_dir,parent,destination,true);
    job.reuse_methods=methods(ismember(methods,job.reuse_methods));
    cfg.methods=methods;
    cfg.output_dir=relocate(cfg.output_dir,parent,destination,false);
    cfg.source_class_dir=job.source_dir;
    cfg.share_source_instances=~isempty(job.source_dir);
    cfg=r4a_options(cfg);
    cfg.method_specs=method_specs(methods);
    job.cfg=cfg; plan.jobs(k)=job;
end
if unchecked, plan=unchecked_supplement(plan); end
plan=rank25_inner_override(plan,s);
plan=refresh_counts(plan);
plan.planner_extension=struct('schema','case_method_selection_v1', ...
    'source_file','r4u_study_plan.m', ...
    'source_sha256',rr2_file_sha256([mfilename('fullpath'),'.m']));
end

function plan=rank25_inner_override(plan,s)
% Keep plan.protocol exactly as recorded by the R5 screen. The optional
% value is applied to the R25 job configuration and identity only.
if ~strcmp(plan.stage,'rank25'), return; end
delta=value(s,'study_rank25_inner_tolerance',[]);
if isempty(delta), return; end
assert(isnumeric(delta) && isreal(delta) && isscalar(delta) && ...
    isfinite(delta) && delta>=0 && delta<=1,'R4U:Rank25InnerTolerance', ...
    'study_rank25_inner_tolerance must be a real finite scalar in [0,1].');
old_keys={plan.jobs.key};
for k=1:numel(plan.jobs)
    job=plan.jobs(k);
    job.cfg.inner_tolerance=double(delta);
    plan.jobs(k)=refresh_job_key(job);
end
% A guarded off-arm, when explicitly requested, must still depend on its
% matching on-arm after the job keys change. Unchecked jobs have no dependency.
new_keys={plan.jobs.key};
for k=1:numel(plan.jobs)
    dependency=plan.jobs(k).dependency;
    if isempty(dependency), continue; end
    index=find(strcmp(old_keys,dependency),1);
    assert(~isempty(index),'R4U:Rank25InnerDependency','Unknown rank25 job dependency.');
    plan.jobs(k).dependency=new_keys{index};
end
plan.cfgs={plan.jobs.cfg};
end

function yes=unchecked_requested(s,stage)
yes=false;
if strcmp(stage,'inner')
    field='study_inner_safeguard';
elseif strcmp(stage,'rank25')
    field='study_rank25_safeguard';
else
    return;
end
enabled=value(s,field,false);
assert(isscalar(enabled) && (islogical(enabled) || ...
    (isnumeric(enabled) && isreal(enabled) && isfinite(enabled) && ...
    any(enabled==[0 1]))),'R4U:SupplementSafeguard', ...
    '%s must be scalar true or false.',field);
yes=~logical(enabled);
end

function plan=unchecked_supplement(plan)
% Preserve the parent R5 protocol while isolating the unchecked job policy.
previous_stage=plan.stage_directory;
if strcmp(plan.stage,'inner')
    plan.stage_directory=fullfile(plan.root_directory,'04_inner_off');
    for k=1:numel(plan.jobs)
        job=plan.jobs(k); cfg=job.cfg;
        cfg.halpern_safeguard=false;
        cfg.output_dir=relocate(cfg.output_dir,previous_stage,plan.stage_directory,false);
        % The original screen contains the same unchecked default-tolerance
        % runs. Never reuse guarded default-tolerance solver results here.
        job.reuse_dir=''; job.reuse_methods={}; job.dependency='';
        if cfg.inner_tolerance==plan.protocol.inner_tolerance
            job.reuse_dir=job.source_dir;
            job.reuse_methods=cfg.methods;
        end
        cfg.source_class_dir=job.source_dir;
        cfg.share_source_instances=~isempty(job.source_dir);
        job.cfg=r4a_options(cfg);
        plan.jobs(k)=refresh_job_key(job);
    end
elseif strcmp(plan.stage,'rank25')
    plan.stage_directory=fullfile(plan.root_directory,'05_rank25_off');
    % One original on-template per case supplies the correct R25 data and
    % solver settings; the new off-only job owns its generated input bank.
    keep=arrayfun(@(job)logical(job.cfg.halpern_safeguard),plan.jobs);
    assert(sum(keep)==numel(unique([plan.jobs.case_id])), ...
        'R4U:UncheckedRankTemplate','Expected one guarded high-rank template per selected case.');
    jobs=plan.jobs(keep);
    for k=1:numel(jobs)
        job=jobs(k); cfg=job.cfg;
        cfg.halpern_safeguard=false;
        cfg.output_dir=fullfile(plan.stage_directory,cfg.study_case_tag);
        cfg.source_class_dir=''; cfg.share_source_instances=false;
        job.source_dir=''; job.reuse_dir=''; job.reuse_methods={}; job.dependency='';
        job.cfg=r4a_options(cfg);
        jobs(k)=refresh_job_key(job);
    end
    plan.jobs=jobs;
else
    error('R4U:UncheckedStage','Unchecked supplementary policy only supports inner and rank25.');
end
plan.unchecked_supplement=true;
end

function job=refresh_job_key(job)
cfg=job.cfg;
delta=strrep(strrep(sprintf('%.12g',cfg.inner_tolerance),'.','p'),'-','m');
job.key=sprintf('%s_q%d_inner%s_guard%d', ...
    cfg.suite,cfg.check_interval,delta,cfg.halpern_safeguard);
end

function [mapping,ids,halpern]=normalize_mapping(raw)
assert(isstruct(raw) && isscalar(raw),'R4U:CaseMethods', ...
    'study_methods_by_case must be a scalar structure with C01..C06 fields.');
names=sort(fieldnames(raw)); mapping=struct(); ids=zeros(1,numel(names)); halpern={};
controls={'AHALS','HER','GN','L-BFGS-B'};
for k=1:numel(names)
    key=names{k};
    assert(~isempty(regexp(key,'^C0[1-6]$','once')),'R4U:CaseMethods', ...
        'Use C01..C06 as study_methods_by_case field names.');
    methods=raw.(key);
    if ischar(methods) || isstring(methods), methods=cellstr(methods); end
    assert(iscell(methods) && ~isempty(methods),'R4U:CaseMethods', ...
        'Every declared case needs a nonempty complete method list.');
    methods=reshape(methods,1,[]);
    for j=1:numel(methods)
        spec=r4a_method_spec(methods{j});
        assert((spec.is_halpern && strcmp(spec.base_method,'AHALS')) || ...
            (~spec.is_halpern && any(strcmp(spec.id,controls))), ...
            'R4U:CaseMethods','Use AHALS-Halpern variants or the supported standalone baselines.');
        methods{j}=spec.id;
        if spec.is_halpern, halpern{end+1}=spec.id; end %#ok<AGROW>
    end
    mapping.(key)=unique(methods,'stable'); ids(k)=str2double(key(2:end));
end
halpern=unique(halpern,'stable');
end

function target=relocate(path,parent,destination,keep_screen)
target=path; if isempty(path), return; end
prefix=[parent,filesep];
assert(startsWith(path,prefix),'R4U:SelectionPath', ...
    'The legacy stage path is outside its recorded parent study: %s',path);
relative=path(numel(prefix)+1:end);
if keep_screen && startsWith(relative,['01_screen',filesep]), return; end
target=fullfile(destination,relative);
end

function specs=method_specs(methods)
specs=repmat(r4a_method_spec(methods{1}),1,numel(methods));
for k=1:numel(specs), specs(k)=r4a_method_spec(methods{k}); end
end

function plan=refresh_counts(plan)
plan.cfgs={plan.jobs.cfg}; plan.nominal_result_count=0; plan.planned_solver_runs=0;
bases={};
for k=1:numel(plan.jobs)
    job=plan.jobs(k); cfg=job.cfg; pairs=cfg.datasets*cfg.starts;
    plan.nominal_result_count=plan.nominal_result_count+pairs*numel(cfg.methods);
    plan.planned_solver_runs=plan.planned_solver_runs+ ...
        pairs*(numel(cfg.methods)-numel(job.reuse_methods));
    for j=1:numel(cfg.method_specs)
        bases{end+1}=cfg.method_specs(j).base_method; %#ok<AGROW>
    end
end
plan.required_bases=unique(bases,'stable');
plan.nominal_cap_hours=plan.planned_solver_runs*plan.protocol.max_time/3600;
end

function result=text_sha256(text)
digest=java.security.MessageDigest.getInstance('SHA-256');
bytes=unicode2native(text,'UTF-8'); digest.update(typecast(uint8(bytes(:)),'int8'));
raw=typecast(digest.digest(),'uint8');
result=lower(reshape(dec2hex(raw,2).',1,[]));
end

function result=value(s,name,fallback)
result=fallback; if isfield(s,name), result=s.(name); end
end

function plan=legacy_plan(s,root)
% Preserve the pre-existing planner and explicit C01/C02 rank extension.
if ~isfield(s,'study_stage') || ~strcmpi(s.study_stage,'rank25') || ...
        ~isfield(s,'study_case_ids') || isempty(s.study_case_ids) || ...
        ~any(ismember(s.study_case_ids(:),[1 2]))
    plan=r4a_study_plan(s,root);
    return;
end
template_settings=s; template_settings.study_case_ids=[];
plan=r4a_study_plan(template_settings,root);
on_template=plan.jobs(1); off_template=plan.jobs(2);
input_settings=s; input_settings.study_stage='screen';
input_settings.rank=on_template.cfg.cases.rank;
inputs=r4a_study_plan(input_settings,root);

jobs=repmat(on_template,0,1);
for k=1:numel(inputs.jobs)
    bank=inputs.jobs(k).cfg;
    on=make_rank_job(bank,on_template,'','');
    off=make_rank_job(bank,off_template,on.cfg.output_dir,on.key);
    jobs(end+1,1)=on; %#ok<AGROW>
    jobs(end+1,1)=off; %#ok<AGROW>
end
plan.jobs=jobs; plan.cfgs={jobs.cfg}; plan.case_ids=inputs.case_ids;
plan.nominal_result_count=0; plan.planned_solver_runs=0;
bases={};
for k=1:numel(jobs)
    cfg=jobs(k).cfg; pairs=cfg.datasets*cfg.starts;
    plan.nominal_result_count=plan.nominal_result_count+pairs*numel(cfg.methods);
    plan.planned_solver_runs=plan.planned_solver_runs+ ...
        pairs*(numel(cfg.methods)-numel(jobs(k).reuse_methods));
    for j=1:numel(cfg.method_specs)
        bases{end+1}=cfg.method_specs(j).base_method; %#ok<AGROW>
    end
end
plan.required_bases=unique(bases,'stable');
plan.nominal_cap_hours=plan.planned_solver_runs*plan.protocol.max_time/3600;
plan.planner_extension=struct('schema','explicit_rank_cases_v1', ...
    'source_file','r4u_study_plan.m', ...
    'source_sha256',rr2_file_sha256([mfilename('fullpath'),'.m']));
end

function job=make_rank_job(cfg,template,source,dependency)
cfg.methods=template.cfg.methods;
cfg.suite=['rank25_',cfg.study_case_tag];
cfg.halpern_safeguard=template.cfg.halpern_safeguard;
cfg.output_dir=fullfile(fileparts(template.cfg.output_dir),cfg.study_case_tag);
cfg.source_class_dir=source; cfg.share_source_instances=~isempty(source);
cfg=r4a_options(cfg);
specs=repmat(r4a_method_spec(cfg.methods{1}),1,numel(cfg.methods));
for k=1:numel(specs), specs(k)=r4a_method_spec(cfg.methods{k}); end
cfg.method_specs=specs;
job=template; job.cfg=cfg;
job.case_id=cfg.study_case_id; job.case_tag=cfg.study_case_tag;
delta=strrep(strrep(sprintf('%.12g',cfg.inner_tolerance),'.','p'),'-','m');
job.key=sprintf('%s_q%d_inner%s_guard%d', ...
    cfg.suite,cfg.check_interval,delta,cfg.halpern_safeguard);
job.source_dir=source; job.reuse_dir=source; job.dependency=dependency;
end
