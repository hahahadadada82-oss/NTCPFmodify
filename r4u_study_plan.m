function plan = r4u_study_plan(s,root)
%R4U_STUDY_PLAN Extend explicit high-rank case selection at the launcher layer.
% Default plans and all other stages use r4a_study_plan unchanged. Explicit
% rank25 requests containing C01/C02 reuse its case builder at study_rank.
% Only experiment configuration is assembled here; numerical kernels, source
% signatures, saved manifests and all execution/reuse checks stay unchanged.
if nargin<2 || isempty(root), root=fileparts(mfilename('fullpath')); end
if ~isfield(s,'study_stage') || ~strcmpi(s.study_stage,'rank25') || ...
        ~isfield(s,'study_case_ids') || isempty(s.study_case_ids) || ...
        ~any(ismember(s.study_case_ids(:),[1 2]))
    plan=r4a_study_plan(s,root);
    return;
end

% The original high-rank plan supplies the R5 parent protocol and the exact
% on/off task layout. Never freeze a temporary rank25 screen protocol.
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
