function plan = r4u_guard_ablation_plan(settings,root)
%R4U_GUARD_ABLATION_PLAN Fresh, exactly paired reference-decrease ablation.
% Reuse the original screen's Y/Utrue/U0, never its solver results. The
% original complete per-case selections are preserved; this stage explicitly
% keeps only their AHALS-Halpern configurations. Only the requested q values
% are scheduled (the original study's default q is NOT added).
% output_root, if nonempty, is the results base; relative paths use root.
% Otherwise the results base is root/allatonce/results.
if nargin<2 || isempty(root), root=fileparts(mfilename('fullpath')); end
assert(isstruct(settings) && isscalar(settings),'R4U:GuardAblationSettings', ...
    'Supply a scalar settings structure.');
assert(strcmpi(char(value(settings,'study_stage','safeguard_ablation')), ...
    'safeguard_ablation'),'R4U:GuardAblationStage', ...
    'This planner is for study_stage=''safeguard_ablation''.');
root=text_value(root,'root',false);
name=text_value(value(settings,'study_ablation_name','ref1_pilot'), ...
    'study_ablation_name',false);
assert(~isempty(regexp(name,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'R4U:GuardAblationName', ...
    'study_ablation_name must use letters, digits, underscores or hyphens.');
theta=value(settings,'safeguard_decrease_fraction',1);
assert(isnumeric(theta) && isreal(theta) && isscalar(theta) && ...
    isfinite(theta) && theta>0 && theta<=1,'R4U:GuardAblationFraction', ...
    'safeguard_decrease_fraction (theta) must be a real finite scalar in (0,1].');
datasets=value(settings,'study_ablation_datasets',3);
starts=value(settings,'study_ablation_starts',3);
positive_integer(datasets,'study_ablation_datasets');
positive_integer(starts,'study_ablation_starts');
assert(starts<1000,'R4U:GuardAblationStarts','The number of starts must be below 1000.');
q_values=value(settings,'study_q_values',10);
validateattributes(q_values,{'numeric'}, ...
    {'real','finite','vector','nonempty','integer','positive'},mfilename,'study_q_values');
assert(all(q_values<=double(intmax('int32'))),'R4U:GuardAblationIntervals', ...
    'Each requested check interval must fit an int32.');
q_values=unique(double(reshape(q_values,1,[])),'stable');
assert(isfield(settings,'study_methods_by_case') && ...
    isstruct(settings.study_methods_by_case) && ...
    isscalar(settings.study_methods_by_case) && ...
    ~isempty(fieldnames(settings.study_methods_by_case)), ...
    'R4U:GuardAblationMethods', ...
    'Keep the original complete C02/C04 study_methods_by_case lists.');

% The existing planner validates the input protocol, case labels and method
% names without reading data or creating directories. Its q expansion and
% solver-result reuse are deliberately discarded below.
temporary=settings; temporary.study_stage='safeguard';
temporary.study_q_values=q_values;
template=r4u_study_plan(temporary,root);
assert(isfield(template,'methods_by_case') && ...
    isfield(template,'parent_study_directory'),'R4U:GuardAblationTemplate', ...
    'The per-case study planner must supply the original screen input bank.');
assert(datasets<=template.protocol.datasets && starts<=template.protocol.starts, ...
    'R4U:GuardAblationSubset', ...
    ['study_ablation_datasets/starts cannot exceed the original datasets/starts. ', ...
     'Keep the original screen counts and use the ablation subset fields.']);
base=text_value(value(settings,'output_root',''),'output_root',true);
if isempty(base), base=fullfile(root,'allatonce','results');
elseif ~java.io.File(base).isAbsolute(), base=fullfile(root,base); end
destination=fullfile(base,'safeguard_ablation',template.selection_name,name);
mapping=struct(); excluded=struct(); jobs=repmat(job_template(),0,1);
for id=template.case_ids
    key=sprintf('C%02d',id);
    original=template.methods_by_case.(key);
    methods={}; omitted={};
    for j=1:numel(original)
        spec=r4a_method_spec(original{j});
        if spec.is_halpern && strcmp(spec.base_method,'AHALS')
            methods{end+1}=spec.id; %#ok<AGROW>
        else
            omitted{end+1}=spec.id; %#ok<AGROW>
        end
    end
    assert(~isempty(methods),'R4U:GuardAblationMethods', ...
        'Case %s has no AHALS-Halpern configuration in its saved selection.',key);
    mapping.(key)=methods; excluded.(key)=omitted;
    index=find([template.jobs.case_id]==id,1);
    source=template.jobs(index).source_dir;
    assert(~isempty(source),'R4U:GuardAblationSource', ...
        'Ablation case %s must import existing screen inputs.',key);
    current=template.jobs(index).cfg;
    current.datasets=double(datasets); current.starts=double(starts);
    current.methods=methods;
    current.safeguard_decrease_fraction=double(theta);
    current.source_class_dir=source; current.share_source_instances=true;
    current.resume=true; current.store_trace_factors=false;
    current.experiment='reviewer4_guard_ablation_v1';
    current.study_ablation_name=name;
    current.check_interval=q_values(1);
    case_folder=fullfile(destination,current.study_case_tag);
    off_dir=fullfile(case_folder,'off');
    jobs(end+1,1)=make_job(current,false,q_values(1),'off',off_dir,off_dir); %#ok<AGROW>
    for q=q_values
        mode=sprintf('on_q%03d',q);
        jobs(end+1,1)=make_job(current,true,q,mode, ...
            fullfile(case_folder,mode),off_dir); %#ok<AGROW>
    end
end
count=0; cap_hours=0;
for k=1:numel(jobs)
    cfg=jobs(k).cfg;
    runs=cfg.datasets*cfg.starts*numel(cfg.methods);
    count=count+runs; cap_hours=cap_hours+runs*cfg.max_time/3600;
end
plan=struct('schema','reference_dominating_guard_ablation_v1', ...
    'stage','safeguard_ablation','study_name',template.study_name, ...
    'parent_study_directory',template.parent_study_directory, ...
    'selection_name',template.selection_name,'ablation_name',name, ...
    'root_directory',destination,'stage_directory',destination, ...
    'protocol',template.protocol,'case_ids',template.case_ids, ...
    'q_values',q_values,'datasets',double(datasets),'starts',double(starts), ...
    'safeguard_decrease_fraction',double(theta), ...
    'requested_methods_by_case',template.methods_by_case, ...
    'methods_by_case',mapping,'excluded_methods_by_case',excluded, ...
    'jobs',jobs,'cfgs',{{jobs.cfg}},'required_bases',{{'AHALS'}}, ...
    'nominal_result_count',count,'planned_solver_runs',count, ...
    'nominal_cap_hours',cap_hours, ...
    'input_policy','Import exact screen tensors and initial factors; recompute every solver result.', ...
    'selection_policy','AHALS-Halpern-only on/off ablation; original per-case method lists are not changed.', ...
    'quality_policy','Paired KKT successes and jointly successful time ratios; all finite in-budget quality endpoints.');
% Only scientific/configuration identity is frozen here. Runtime provenance
% (source signatures and source manifest hashes) is added by the executor.
plan.identity=struct('schema',plan.schema,'parent_study_directory',plan.parent_study_directory, ...
    'selection_name',plan.selection_name,'ablation_name',plan.ablation_name, ...
    'root_directory',plan.root_directory,'protocol',plan.protocol, ...
    'requested_methods_by_case',plan.requested_methods_by_case, ...
    'case_ids',plan.case_ids,'q_values',plan.q_values,'datasets',plan.datasets, ...
    'starts',plan.starts,'safeguard_decrease_fraction',plan.safeguard_decrease_fraction, ...
    'jobs',plan.jobs);
end

function job=make_job(cfg,guarded,q,mode,directory,off_dir)
cfg.halpern_safeguard=logical(guarded); cfg.check_interval=double(q);
% Preserve the historical ref1 tag for theta=1; other fixed fractions
% have their own descriptive tag. The manifest also freezes the exact value.
theta_tag=['ref',strrep(strrep(sprintf('%.15g',cfg.safeguard_decrease_fraction),'.','p'),'-','m')];
cfg.suite=['safeguard_ablation_',cfg.study_case_tag,'_',mode,'_',theta_tag];
cfg.output_dir=directory; cfg=r4a_options(cfg);
specs=repmat(r4a_method_spec(cfg.methods{1}),1,numel(cfg.methods));
for j=1:numel(cfg.methods), specs(j)=r4a_method_spec(cfg.methods{j}); end
cfg.method_specs=specs;
job=job_template(); job.key=[cfg.study_case_tag,'_',mode,'_',theta_tag];
job.case_id=cfg.study_case_id; job.case_tag=cfg.study_case_tag;
job.mode=mode; job.cfg=cfg; job.source_dir=cfg.source_class_dir;
job.off_dir=off_dir;
end

function job=job_template()
job=struct('key','','case_id',0,'case_tag','','mode','','cfg',struct(), ...
    'source_dir','','off_dir','','operation','solve','reuse_methods',{{}});
end

function result=value(s,name,fallback)
if isfield(s,name), result=s.(name); else, result=fallback; end
end

function positive_integer(x,name)
validateattributes(x,{'numeric'},{'real','finite','scalar','integer','positive'},mfilename,name);
end

function result=text_value(x,name,allow_empty)
assert((ischar(x) && (isrow(x) || isempty(x))) || ...
    (isstring(x) && isscalar(x)),'R4U:GuardAblationText', ...
    '%s must be one text value.',name);
result=char(x);
assert(allow_empty || ~isempty(result),'R4U:GuardAblationText','%s must not be empty.',name);
end
