function plan = r4a_study_plan(s,root)
%R4A_STUDY_PLAN Read-only configuration builder for the six paper cases.
% Planning does not build a native interface or write experiment files.
if nargin<2 || isempty(root), root=fileparts(fileparts(mfilename('fullpath'))); end
r4a_setup();
assert(isstruct(s) && isscalar(s),'R4A:StudySettings','Supply one settings structure.');
stage=lower(char(value(s,'study_stage','screen')));
assert(strcmp(stage,'screen'),'R4A:StudyStage','This helper builds the paper screen configurations.');
name=char(value(s,'study_name','paper_revision_6classes_v1'));
assert(~isempty(regexp(name,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'R4A:StudyName','study_name must contain only letters, digits, underscore or hyphen.');
base=char(value(s,'study_root',''));
if isempty(base), base=fullfile(root,'allatonce','results','studies');
elseif ~java.io.File(base).isAbsolute(), base=fullfile(root,base); end
study_root=fullfile(base,name);
stage_root=fullfile(study_root,'01_screen');
defaults=r4a_class1_config('paper');
cfg=defaults;
cfg.cases.dims=reshape(value(s,'dims',[200 200 200]),1,[]);
cfg.cases.rank=value(s,'rank',5);
validateattributes(cfg.cases.dims,{'numeric'},{'real','finite','vector','numel',3,'integer','positive'});
positive_integer(cfg.cases.rank,'rank');
assert(all(cfg.cases.dims>=cfg.cases.rank),'R4A:StudyRank','Every dimension must be at least rank.');
cfg.datasets=value(s,'datasets',10); cfg.starts=value(s,'starts',10);
positive_integer(cfg.datasets,'datasets'); positive_integer(cfg.starts,'starts');
assert(cfg.starts<1000,'R4A:StudyStarts','starts must be below 1000 for distinct paired seeds.');
cfg.seed=value(s,'seed',35512);
validateattributes(cfg.seed,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
cfg.xi=value(s,'xi',1e-30); cfg.normalize_data=logical_scalar(value(s,'normalize_data',false),'normalize_data');
validateattributes(cfg.xi,{'numeric'},{'real','finite','scalar','positive'});
cfg.max_iters=value(s,'max_iters',1000); cfg.max_time=value(s,'max_time',60);
validateattributes(cfg.max_time,{'numeric'},{'real','finite','scalar','positive'});
cfg.stop_tolerance=value(s,'kkt_tolerance',1e-6); cfg.kkt_target=cfg.stop_tolerance;
validateattributes(cfg.stop_tolerance,{'numeric'},{'real','finite','scalar','positive'});
cfg.inner_tolerance=value(s,'inner_tolerance',0.1); cfg.inner_iters=value(s,'inner_iters',500);
validateattributes(cfg.inner_tolerance,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
positive_integer(cfg.inner_iters,'inner_iters');
cfg.check_interval=value(s,'check_interval',5); positive_integer(cfg.check_interval,'check_interval');
cfg.safeguard_decrease_fraction=value(s,'safeguard_decrease_fraction',1);
cfg.window_reference='certified_pg';
cfg.gap_fraction=value(s,'gap_fraction',1e-4); cfg.recovery_threshold=value(s,'recovery_threshold',1e-8);
cfg.lbfgs_memory=value(s,'lbfgs_memory',10); cfg.cg_max_iters=value(s,'cg_max_iters',15);
cfg.cg_tol=value(s,'cg_tol',1e-6);
if ~isempty(value(s,'max_total_iters',[])), cfg.max_total_iters=s.max_total_iters;
else, cfg.max_total_iters=100*(cfg.max_iters+1); end
if ~isempty(value(s,'gn_delta',[])), cfg.gn_delta=s.gn_delta; end
cfg.trace=true; cfg.trace_objective=true; cfg.store_trace_factors=false;
cfg.primary_outputs_only=true;
cfg.resume=true; cfg.share_source_instances=false; cfg.experiment='reviewer4_ordered_study_v1';
zero_fraction=value(s,'zero_fraction',0.8);
validateattributes(zero_fraction,{'numeric'},{'real','finite','scalar','>=',0,'<',1});
noisy_levels=reshape(value(s,'study_noisy_levels',[100*.1^2/(1+.1^2),0]),1,[]);
validateattributes(noisy_levels,{'numeric'},{'real','finite','vector','numel',2,'>=',0,'<',100});
assert(any(noisy_levels>0),'R4A:StudyNoise','Noisy classes need a nonzero study_noisy_levels entry.');
noise_distribution=lower(char(value(s,'study_noise_distribution','gaussian')));
assert(any(strcmp(noise_distribution,{'gaussian','half-normal'})), ...
    'R4A:StudyNoise','Use gaussian or half-normal; the current Gaussian generator does not clip observations.');
controls={'AHALS','HER','GN','L-BFGS-B'};
include_hc=logical_scalar(value(s,'study_include_hc',true),'study_include_hc');
screen=r4a_method_ids({'AHALS'});
if include_hc, screen{end+1}='AHALS-HC-N-BF'; end
screen=unique([screen,controls],'stable');
requested=value(s,'study_case_ids',[]);
if isempty(requested), requested=1:6; end
validateattributes(requested,{'numeric'},{'real','finite','vector','integer','>=',1,'<=',6});
requested=unique(reshape(requested,1,[]),'stable');
ids=requested;
assert(~isempty(ids),'R4A:StudyCases','No cases selected for this stage.');
jobs=repmat(job_template(),0,1);
for id=ids
    current=case_cfg(cfg,id,cfg.cases.rank,zero_fraction,noisy_levels,noise_distribution);
    current.methods=screen; current.halpern_safeguard=false;
    jobs(end+1,1)=make_job(current,stage,stage_root,'','',{},''); %#ok<AGROW>
end
% This contract excludes manual selection, stage filters, and sensitivity
% grids. Every saved job separately freezes its complete solver settings.
protocol=struct('schema','reviewer4_six_class_protocol_v1', ...
    'dims',cfg.cases.dims,'rank',cfg.cases.rank,'datasets',cfg.datasets,'starts',cfg.starts, ...
    'seed',cfg.seed,'xi',cfg.xi,'normalize_data',cfg.normalize_data, ...
    'zero_fraction',zero_fraction,'noisy_levels',noisy_levels,'noise_distribution',noise_distribution, ...
    'collinearity',[.2 .95],'max_iters',cfg.max_iters,'max_time',cfg.max_time, ...
    'kkt_tolerance',cfg.stop_tolerance,'inner_tolerance',cfg.inner_tolerance, ...
    'inner_iters',cfg.inner_iters,'check_interval',cfg.check_interval, ...
    'lbfgs_memory',cfg.lbfgs_memory,'cg_max_iters',cfg.cg_max_iters,'cg_tol',cfg.cg_tol, ...
    'max_total_iters',cfg.max_total_iters,'gn_delta',value(cfg,'gn_delta',[]), ...
    'screen_methods',{screen});
bases={}; nominal=0; fresh=0;
for k=1:numel(jobs)
    if strcmp(jobs(k).operation,'median'), continue; end
    c=jobs(k).cfg; nominal=nominal+c.datasets*c.starts*numel(c.methods);
    fresh=fresh+c.datasets*c.starts*(numel(c.methods)-numel(jobs(k).reuse_methods));
    for j=1:numel(c.methods)
        spec=r4a_method_spec(c.methods{j}); bases{end+1}=spec.base_method; %#ok<AGROW>
    end
end
plan=struct('schema','reviewer4_ordered_study_v1','stage',stage,'study_name',name, ...
    'root_directory',study_root,'stage_directory',stage_root,'jobs',jobs, ...
    'cfgs',{{jobs.cfg}},'required_bases',{unique(bases,'stable')}, ...
    'protocol',protocol,'case_ids',ids,'nominal_result_count',nominal,'planned_solver_runs',fresh, ...
    'nominal_cap_hours',fresh*cfg.max_time/3600, ...
    'selection_policy','Manual selection after screen; no automatic winner.', ...
    'quality_policy','Raw unregularized endpoint objective; noisy cases additionally report factor recovery.');
end

function cfg=case_cfg(cfg,id,rank,zero_fraction,noisy,distribution)
labels={'dense_low_clean','dense_low_noisy','dense_high_clean', ...
    'dense_high_noisy','sparse_clean','sparse_noisy'};
cfg.cases.id=1; cfg.cases.rank=rank; cfg.cases.kind='dense';
cfg.cases.collinearity_mode='pairwise'; cfg.cases.collinearity=.2;
if ismember(id,[3 4]), cfg.cases.collinearity=.95; end
if id>=5, cfg.cases.kind='sparse'; cfg.cases.collinearity_mode='not_applicable'; cfg.cases.collinearity=NaN; end
cfg.cases.zero_fraction=zero_fraction; cfg.cases.noise_levels=[0 0];
if mod(id,2)==0, cfg.cases.noise_levels=noisy; end
cfg.cases.noise_distribution=distribution;
cfg.study_case_id=id; cfg.study_case_tag=sprintf('C%02d_%s_R%d',id,labels{id},rank);
cfg.cases.name=cfg.study_case_tag;
% Clean/noisy counterparts use the same latent-factor seed. Different
% methods/stages always reuse the actual saved Y/U0 within one condition.
cfg.seed=cfg.seed+1000000*(ceil(id/2)-1);
assert(cfg.seed+100000+1000*cfg.datasets+cfg.starts+50000000<2^32, ...
    'R4A:StudySeed','The requested seed range exceeds the twister seed range.');
end

function job=make_job(cfg,stage,parent,source,reuse_dir,reuse_methods,dependency)
cfg.methods=unique(cfg.methods,'stable'); cfg.suite=[stage,'_',cfg.study_case_tag];
cfg.output_dir=fullfile(parent,cfg.study_case_tag); cfg.source_class_dir=source;
cfg.share_source_instances=~isempty(source); cfg=r4a_options(cfg);
specs=repmat(r4a_method_spec(cfg.methods{1}),1,numel(cfg.methods));
for k=1:numel(specs), specs(k)=r4a_method_spec(cfg.methods{k}); end
cfg.method_specs=specs;
job=job_template(); job.cfg=cfg; job.case_id=cfg.study_case_id; job.case_tag=cfg.study_case_tag;
job.key=[cfg.suite,'_q',num2str(cfg.check_interval),'_inner',number_tag(cfg.inner_tolerance), ...
    '_guard',num2str(cfg.halpern_safeguard)];
job.source_dir=source; job.reuse_dir=reuse_dir; job.reuse_methods=reuse_methods;
job.dependency=dependency;
end

function job=job_template()
job=struct('key','','case_id',0,'case_tag','','operation','solve','cfg',struct(), ...
    'source_dir','','reuse_dir','','reuse_methods',{{}},'dependency','');
end

function result=value(s,name,fallback)
result=fallback; if isfield(s,name), result=s.(name); end
end

function positive_integer(x,name)
validateattributes(x,{'numeric'},{'real','finite','scalar','integer','positive'},mfilename,name);
end

function result=logical_scalar(x,name)
assert(isscalar(x) && (islogical(x) || (isnumeric(x) && isreal(x) && any(x==[0 1]))), ...
    'R4A:StudyFlag','%s must be true or false.',name);
result=logical(x);
end

function tag=number_tag(x)
tag=strrep(strrep(sprintf('%.12g',x),'.','p'),'-','m');
end
