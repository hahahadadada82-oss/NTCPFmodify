function plan = r4a_study_plan(s,root)
%R4A_STUDY_PLAN Build the common paper case definitions without solving.
% Follow-up method lists and input banks are set by run_paper_experiments.
if nargin<2 || isempty(root), root=fileparts(fileparts(mfilename('fullpath'))); end
r4a_setup();
assert(isstruct(s) && isscalar(s),'R4A:StudySettings','Supply one settings structure.');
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
cfg.seed=value(s,'seed',1);
validateattributes(cfg.seed,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
cfg.xi=value(s,'xi',1e-30); cfg.normalize_data=logical_scalar(value(s,'normalize_data',false),'normalize_data');
validateattributes(cfg.xi,{'numeric'},{'real','finite','scalar','positive'});
cfg.max_iters=value(s,'max_iters',1000); cfg.max_time=value(s,'max_time',600);
validateattributes(cfg.max_time,{'numeric'},{'real','finite','scalar','positive'});
cfg.stop_tolerance=value(s,'kkt_tolerance',1e-6); cfg.kkt_target=cfg.stop_tolerance;
validateattributes(cfg.stop_tolerance,{'numeric'},{'real','finite','scalar','positive'});
cfg.inner_tolerance=value(s,'inner_tolerance',0.1); cfg.inner_iters=value(s,'inner_iters',500);
validateattributes(cfg.inner_tolerance,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
positive_integer(cfg.inner_iters,'inner_iters');
cfg.check_interval=value(s,'check_interval',5); positive_integer(cfg.check_interval,'check_interval');
cfg.safeguard_decrease_fraction=value(s,'safeguard_decrease_fraction',0.1);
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
jobs=repmat(struct('cfg',struct()),numel(requested),1);
for k=1:numel(requested)
    c=case_cfg(cfg,requested(k),cfg.cases.rank,zero_fraction,noisy_levels,noise_distribution);
    c.methods=screen; c.halpern_safeguard=false;
    c.suite=['screen_',c.study_case_tag];
    c.output_dir=fullfile(stage_root,c.study_case_tag);
    c.source_class_dir=''; c.share_source_instances=false;
    jobs(k).cfg=r4a_options(c);
end
plan=struct('jobs',jobs);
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
