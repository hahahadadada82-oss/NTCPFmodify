function report = resume_inner_10x5(action,old_selection,new_selection)
%RESUME_INNER_10X5 Continue the C04 unchecked inner study on exactly 10x5 pairs.
% Place this file beside run_experiments.m in the ORIGINAL running checkout.
% resume_inner_10x5('plan')  validates inputs and prints missing-run counts.
% resume_inner_10x5          imports compatible completed runs, then solves.
% Repeating the same command resumes the new 10x5 destination. No original
% manifest or result is changed. Do not rebuild native hooks before reuse.
% The optional original 0.1 screening subset is analyzed without solving.
if nargin<1 || isempty(action), action='run'; end
if nargin<2 || isempty(old_selection), old_selection='noisy_dense_methods_v1'; end
if nargin<3 || isempty(new_selection), new_selection='noisy_dense_methods_inner10x5_v1'; end
action=valid_text(action); old_selection=valid_text(old_selection);
new_selection=valid_text(new_selection);
assert(any(strcmp(action,{'plan','run'})),'Use action ''plan'' or ''run''.');
for x={old_selection,new_selection}
    assert(~isempty(regexp(x{1},'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
        'Selection names must contain only letters, digits, underscores and hyphens.');
end
assert(~strcmpi(old_selection,new_selection),'Use a new output selection name.');
root=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(root,'r4u_run_class1.m')) && isfile(fullfile(root,'r4u_run_study.m')), ...
    'Place this file in the original repository root.');
addpath(root,'-begin'); addpath(fullfile(root,'allatonce'),'-begin');
assert(same_path(r4a_setup(),root),'Another repository is active on the MATLAB path.');
assert(same_path(which('r4u_run_class1'),fullfile(root,'r4u_run_class1.m')), ...
    'Another solver driver is active on the MATLAB path.');
base=fullfile(root,'allatonce','results','selected');
old_root=fullfile(base,old_selection); new_root=fullfile(base,new_selection);
stage='04_inner_off'; old_stage=fullfile(old_root,stage);
old_manifest=fullfile(old_stage,'stage_manifest.mat');
assert(isfile(old_manifest),'Missing original inner stage manifest: %s',old_manifest);
loaded=load(old_manifest,'plan'); plan=loaded.plan;
assert(strcmp(plan.stage,'inner') && strcmp(plan.selection_name,old_selection) && ...
    same_path(plan.root_directory,old_root) && same_path(plan.stage_directory,old_stage) && ...
    isfield(plan,'unchecked_supplement') && plan.unchecked_supplement, ...
    'The original stage is not the expected unchecked inner selection.');
assert(isfield(plan,'methods_by_case') && isfield(plan.methods_by_case,'C04'), ...
    'The original selection must have a complete C04 method list.');
case_tag='C04_dense_high_noisy_R5'; deltas=[.3,.01,1e-4]; datasets=10; starts=5;
methods=plan.methods_by_case.C04;
assert(isequal(methods,{'AHALS-HA-R-AF','AHALS-HFB-E-AF','HER'}), ...
    'The saved C04 method list differs from the intended three methods.');
is_c04=[plan.jobs.case_id]==4;
is_delta=reshape(arrayfun(@(j)j.cfg.inner_tolerance==.3,plan.jobs),1,[]);
base_job=find(is_c04 & is_delta);
assert(isscalar(base_job),'Exactly one original C04 inner=0.3 job is required.');
template=plan.jobs(base_job); original_cfg=template.cfg;
assert(original_cfg.datasets==10 && original_cfg.starts==10 && ...
    strcmp(original_cfg.study_case_tag,case_tag) && ~original_cfg.halpern_safeguard && ...
    strcmp(original_cfg.acceptance,'always') && isequal(original_cfg.methods,methods), ...
    'Expected the original 10x10 unchecked C04 inner=0.3 job.');
screen=fullfile(plan.parent_study_directory,'01_screen',case_tag);
assert(same_path(template.source_dir,screen) && same_path(original_cfg.source_class_dir,screen), ...
    'The original job does not use the recorded C04 screening input bank.');
screen_manifest=fullfile(screen,'manifest.mat');
assert(isfile(screen_manifest),'Missing original screen manifest: %s',screen_manifest);
screen_saved=load(screen_manifest,'cfg','source_signature','engine_signature');
assert(all(isfield(screen_saved,{'cfg','source_signature','engine_signature'})), ...
    'The original screen lacks experiment provenance.');
sc=screen_saved.cfg;
assert(sc.datasets>=datasets && sc.starts>=starts && isequaln(sc.cases,original_cfg.cases) && ...
    sc.seed==original_cfg.seed && sc.xi==original_cfg.xi && ...
    sc.normalize_data==original_cfg.normalize_data && all(ismember(methods,sc.methods)), ...
    'The old screen does not contain the required paired inputs and methods.');
screen_hash=rr2_file_sha256(screen_manifest);
protocol_file=fullfile(plan.parent_study_directory,'study_protocol.mat');
assert(isfile(protocol_file),'The original parent study protocol is missing.');
saved_protocol=load(protocol_file,'protocol');
assert(isequaln(saved_protocol.protocol,plan.protocol),'The original parent protocol changed.');
% Only AHALS/HER are needed. Never rebuild native solvers as a side effect.
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k});
    assert(any(strcmp(spec.base_method,{'AHALS','HER'})),'Unexpected external solver family.');
end
r4a_dependencies(methods,true);
source_signature=r4a_source_signature(root);
driver_signature=struct('schema','explicit_method_driver_v1', ...
    'source_file','r4u_run_class1.m', ...
    'source_sha256',rr2_file_sha256(fullfile(root,'r4u_run_class1.m')));
engine_signature=struct('matlab_version',version,'platform',computer, ...
    'GN',struct(),'LBFGSB',struct());
identity=struct('source_signature',source_signature,'driver_signature',driver_signature, ...
    'engine_signature',engine_signature,'screen',screen,'screen_hash',screen_hash);
% Reuse the recorded job/configuration rather than reconstructing scientific
% parameters from launcher defaults. Only output path and subset size change.
jobs=repmat(template,numel(deltas),1); origins=cell(size(deltas));
for k=1:numel(deltas)
    delta=deltas(k); tag=number_tag(delta); cfg=original_cfg;
    cfg.inner_tolerance=delta; cfg.datasets=datasets; cfg.starts=starts; cfg.resume=true;
    cfg.output_dir=fullfile(new_root,stage,['delta_',tag],case_tag);
    job=template; job.cfg=cfg; job.reuse_dir=''; job.reuse_methods={}; job.dependency='';
    job.key=sprintf('%s_q%d_inner%s_guard0',cfg.suite,cfg.check_interval,tag);
    jobs(k)=job;
    origins{k}=fullfile(old_stage,['delta_',tag],case_tag);
end
plan.jobs=jobs; plan.cfgs={jobs.cfg}; plan.case_ids=4;
plan.root_directory=new_root; plan.selection_name=new_selection;
plan.stage_directory=fullfile(new_root,stage);
plan.nominal_result_count=datasets*starts*numel(methods)*numel(deltas);
plan.required_bases={'AHALS','HER'};
% Check every existing source/target manifest before writing a single file.
source_exists=false(size(deltas)); target_exists=false(size(deltas));
for k=1:numel(deltas)
    source_file=fullfile(origins{k},'manifest.mat'); cfg=jobs(k).cfg;
    if isfile(source_file)
        validate_manifest(source_file,cfg,identity,true); source_exists(k)=true;
    else
        assert(isempty(dir(fullfile(origins{k},'runs','*.mat'))), ...
            'Existing original records have no manifest: %s',origins{k});
    end
    target_file=fullfile(cfg.output_dir,'manifest.mat');
    if isfile(target_file)
        validate_manifest(target_file,cfg,identity,false); target_exists(k)=true;
    end
    if isfolder(fullfile(cfg.output_dir,'runs'))
        validate_target_names(cfg);
    end
end
assert(source_exists(1),'The original inner=0.3 experiment has no saved manifest.');
% Load one authoritative tensor/initial set at a time. Every reusable run
% must match its actual screen instance and initial factors exactly.
records=cell(size(deltas)); counts=zeros(numel(deltas),3);
for k=1:numel(deltas), records{k}=empty_records(); end
fprintf('\nVerifying C04 first-five-start records against the original screen bank.\n');
for d=1:datasets
    input_name=sprintf('c01_d%03d.mat',d);
    [input,input_file]=r4a_load_instance(fullfile(screen,'instances',input_name));
    assert(isequal(size(input.Y),sc.cases.dims),'Screen instance has wrong dimensions.');
    canonical_hash=rr2_file_sha256(input_file);
    for k=1:numel(deltas)
        cfg=jobs(k).cfg;
        for folder={origins{k},cfg.output_dir}
            f=fullfile(folder{1},'instances',input_name);
            if isfile(f)
                [other,resolved]=r4a_load_instance(f);
                assert(strcmp(canonical_hash,rr2_file_sha256(resolved)) || ...
                    (isequaln(other.Y,input.Y) && isequaln(other.Utrue,input.Utrue) && ...
                    isequaln(other.generation,input.generation)), ...
                    'An existing instance differs from the original screen: %s',f);
                clear other;
            end
        end
    end
    clear input;
    for j=1:starts
        id=sprintf('c01_d%03d_i%03d',d,j);
        U0=screen_initial(screen,sc,id,d,j);
        for k=1:numel(deltas)
            cfg=jobs(k).cfg; old=origins{k}; new=cfg.output_dir;
            for folder={old,new}
                f=fullfile(folder{1},'initials',[id,'.mat']);
                if isfile(f)
                    initial=load(f,'U0','init_seed');
                    assert(isfield(initial,'init_seed') && initial.init_seed==pair_seed(cfg,d,j) && ...
                        isfield(initial,'U0') && isequaln(initial.U0,U0), ...
                        'Saved initial factors differ from the screen: %s',f);
                end
            end
            for m=1:numel(methods)
                method=methods{m}; filename=run_name(id,method);
                source=fullfile(old,'runs',filename); target=fullfile(new,'runs',filename);
                has_source=isfile(source); has_target=isfile(target);
                if has_source
                    assert(source_exists(k),'Unowned source result: %s',source);
                    assert(isfile(fullfile(old,'instances',input_name)), ...
                        'Original result has no saved instance: %s',source);
                    validate_result(source,cfg,method,d,j,U0);
                end
                if has_target
                    validate_result(target,cfg,method,d,j,U0);
                    if ~target_exists(k) || ~isfile(fullfile(new,'instances',input_name))
                        % Preseeded copies may precede creation of their instance
                        % references when the first resumed run is interrupted.
                        assert(has_source && strcmp(rr2_file_sha256(target),rr2_file_sha256(source)), ...
                            'Unowned target record is not an exact reusable source copy: %s',target);
                    end
                    counts(k,1)=counts(k,1)+1;
                elseif has_source
                    records{k}(end+1,1)=struct('source',source,'destination',target, ...
                        'sha256',rr2_file_sha256(source),'problem_id',id,'method',method); %#ok<AGROW>
                    counts(k,2)=counts(k,2)+1;
                else
                    counts(k,3)=counts(k,3)+1;
                end
            end
        end
    end
    fprintf('  Verified d%03d (%d/%d instances).\n',d,d,datasets);
end
for k=1:numel(deltas)
    fprintf('inner=%g: %d retained, %d exact copies, %d new solver runs.\n', ...
        deltas(k),counts(k,1),counts(k,2),counts(k,3));
end
plan.planned_solver_runs=sum(counts(:,3));
plan.nominal_cap_hours=plan.planned_solver_runs*original_cfg.max_time/3600;
fprintf('Total new solver runs: %d; total cap-hours: %.2f.\n', ...
    plan.planned_solver_runs,plan.nominal_cap_hours);
fprintf('Original data and results remain in %s\nNew subset results: %s\n',old_root,new_root);
report=struct('plan',plan,'counts',counts,'columns',{{'retained','imported','new_runs'}});
if strcmp(action,'plan'), return; end
% Persist exact copy origins separately; leave source and target solver
% manifests to the original driver. Interrupted imports can be restarted.
for k=1:numel(deltas)
    directory=jobs(k).cfg.output_dir;
    if ~isfolder(fullfile(directory,'runs')), mkdir(fullfile(directory,'runs')); end
    ledger=fullfile(directory,'subset_import.mat');
    entry=struct('schema','inner_paired_subset_import_v1','source_manifest', ...
        fullfile(origins{k},'manifest.mat'),'screen_manifest',screen_manifest, ...
        'screen_hash',screen_hash,'source_signature',source_signature, ...
        'engine_signature',engine_signature,'driver_signature',driver_signature, ...
        'datasets',1:datasets,'starts',1:starts,'methods',{methods}, ...
        'delta',deltas(k),'records',records{k});
    if isfile(ledger)
        previous=load(ledger,'entry'); old_entry=previous.entry;
        assert(isequaln(rmfield(old_entry,'records'),rmfield(entry,'records')), ...
            'Existing import ledger belongs to another source or configuration.');
        entry.records=[old_entry.records;entry.records];
        [~,keep]=unique({entry.records.destination},'stable'); entry.records=entry.records(keep);
    end
    temp=[ledger,'.partial.mat']; save(temp,'entry','-v7'); publish(temp,ledger,true);
    for j=1:numel(records{k})
        rec=records{k}(j);
        assert(strcmp(rr2_file_sha256(rec.source),rec.sha256), ...
            'Source result changed during import: %s',rec.source);
        exact_copy(rec.source,rec.destination,rec.sha256);
    end
end
settings=struct('study_stage','inner','study_inner_safeguard',false,'action','resume');
report.run=r4u_run_study(settings,root,plan);
% An analysis-only 0.1 view contains copies of the exact selected screen
% results. It cannot be resumed as a solver job and never recomputes 0.1.
try
    report.screen_reference=screen_reference(plan,screen_saved,identity,screen,datasets,starts,methods);
catch exception
    warning('R4U:ScreenReference','The new solver results are saved, but the optional 0.1 analysis failed: %s', ...
        exception.message);
    report.screen_reference=struct('status','unavailable','error',exception.message);
end
end

function validate_manifest(filename,cfg,identity,allow_larger)
old=load(filename,'cfg','signature','source_signature','driver_signature','engine_signature','source');
required={'cfg','signature','source_signature','driver_signature','engine_signature','source'};
assert(all(isfield(old,required)),'Incomplete result manifest: %s',filename);
assert(strcmp(old.source_signature,identity.source_signature), ...
    ['Source signature differs: %s. Use the ORIGINAL running checkout and its existing ', ...
    'native binaries, without source cleanup or rebuilding.'],filename);
assert(isequaln(old.driver_signature,identity.driver_signature) && ...
    isequaln(old.engine_signature,identity.engine_signature), ...
    'Original driver or MATLAB environment differs: %s',filename);
assert(isequaln(old.signature,rmfield(old.cfg,{'output_dir','resume'})), ...
    'Inconsistent saved configuration identity: %s',filename);
assert(same_path(old.cfg.output_dir,fileparts(filename)), ...
    'Saved job was moved from its original output directory: %s',filename);
if allow_larger
    assert(old.cfg.datasets>=cfg.datasets && old.cfg.starts>=cfg.starts, ...
        'Old manifest lacks the selected pairs: %s',filename);
    fields={'output_dir','resume','datasets','starts'};
else
    fields={'output_dir','resume'};
end
assert(isequaln(rmfield(old.cfg,fields),rmfield(cfg,fields)), ...
    'Saved numerical settings differ, other than the permitted pair subset: %s',filename);
assert(isfield(old.source,'directory') && isfield(old.source,'manifest_sha256') && ...
    same_path(old.source.directory,identity.screen) && ...
    strcmp(old.source.manifest_sha256,identity.screen_hash), ...
    'The original imported input manifest changed: %s',filename);
end

function U0=screen_initial(screen,cfg,id,d,j)
candidates=dir(fullfile(screen,'runs',[id,'_*.mat']));
candidates=candidates(~contains({candidates.name},'.partial.'));
assert(~isempty(candidates),'No complete screen record supplies U0 for %s.',id);
[~,order]=sort({candidates.name}); candidate=candidates(order(1));
loaded=load(fullfile(candidate.folder,candidate.name),'result'); result=loaded.result;
assert(isfield(result,'U0') && strcmp(result.problem_id,id) && ...
    result.dataset==d && result.start==j && result.class_id==1 && ...
    any(strcmp(cfg.methods,result.method)) && strcmp(candidate.name,run_name(id,result.method)), ...
    'Invalid screen initial record: %s',candidate.name);
U0=result.U0;
assert(iscell(U0) && numel(U0)==numel(cfg.cases.dims),'Invalid number of initial factor matrices.');
for n=1:numel(U0)
    A=U0{n}; assert(isnumeric(A) && isreal(A) && ...
        isequal(size(A),[cfg.cases.dims(n),cfg.cases.rank]) && ...
        all(isfinite(A(:))) && all(A(:)>=0),'Invalid screen initial factors: %s.',id);
end
f=fullfile(screen,'initials',[id,'.mat']);
if isfile(f)
    initial=load(f,'U0','init_seed');
    assert(isequaln(initial.U0,U0) && initial.init_seed==pair_seed(cfg,d,j), ...
        'Screen initial metadata differs: %s',f);
end
end

function validate_result(filename,cfg,method,d,j,U0)
loaded=load(filename,'result'); assert(isfield(loaded,'result'),'Missing result: %s',filename);
r=loaded.result; id=sprintf('c01_d%03d_i%03d',d,j);
required={'method','problem_id','dataset','start','class_id','data_seed','init_seed', ...
    'xi','spec','U0','inner_tolerance','halpern_safeguard','acceptance_mode','stopping', ...
    'trace','metrics','details','work','runtime','status','base_method','normY2'};
assert(isstruct(r) && isscalar(r) && all(isfield(r,required)), ...
    'Incomplete compact result: %s',filename);
spec=r4a_method_spec(method);
assert(strcmp(r.method,method) && strcmp(r.base_method,spec.base_method) && ...
    strcmp(r.problem_id,id) && r.dataset==d && r.start==j && r.class_id==1 && ...
    r.data_seed==pair_seed(cfg,d,0) && r.init_seed==pair_seed(cfg,d,j) && ...
    r.xi==cfg.xi && isequaln(r.spec,cfg.cases) && isequaln(r.U0,U0), ...
    'Result identity or input differs: %s',filename);
assert(r.inner_tolerance==cfg.inner_tolerance && ~r.halpern_safeguard && ...
    strcmp(r.acceptance_mode,'always') && strcmp(r.stopping.rule,cfg.stopping_rule) && ...
    r.stopping.tolerance==cfg.stop_tolerance && ...
    r.details.requested_max_time==cfg.max_time, ...
    'Saved solver settings differ: %s',filename);
assert(all(isfield(r.trace,{'t','iter','fit','F','kkt_rel','is_accepted'})) && ...
    ~isempty(r.trace.t) && all(structfun(@(v)numel(v)==numel(r.trace.t), ...
    struct('iter',r.trace.iter,'fit',r.trace.fit,'F',r.trace.F, ...
    'kkt_rel',r.trace.kkt_rel,'is_accepted',r.trace.is_accepted))), ...
    'Incomplete trace for %s.',filename);
end

function validate_target_names(cfg)
files=dir(fullfile(cfg.output_dir,'runs','*.mat'));
files=files(~contains({files.name},'.partial.'));
allowed=cell(cfg.datasets*cfg.starts*numel(cfg.methods),1); p=0;
for d=1:cfg.datasets
    for j=1:cfg.starts
        id=sprintf('c01_d%03d_i%03d',d,j);
        for k=1:numel(cfg.methods), p=p+1; allowed{p}=run_name(id,cfg.methods{k}); end
    end
end
assert(all(ismember({files.name},allowed)), ...
    'Target contains runs outside the exact 10x5 subset: %s',cfg.output_dir);
end

function report=screen_reference(plan,saved,identity,screen,datasets,starts,methods)
cfg=saved.cfg; cfg.datasets=datasets; cfg.starts=starts; cfg.methods=methods;
assert(~cfg.halpern_safeguard && cfg.inner_tolerance==.1, ...
    'The saved screen is not an unchecked inner=0.1 reference.');
solver_cfg=plan.jobs(1).cfg;
fields={'xi','normalize_data','seed','max_iters','max_time','stop_tolerance', ...
    'kkt_target','stopping_rule','inner_iters','check_interval'};
for k=1:numel(fields)
    f=fields{k}; assert(isequaln(cfg.(f),solver_cfg.(f)),'Screen reference protocol differs: %s',f);
end
cfg.method_specs=repmat(r4a_method_spec(methods{1}),1,numel(methods));
for k=1:numel(methods), cfg.method_specs(k)=r4a_method_spec(methods{k}); end
cfg.output_dir=fullfile(plan.stage_directory,'screen_reference_0p1_analysis_only',cfg.study_case_tag);
records=empty_records();
for d=1:datasets
    for j=1:starts
        id=sprintf('c01_d%03d_i%03d',d,j); U0=screen_initial(screen,saved.cfg,id,d,j);
        for k=1:numel(methods)
            method=methods{k}; f=run_name(id,method);
            src=fullfile(screen,'runs',f); dst=fullfile(cfg.output_dir,'runs',f);
            assert(isfile(src),'Missing screen reference result: %s',src);
            validate_result(src,cfg,method,d,j,U0);
            records(end+1,1)=struct('source',src,'destination',dst, ...
                'sha256',rr2_file_sha256(src),'problem_id',id,'method',method); %#ok<AGROW>
        end
    end
end
validate_target_names(cfg);
ledger=fullfile(cfg.output_dir,'screen_reference_provenance.mat');
reference=struct('schema','analysis_only_screen_subset_v1','original_manifest', ...
    fullfile(screen,'manifest.mat'),'manifest_sha256',identity.screen_hash, ...
    'source_signature',saved.source_signature,'engine_signature',saved.engine_signature, ...
    'current_source_signature',identity.source_signature,'datasets',1:datasets, ...
    'starts',1:starts,'records',records, ...
    'same_source',strcmp(saved.source_signature,identity.source_signature), ...
    'same_matlab_environment',strcmp(saved.engine_signature.matlab_version,identity.engine_signature.matlab_version) && ...
    strcmp(saved.engine_signature.platform,identity.engine_signature.platform));
manifest=fullfile(cfg.output_dir,'manifest.mat');
if isfile(manifest)
    assert(isfile(ledger),'Existing reference folder is not an analysis-only view.');
    old=load(ledger,'reference'); assert(isequaln(old.reference,reference),'The saved reference view changed.');
    vars=who('-file',manifest);
    assert(~ismember('signature',vars),'Do not use a solver output directory for this reference view.');
end
if ~isfolder(fullfile(cfg.output_dir,'runs')), mkdir(fullfile(cfg.output_dir,'runs')); end
for k=1:numel(records)
    exact_copy(records(k).source,records(k).destination,records(k).sha256);
end
% r4a_analyze only requires cfg; deliberately omit a solver resume signature.
analysis_only=true; %#ok<NASGU>
save(ledger,'reference','-v7'); save(manifest,'cfg','analysis_only','-v7');
r4a_analyze(cfg.output_dir);
report=struct('status','available','directory',cfg.output_dir,'same_source',reference.same_source);
% Only combine historical 0.1 into timing-sensitive aggregate if its recorded
% source and environment are compatible. Separate original plots remain usable.
if reference.same_source && reference.same_matlab_environment
    reference_job=plan.jobs(1); reference_job.cfg=cfg; reference_job.key='inner_screen_reference_0p1';
    combined=plan; combined.jobs(end+1,1)=reference_job;
    combined.stage_directory=fullfile(plan.stage_directory,'summary_with_screen_reference');
    report.summary=r4a_study_analyze(combined);
else
    warning('R4U:ScreenReferenceSource', ...
        ['Saved 0.1 screening results use another source/environment identity. ', ...
        'Their exact 50-pair figures are separate; the combined timing summary is not generated.']);
end
fprintf('Analysis-only inner=0.1 reference: %s\n',cfg.output_dir);
end

function records=empty_records()
records=repmat(struct('source','','destination','','sha256','','problem_id','','method',''),0,1);
end

function exact_copy(source,destination,hash)
if isfile(destination)
    assert(strcmp(rr2_file_sha256(destination),hash),'Existing copy differs: %s',destination); return;
end
assert(strcmp(rr2_file_sha256(source),hash),'Source result changed: %s',source);
temp=[destination,'.partial.mat'];
[ok,msg]=copyfile(source,temp,'f'); assert(ok,'Copy failed: %s',msg);
assert(strcmp(rr2_file_sha256(temp),hash),'Copied bytes differ: %s',source);
publish(temp,destination,false);
end

function publish(temp,destination,replace)
if ~replace, assert(~isfile(destination),'Unexpected concurrent result: %s',destination); end
[ok,msg]=movefile(temp,destination,'f'); assert(ok,'Publish failed: %s',msg);
end

function id=run_name(pair,method)
id=[pair,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat'];
end

function seed=pair_seed(cfg,d,j)
seed=cfg.seed+100000*cfg.cases.id+1000*d+j;
end

function tag=number_tag(x)
tag=strrep(strrep(sprintf('%.12g',x),'.','p'),'-','m');
end

function yes=same_path(a,b)
a=char(java.io.File(char(a)).getCanonicalPath()); b=char(java.io.File(char(b)).getCanonicalPath());
if ispc, yes=strcmpi(a,b); else, yes=strcmp(a,b); end
end

function value=valid_text(value)
assert(ischar(value) || (isstring(value) && isscalar(value)),'Use text scalar arguments.');
value=char(value); assert(isrow(value) && ~isempty(value),'Use nonempty text scalar arguments.');
end
