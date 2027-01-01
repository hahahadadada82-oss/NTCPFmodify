function [outdir,plan] = r4u_rerun_guarded_paired(old_dir,new_dir,opts)
%R4U_RERUN_GUARDED_PAIRED Rerun ONLY Halpern-AHALS variants with safeguard.
%   [outdir,plan] = r4u_rerun_guarded_paired(old_dir,new_dir,opts)
% Place at repository root. old_dir: completed unchecked r4u_run_class1
% study. new_dir: separate output path. No baseline is recomputed or copied.
% opts.action = 'plan' | 'new' | 'resume' (default 'plan')
% opts.methods = {} (all saved AHALS-Halpern variants), or selected exact IDs
% opts.check_interval = 5 (q, default old interval if recorded)
% opts.theta = 0.1 (fraction of safeguarded reference decrease in (0,1])
% Every new solver run receives the original stored Y,Utrue,U0. The only
% solver-policy changes are safeguard, q and theta. A source-code/version
% mismatch warns and remains documented; it is NOT an exact timing-control
% experiment unless implementations/environment match. Resume is strict.
% Use the companion offline plotting function to combine old controls,
% old unchecked variants and new guarded variants without rewriting them.
if nargin<3 || isempty(opts), opts=struct(); end
assert(isstruct(opts)&&isscalar(opts)&&all(ismember(fieldnames(opts), ...
    {'action','methods','check_interval','theta'})), ...
    'Only options action, methods, check_interval and theta are accepted.');
repo=fileparts(mfilename('fullpath'));
addpath(fullfile(repo,'revision')); addpath(fullfile(repo,'allatonce'));
assert(exist('r4a_setup','file')==2,'Install this file at the current repository root.');
root=r4a_setup();
old_dir=canonical(old_dir); outdir=canonical(new_dir);
assert(~same_or_under(outdir,old_dir), ...
    'Choose a separate new directory, not the unchecked study or one of its subdirectories.');
old_manifest=fullfile(old_dir,'manifest.mat');
assert(isfile(old_manifest),'Select the actual unchecked case folder containing manifest.mat: %s',old_dir);
old=load(old_manifest,'cfg','source_signature','engine_signature','environment');
assert(isfield(old,'cfg')&&isscalar(old.cfg),'The source manifest does not contain cfg.');
cfg=old.cfg;
assert(all(isfield(cfg,{'cases','methods','datasets','starts','seed','xi', ...
    'max_iters','max_time','stop_tolerance','kkt_target','stopping_rule', ...
    'inner_iters','inner_tolerance','normalize_data','halpern_safeguard'})), ...
    'This script requires the manifest format of run_experiments / r4u_run_class1.');
assert(isscalar(cfg.cases)&&cfg.cases.id==1&&numel(cfg.cases.dims)==3, ...
    'Select a single synthetic Class-1-style case folder, not a multi-case study root.');
assert(~cfg.halpern_safeguard,'The comparison source must be the original unchecked study.');
assert(isfield(cfg.cases,'noise_levels')&&isfield(cfg.cases,'rank')&&isfield(cfg.cases,'collinearity'), ...
    'Source is missing the saved synthetic problem parameters.');
assert(strcmp(cfg.stopping_rule,'projected_kkt_relative_v1')&& ...
    cfg.stop_tolerance>0&&cfg.kkt_target==cfg.stop_tolerance, ...
    'Source must use the common regularized KKT stopping rule.');
assert(isscalar(cfg.max_time)&&isfinite(cfg.max_time)&&cfg.max_time>0&&cfg.xi>0, ...
    'A finite positive common time budget and fixed xi>0 are required.');
assert(isscalar(cfg.datasets)&&cfg.datasets>=1&&cfg.datasets==fix(cfg.datasets)&& ...
    isscalar(cfg.starts)&&cfg.starts>=1&&cfg.starts==fix(cfg.starts), ...
    'Invalid source pair counts.');
assert(~option(cfg,'store_trace_factors',false)&&option(cfg,'trace_objective',true), ...
    'Use the standard compact timed scalar-trace study as the source.');

action=lower(char(string(option(opts,'action','plan'))));
assert(any(strcmp(action,{'plan','new','resume'})),'Use action plan, new or resume.');
q=option(opts,'check_interval',option(cfg,'check_interval',5));
theta=option(opts,'theta',0.1);
validateattributes(q,{'numeric'},{'real','finite','scalar','integer','positive'});
assert(q<=double(intmax('int32')),'check_interval is too large.');
validateattributes(theta,{'numeric'},{'real','finite','scalar','>',0,'<=',1});
oldmethods=cellstr(string(cfg.methods(:))).';
assert(~isempty(oldmethods)&&numel(unique(oldmethods))==numel(oldmethods),'Invalid source method list.');
oldspecs=repmat(r4a_method_spec(oldmethods{1}),1,numel(oldmethods));
for k=1:numel(oldmethods), oldspecs(k)=r4a_method_spec(oldmethods{k}); end
available={oldspecs([oldspecs.is_halpern]&strcmp({oldspecs.base_method},'AHALS')).id};
requested=option(opts,'methods',{});
if isempty(requested), requested=available; end
requested=cellstr(string(requested(:))).';
assert(~isempty(requested),'No saved Halpern-AHALS variants were selected.');
methods=cell(size(requested));
for k=1:numel(requested)
    x=r4a_method_spec(requested{k});
    assert(x.is_halpern&&strcmp(x.base_method,'AHALS')&&any(strcmp(available,x.id)), ...
        'Select only a saved Halpern-AHALS configuration: %s',requested{k});
    methods{k}=x.id;
end
assert(numel(unique(methods))==numel(methods),'Select each Halpern method only once.');
controls={'AHALS','HER','GN','L-BFGS-B'};
assert(all(ismember(controls,oldmethods)), ...
    'The requested comparison needs the original AHALS, HER, GN and L-BFGS-B results.');
required=unique([controls,methods],'stable');
spec=cfg.cases;

% Clone the original problem and all numerical settings; only switch guard
% policy, output bookkeeping, and the list of new accelerated methods.
cfg.methods=methods;
specs=repmat(r4a_method_spec(methods{1}),1,numel(methods));
for k=1:numel(methods), specs(k)=r4a_method_spec(methods{k}); end
cfg.method_specs=specs;
cfg.halpern_safeguard=true; cfg.acceptance='periodic_window';
cfg.check_interval=double(q); cfg.safeguard_decrease_fraction=double(theta);
cfg.window_reference='certified_pg'; % AHALS adapter uses exact-column scan.
cfg.source_class_dir=old_dir; cfg.share_source_instances=true;
cfg.output_dir=outdir; cfg.resume=strcmp(action,'resume');
cfg=r4a_options(cfg);
signature=rmfield(cfg,{'output_dir','resume'});
plan=struct('old_dir',old_dir,'new_dir',outdir,'cfg',cfg,'methods',{methods}, ...
    'baseline_methods',{controls},'paired_starts',cfg.datasets*cfg.starts, ...
    'new_runs',cfg.datasets*cfg.starts*numel(methods),'action',action);
fprintf('\nGuarded paired rerun: dim %s, R=%d, %s c=%.6g.\n', ...
    mat2str(spec.dims),spec.rank,r4_collinearity_mode(spec),spec.collinearity);
fprintf('Original noise=%s, inner tol=%.8g, inner cap=%g, seed=%g, KKT=%.3g, max iter=%g, max time=%g s.\n', ...
    mat2str(spec.noise_levels),cfg.inner_tolerance,cfg.inner_iters,cfg.seed, ...
    cfg.kkt_target,cfg.max_iters,cfg.max_time);
if isfield(spec,'noise_distribution'), fprintf('Original noise distribution: %s.\n',spec.noise_distribution); end
fprintf('Original xi=%.3g, normalize_data=%d. New safeguard q=%d, theta=%.8g (exact-column scan).\n', ...
    cfg.xi,cfg.normalize_data,q,theta);
fprintf('%d instances x %d starts x %d GUARDED variants = %d new solver runs (cap sum %.2f h).\n', ...
    cfg.datasets,cfg.starts,numel(methods),plan.new_runs,plan.new_runs*cfg.max_time/3600);
fprintf('No new runs of AHALS/HER/GN/L-BFGS-B. Their existing results stay in the old study.\n');
fprintf('Selected methods:\n'); disp(methods(:));
fprintf('Old: %s\nNew: %s\n',old_dir,outdir);
% All old input files and compared records must exist before a solver starts.
check_files(old_dir,cfg,required);
if strcmp(action,'plan')
    fprintf('Plan only: no solver, data writes, or native MEX checks. Exact U0 and saved metadata will be verified before a new/resume run.\n');
    return;
end
manifest=fullfile(outdir,'manifest.mat');
if strcmp(action,'new')
    assert(~isfolder(outdir)&&~isfile(outdir), ...
        'New output path already exists; choose another directory or resume a matching rerun.');
else
    assert(isfile(manifest),'No guarded rerun manifest found for resume: %s',manifest);
end

% AHALS only: no Tensorlab or L-BFGS-B dependencies/native compilation.
helpers={'r4a_load_instance','r4a_save_instance_reference','r4a_attach_factor_recovery','r4a_run_block'};
for k=1:numel(helpers)
    assert(exist(helpers{k},'file')==2,'Current cleanup solver is required; missing %s.',helpers{k});
end
dependencies=r4a_dependencies(methods,true);
engine_signature=struct('matlab_version',dependencies.matlab_version, ...
    'platform',dependencies.platform,'GN',struct(),'LBFGSB',struct());
source_signature=r4a_source_signature(root);
old_signature=option(old,'source_signature','');
old_env=option(old,'environment',struct());
old_engine=option(old,'engine_signature',struct());
old_matlab=option(old_engine,'matlab_version',option(old_env,'matlab',''));
old_platform=option(old_engine,'platform',option(old_env,'computer',''));
source_match=~isempty(old_signature)&&strcmp(old_signature,source_signature);
environment_match=~isempty(old_matlab)&&~isempty(old_platform)&& ...
    strcmp(old_matlab,version)&&strcmp(old_platform,computer);
if ~source_match
    warning('R4U:GuardPairedSource', ...
        ['Old solver source signature is missing/different. Exact data, U0 and settings ' ...
         'will be paired, but a pure safeguard-only timing/trajectory claim needs matching numerical sources.']);
end
if ~environment_match
    warning('R4U:GuardPairedEnvironment', ...
        'Old MATLAB/platform differs or is unrecorded; historical timing comparison is descriptive.');
end
fprintf('Validating exact saved tensor/initial identities and compared old run metadata...\n');
source=inspect_bank(old_dir,cfg,required);
paired_provenance=struct('schema','r4u_paired_guard_v1','old_directory',old_dir, ...
    'old_manifest_sha256',source.manifest_sha256, ...
    'old_source_signature',old_signature,'new_source_signature',source_signature, ...
    'source_signature_matches',source_match,'old_matlab_version',old_matlab, ...
    'old_platform',old_platform,'new_matlab_version',version,'new_platform',computer, ...
    'environment_matches',environment_match,'baseline_methods',{controls}, ...
    'old_semantics','unchecked','new_semantics','periodic exact-column safeguard', ...
    'check_interval',double(q),'theta',double(theta), ...
    'old_environment',old_env,'old_engine_signature',old_engine, ...
    'policy','Exact saved input arrays and old options; original results are read-only. No old timing is copied into new run files.');
if strcmp(action,'resume')
    old_new=load(manifest,'signature','source_signature','engine_signature','source','paired_provenance');
    assert(all(isfield(old_new,{'signature','source_signature','engine_signature','source','paired_provenance'})), ...
        'This output directory is not a saved guarded-paired rerun.');
    assert(isequaln(old_new.signature,signature)&&strcmp(old_new.source_signature,source_signature)&& ...
        isequaln(old_new.engine_signature,engine_signature)&&isequaln(old_new.source,source)&& ...
        isequaln(old_new.paired_provenance,paired_provenance), ...
        'Output configuration, source bank, or solver implementation changed; use a new directory.');
else
    mkdir(outdir);
    for sub={'runs','initials','instances'}, mkdir(fullfile(outdir,sub{1})); end
    environment=struct('matlab',version,'computer',computer,'packages',ver, ...
        'created',datestr(now,30));
    tmp=[manifest,'.partial.mat'];
    save(tmp,'cfg','signature','source_signature','source','environment', ...
        'specs','dependencies','engine_signature','paired_provenance','-v7');
    movefile(tmp,manifest,'f');
end

% Keep the calling MATLAB session RNG unchanged. Match the original paired
% runner's deterministic ordering scheme; the initial factors are never
% regenerated. Only selected Halpern variants are dispatched.
prev_rng=rng; restore_rng=onCleanup(@()rng(prev_rng)); %#ok<NASGU>
for d=1:cfg.datasets
    old_instance=source.instance_files{d};
    [data,resolved]=r4a_load_instance(old_instance);
    assert(strcmp(rr2_file_sha256(resolved),source.resolved_instance_sha256{d}), ...
        'Original tensor file changed after validation; aborting.');
    instance=fullfile(outdir,'instances',sprintf('c%02d_d%03d.mat',spec.id,d));
    if ~isfile(instance)
        provenance=struct('mode','imported','file',old_instance, ...
            'sha256',source.instance_sha256{d},'resolved_sha256',source.resolved_instance_sha256{d});
        tmp=[instance,'.partial.mat'];
        % Link the resolved authoritative tensor, not a relative reference chain.
        r4a_save_instance_reference(tmp,resolved,data.generation,provenance);
        movefile(tmp,instance,'f');
    else
        [~,dest_resolved]=r4a_load_instance(instance);
        assert(strcmp(rr2_file_sha256(dest_resolved),source.resolved_instance_sha256{d}), ...
            'Existing guarded-study tensor is not the original source tensor.');
    end
    Utrue=data.Utrue;
    problem=r4_problem(data.Y,spec.rank,cfg.xi);
    clear data
    data_seed=cfg.seed+100000*spec.id+1000*d;
    for j=1:cfg.starts
        id=sprintf('c%02d_d%03d_i%03d',spec.id,d,j);
        init_seed=data_seed+j;
        initial_file=source.initial_files{d,j};
        assert(strcmp(rr2_file_sha256(initial_file),source.initial_sha256{d,j}), ...
            'Original initial factor file changed after validation.');
        original_initial=load(initial_file,'U0','init_seed'); U0=original_initial.U0;
        assert(original_initial.init_seed==init_seed,'Original initialization metadata differs.');
        r4_validate_start(U0,problem);
        initfile=fullfile(outdir,'initials',[id,'.mat']);
        if isfile(initfile)
            retained=load(initfile,'U0','init_seed');
            assert(isequaln(retained.U0,U0)&&retained.init_seed==init_seed, ...
                'Guarded-study starting factors differ from the original pairing.');
        else
            provenance=struct('mode','imported','file',initial_file, ...
                'sha256',source.initial_sha256{d,j});
            tmp=[initfile,'.partial.mat'];
            save(tmp,'U0','init_seed','provenance','-v7'); movefile(tmp,initfile,'f');
        end
        rng(init_seed+50000000,'twister'); order=randperm(numel(specs));
        for k=order
            method=specs(k);
            filename=runfile(outdir,id,method.id);
            if isfile(filename)
                assert(strcmp(action,'resume'),'Unexpected output run already exists: %s',filename);
                kept=load(filename,'result'); result=kept.result;
                validate_record(result,cfg,id,d,j,method.id,U0,problem.normY2,true);
                clear kept result
                continue;
            end
            fprintf('%s | %s [guard q=%d, theta=%.8g]\n',id,method.id,q,theta);
            result=r4a_run_block(problem,U0,cfg,method);
            result.method=method.id; result.method_spec=method;
            result.base_method=method.base_method; result.halpern_method=method.halpern_method;
            result.problem_id=id; result.class_id=spec.id; result.dataset=d; result.start=j;
            result.data_seed=data_seed; result.init_seed=init_seed; result.U0=U0;
            result.spec=spec; result.xi=cfg.xi; result.normY2=problem.normY2;
            result=r4a_attach_factor_recovery(result,Utrue,cfg.max_time);
            validate_record(result,cfg,id,d,j,method.id,U0,problem.normY2,true);
            tmp=[filename,'.partial.mat']; r4_save_result(tmp,result); movefile(tmp,filename,'f');
            clear result
        end
    end
    clear problem Utrue
end
fprintf('\nGuarded runs saved: %s\nOriginal controls and unchecked variants were unchanged.\n',outdir);
end

function check_files(old_dir,cfg,required)
for d=1:cfg.datasets
    assert(isfile(fullfile(old_dir,'instances',sprintf('c%02d_d%03d.mat',cfg.cases.id,d))), ...
        'Missing original instance %d.',d);
    for j=1:cfg.starts
        id=sprintf('c%02d_d%03d_i%03d',cfg.cases.id,d,j);
        assert(isfile(fullfile(old_dir,'initials',[id,'.mat'])),'Missing original initialization %s.',id);
        for k=1:numel(required)
            file=runfile(old_dir,id,required{k});
            assert(isfile(file),'Source comparison is incomplete: %s',file);
        end
    end
end
end

function source=inspect_bank(old_dir,cfg,required)
source=struct('directory',old_dir, ...
    'manifest_sha256',rr2_file_sha256(fullfile(old_dir,'manifest.mat')), ...
    'mode','import_exact_saved_instances_and_initials', ...
    'instance_files',{cell(cfg.datasets,1)}, ...
    'instance_sha256',{cell(cfg.datasets,1)}, ...
    'resolved_instance_sha256',{cell(cfg.datasets,1)}, ...
    'initial_files',{cell(cfg.datasets,cfg.starts)}, ...
    'initial_sha256',{cell(cfg.datasets,cfg.starts)}, ...
    'compared_methods',{required}, ...
    'compared_run_sha256',{cell(cfg.datasets,cfg.starts,numel(required))});
spec=cfg.cases;
for d=1:cfg.datasets
    f=fullfile(old_dir,'instances',sprintf('c%02d_d%03d.mat',spec.id,d));
    [data,resolved]=r4a_load_instance(f);
    assert(isnumeric(data.Y)&&isreal(data.Y)&&~issparse(data.Y)&& ...
        isequal(size(data.Y),spec.dims)&&all(isfinite(data.Y(:))), ...
        'Original instance does not match its manifest dimensions/data type.');
    Y=double(data.Y); normY2=sum(Y(:).^2);
    assert(iscell(data.Utrue)&&numel(data.Utrue)==3&&isfinite(normY2),'Invalid saved instance/truth factors.');
    for n=1:3
        A=data.Utrue{n};
        assert(isnumeric(A)&&isreal(A)&&isequal(size(A),[spec.dims(n),spec.rank])&& ...
            all(isfinite(A(:)))&&all(A(:)>=0),'Invalid original truth-factor matrix.');
    end
    source.instance_files{d}=f; source.instance_sha256{d}=rr2_file_sha256(f);
    if same_or_under(resolved,f)
        source.resolved_instance_sha256{d}=source.instance_sha256{d};
    else
        source.resolved_instance_sha256{d}=rr2_file_sha256(resolved);
    end
    clear data Y
    data_seed=cfg.seed+100000*spec.id+1000*d;
    for j=1:cfg.starts
        id=sprintf('c%02d_d%03d_i%03d',spec.id,d,j);
        f=fullfile(old_dir,'initials',[id,'.mat']);
        initial=load(f,'U0','init_seed');
        assert(isfield(initial,'U0')&&isfield(initial,'init_seed')&& ...
            initial.init_seed==data_seed+j&&iscell(initial.U0)&&numel(initial.U0)==3, ...
            'Original initialization metadata mismatches %s.',id);
        U0=initial.U0;
        for n=1:3
            A=U0{n};
            assert(isnumeric(A)&&isreal(A)&&isequal(size(A),[spec.dims(n),spec.rank])&& ...
                all(isfinite(A(:)))&&all(A(:)>=0),'Invalid original starting factors at %s.',id);
        end
        source.initial_files{d,j}=f; source.initial_sha256{d,j}=rr2_file_sha256(f);
        for k=1:numel(required)
            filename=runfile(old_dir,id,required{k});
            old=load(filename,'result');
            assert(isfield(old,'result'),'Missing old result variable for %s / %s.',id,required{k});
            validate_record(old.result,cfg,id,d,j,required{k},U0,normY2,false);
            source.compared_run_sha256{d,j,k}=rr2_file_sha256(filename);
            clear old
        end
    end
end
end

function validate_record(r,cfg,id,d,j,method,U0,normY2,guarded)
assert(isstruct(r)&&isscalar(r)&&all(isfield(r,{'method','problem_id','dataset', ...
    'start','class_id','U0','xi','normY2','stopping','trace'})), ...
    'Malformed result for %s / %s.',id,method);
assert(strcmp(r.method,method)&&strcmp(r.problem_id,id)&&r.dataset==d&&r.start==j&& ...
    r.class_id==cfg.cases.id&&isequaln(r.U0,U0)&&isequaln(r.xi,cfg.xi)&& ...
    abs(r.normY2-normY2)<=1e-10*max(1,abs(normY2)), ...
    'Saved result or exact paired initialization mismatch for %s / %s.',id,method);
expected_data_seed=cfg.seed+100000*cfg.cases.id+1000*d;
if isfield(r,'data_seed'), assert(r.data_seed==expected_data_seed,'Saved data seed differs at %s.',id); end
if isfield(r,'init_seed'), assert(r.init_seed==expected_data_seed+j,'Saved initial seed differs at %s.',id); end
assert(isfield(r.stopping,'rule')&&isfield(r.stopping,'tolerance')&& ...
    strcmp(r.stopping.rule,cfg.stopping_rule)&&r.stopping.tolerance==cfg.stop_tolerance, ...
    'Saved stopping rule differs for %s / %s.',id,method);
assert(all(isfield(r.trace,{'t','iter','fit','F','kkt_rel','is_accepted'})), ...
    'Missing actual accepted-point scalar history for %s / %s.',id,method);
if guarded
    assert(isfield(r,'halpern_safeguard')&&r.halpern_safeguard&& ...
        strcmp(r.acceptance_mode,'periodic_window')&&strcmp(r.window_reference,'exact_column_scan')&& ...
        isfield(r,'details')&&isfield(r.details,'check_interval')&& ...
        r.details.check_interval==cfg.check_interval&&isfield(r,'safeguard_decrease_fraction')&& ...
        r.safeguard_decrease_fraction==cfg.safeguard_decrease_fraction, ...
        'Guarded run policy differs for %s / %s.',id,method);
else
    assert(~isfield(r,'halpern_safeguard')||~r.halpern_safeguard, ...
        'Original run is unexpectedly safeguarded: %s / %s.',id,method);
end
end

function value=option(s,name,fallback)
value=fallback; if isfield(s,name), value=s.(name); end
end

function f=runfile(directory,id,method)
f=fullfile(directory,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
end

function p=canonical(p)
p=char(string(p)); assert(~isempty(strtrim(p)),'Supply a nonempty directory path.');
p=char(java.io.File(p).getCanonicalPath());
end

function yes=same_or_under(a,b)
if ispc, a=lower(a); b=lower(b); end
yes=strcmp(a,b)||startsWith(a,[b,filesep]);
end
