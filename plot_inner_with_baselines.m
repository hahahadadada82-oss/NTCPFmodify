function report = plot_inner_with_baselines(action,case_ids,selection_names)
%PLOT_INNER_WITH_BASELINES Add GN/L-BFGS-B to stored unchecked inner studies.
% Place in the repository root (the original results and solver checkout).
%   plot_inner_with_baselines('plan')             % read-only inventory
%   plot_inner_with_baselines('plot')             % strict existing-baseline reuse
%   plot_inner_with_baselines('plot_historical')  % explicit mixed-version view
%   plot_inner_with_baselines('rerun')            % GN/L-BFGS-B once per case
% Optional case_ids: 2, 4, or [2 4]. Optional selection name(s) in this
% order. Both cases default to the original complete 10x10 selection.
% An alternative saved selection must be chosen explicitly. The original
% runs/manifests are never edited.
if nargin<1 || isempty(action), action='plan'; end
if nargin<2 || isempty(case_ids), case_ids=[2 4]; end
if nargin<3, selection_names={}; end
action=char(action); assert(any(strcmp(action,{'plan','plot','plot_historical','rerun'})), ...
    'Use plan, plot, plot_historical or rerun.');
assert(isnumeric(case_ids) && isvector(case_ids) && all(ismember(case_ids,[2 4])) && ...
    numel(unique(case_ids))==numel(case_ids),'Choose case IDs 2 and/or 4.');
if ischar(selection_names) || isstring(selection_names), selection_names=cellstr(selection_names); end
assert(iscell(selection_names) && (isempty(selection_names) || numel(selection_names)==numel(case_ids)), ...
    'Provide one selection name for each requested case.');
root=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(root,'allatonce','r4a_setup.m')),'Place this function in the repository root.');
addpath(root,'-begin'); addpath(fullfile(root,'allatonce'),'-begin');
assert(strcmp(r4a_setup(),root),'Another repository is active on the MATLAB path.');
base=fullfile(root,'allatonce','results'); controls={'GN','L-BFGS-B'};
deltas=[.3,.01,1e-4]; report=struct([]); plans=cell(1,numel(case_ids));
for c=1:numel(case_ids)
    id=case_ids(c); tag='C02_dense_low_noisy_R5';
    if id==4, tag='C04_dense_high_noisy_R5'; end
    if ~isempty(selection_names), candidates=selection_names(c);
    else, candidates={'noisy_dense_methods_v1'}; end
    [name,folders,saved]=find_study(base,candidates,tag,deltas);
    cfg=saved{1}.cfg;
    if isempty(selection_names)
        assert(cfg.datasets==10 && cfg.starts==10, ...
            'The default inner comparison requires complete 10x10 inputs for %s.',tag);
    end
    for k=1:numel(deltas)
        m=saved{k}; assert(m.cfg.inner_tolerance==deltas(k), ...
            'Unexpected inner tolerance in %s.',folders{k});
        assert(m.cfg.study_case_id==id && strcmp(m.cfg.study_case_tag,tag), ...
            'Unexpected case in %s.',folders{k});
        assert(~m.cfg.halpern_safeguard,'Expected an unchecked inner study.');
        same_protocol(m.cfg,cfg,true);
        assert(strcmp(m.source_signature,saved{1}.source_signature) && ...
            same_environment(m,saved{1}), ...
            'The three inner studies have different numerical sources/environments.');
        assert(strcmp(m.cfg.source_class_dir,cfg.source_class_dir), ...
            'The three tolerances do not use the same saved input bank.');
    end
    screen=cfg.source_class_dir;
    assert(isfile(fullfile(screen,'manifest.mat')), ...
        'Original screen input bank is unavailable: %s',screen);
    screen_saved=read_manifest(screen); same_protocol(screen_saved.cfg,cfg,false);
    assert(all(ismember(controls,screen_saved.cfg.methods)), ...
        'Original screen did not include GN and L-BFGS-B.');
    % Counts are inferred from the actual completed inner manifests; a 10x5
    % study may use the first five of the ten saved starts.
    complete=has_runs(screen,screen_saved.cfg,cfg.datasets,cfg.starts,controls);
    comparable=strcmp(screen_saved.source_signature,saved{1}.source_signature) && ...
        same_environment(screen_saved,saved{1}) && native_identity_recorded(screen_saved);
    fprintf('\n%s | %s | %d x %d = %d paired starts\n',tag,name,cfg.datasets,cfg.starts,cfg.datasets*cfg.starts);
    fprintf('  Selected tolerances: %s\n  Inner source: %s\n  Screen: %s\n', ...
        mat2str(deltas),saved{1}.source_signature,screen);
    fprintf('  Screen source: %s | complete controls: %d | matching recorded implementations/environment: %d\n', ...
        screen_saved.source_signature,complete,comparable);
    fprintf('  %d GN/L-BFGS-B results reused at each tolerance; rerun needs only %d solves total for this case.\n', ...
        2*cfg.datasets*cfg.starts,2*cfg.datasets*cfg.starts);
    fprintf('  Analysis destination: %s (separate strict/historical/rerun views)\n', ...
        fullfile(base,'inner_with_baselines',name,tag));
    if strcmp(action,'plot')
        assert(comparable,'R4U:InnerBaselineSource', ...
            ['Screen and inner source/engine provenance differs for %s. ', ...
            'Use rerun with the ORIGINAL inner checkout and native hooks, ', ...
            'or explicitly use plot_historical for a labelled descriptive view.'],tag);
        assert(complete,'R4U:InnerBaselineMissing','Screen control results are incomplete for %s.',tag);
    elseif strcmp(action,'plot_historical')
        assert(complete,'R4U:InnerBaselineMissing','Screen control results are incomplete for %s.',tag);
    end
    plans{c}=struct('id',id,'tag',tag,'name',name,'folders',{folders},'saved',{saved}, ...
        'screen',screen,'screen_saved',screen_saved,'comparable',comparable);
end
if strcmp(action,'plan')
    report=plans; fprintf('\nPlan only; no files written and no numerical solver ran.\n'); return;
end
% Validate all old inputs before solving or creating output files.
for c=1:numel(plans)
    p=plans{c}; methods=controls; if strcmp(action,'rerun'), methods={}; end
    validate_inputs(p.folders,p.saved,p.screen,p.screen_saved.cfg,methods);
end
if strcmp(action,'rerun')
    % Restore native dependencies with requirements BEFORE calling this mode.
    % The dependency check can materialize a missing generated hook; check
    % the recorded source after it, before invoking any numerical solver.
    r4a_dependencies(controls,true); current=r4a_source_signature(root);
    for c=1:numel(plans)
        m=plans{c}.saved{1};
        assert(strcmp(current,m.source_signature) && strcmp(version,m.engine_signature.matlab_version) && ...
            strcmp(computer,m.engine_signature.platform), 'R4U:InnerBaselineSource', ...
            'Restore the ORIGINAL inner-study checkout, native hook files and MATLAB environment before rerunning.');
    end
end
for c=1:numel(plans)
    p=plans{c}; cfg=p.saved{1}.cfg;
    destination=fullfile(base,'inner_with_baselines',p.name,p.tag);
    baseline=p.screen; baseline_saved=p.screen_saved;
    if strcmp(action,'rerun')
        baseline=fullfile(destination,'rerun_controls');
        control_cfg=cfg; control_cfg.methods=controls; control_cfg.resume=true;
        control_cfg.suite=['inner_baseline_once_',p.tag]; control_cfg.output_dir=baseline;
        control_cfg.source_class_dir=p.screen; control_cfg.share_source_instances=true;
        control_cfg.primary_outputs_only=true;
        r4u_run_class1(control_cfg);
        baseline_saved=read_manifest(baseline);
        assert(strcmp(baseline_saved.source_signature,p.saved{1}.source_signature) && ...
            same_environment(baseline_saved,p.saved{1}) && native_identity_recorded(baseline_saved), ...
            'New control runs lack matching source or engine provenance.');
        same_protocol(baseline_saved.cfg,cfg,false);
    end
    assert(has_runs(baseline,baseline_saved.cfg,cfg.datasets,cfg.starts,controls), ...
        'Control runs are incomplete in %s.',baseline);
    % Ensure the selected control result files themselves have exact U0 and
    % protocol metadata, not merely a matching seed or a matching filename.
    if strcmp(action,'rerun')
        validate_inputs(p.folders,p.saved,baseline,baseline_saved.cfg,controls);
    end
    comparable=strcmp(baseline_saved.source_signature,p.saved{1}.source_signature) && ...
        same_environment(baseline_saved,p.saved{1}) && native_identity_recorded(baseline_saved);
    historical=strcmp(action,'plot_historical');
    assert(historical || comparable,'Strict plots require matched source/engine provenance.');
    mode='strict'; if historical, mode='historical'; elseif strcmp(action,'rerun'), mode='rerun'; end
    view_root=fullfile(destination,mode);
    if historical
        warning('R4U:HistoricalView', ...
            'Historical comparison for %s: original per-source provenance retained; not a matched-version timing claim.',p.tag);
        if ~isfolder(view_root), mkdir(view_root); end
        f=fopen(fullfile(view_root,'HISTORICAL_COMPARISON.txt'),'w');
        assert(f>=0,'Cannot save historical comparison notice.');
        fprintf(f,'Historical descriptive comparison: original solver timings and source versions retained.\nDo not describe this view as newly run under one matched implementation.\n'); fclose(f);
    end
    jobs=repmat(struct('cfg',struct(),'operation','analysis_only'),numel(deltas),1);
    for k=1:numel(deltas)
        inner=p.saved{k}; view_cfg=inner.cfg;
        view_cfg.methods=unique([reshape(cellstr(string(view_cfg.methods)),1,[]),controls],'stable');
        specs=repmat(r4a_method_spec(view_cfg.methods{1}),1,numel(view_cfg.methods));
        for j=1:numel(specs), specs(j)=r4a_method_spec(view_cfg.methods{j}); end
        view_cfg.method_specs=specs;
        view_cfg.output_dir=fullfile(view_root,['delta_',number_tag(deltas(k))]);
        view_cfg.resume=false; view_cfg.primary_outputs_only=true; view_cfg.analysis_only=true;
        records=copy_plan(view_cfg,inner.cfg.methods,p.folders{k},baseline,controls);
        provenance=struct('schema','inner_baseline_analysis_view_v1','analysis_only',true, ...
            'matched_recorded_sources',comparable,'historical',historical, ...
            'inner_directory',p.folders{k},'baseline_directory',baseline, ...
            'inner_manifest_sha256',rr2_file_sha256(fullfile(p.folders{k},'manifest.mat')), ...
            'baseline_manifest_sha256',rr2_file_sha256(fullfile(baseline,'manifest.mat')), ...
            'inner_source_signature',inner.source_signature,'baseline_source_signature',baseline_saved.source_signature, ...
            'inner_engine_signature',inner.engine_signature,'baseline_engine_signature',baseline_saved.engine_signature, ...
            'baseline_inner_tolerance_not_used',true,'records',records);
        out=view_cfg.output_dir; if ~isfolder(fullfile(out,'runs')), mkdir(fullfile(out,'runs')); end
        manifest=fullfile(out,'manifest.mat');
        if isfile(manifest)
            old=load(manifest,'cfg','analysis_only','provenance');
            assert(isfield(old,'analysis_only') && old.analysis_only && ...
                isequaln(old.cfg,view_cfg) && isequaln(old.provenance,provenance), ...
                'Existing analysis view has another input/configuration: %s.',out);
        else
            assert(isempty(completed_names(out)), 'Unexpected old unowned runs in %s.',out);
            % No solver signature/source_signature at top level: this view
            % cannot be mistaken for a resumable native solver study.
            cfg_to_save=struct('cfg',view_cfg,'analysis_only',true,'provenance',provenance);
            save(manifest,'-struct','cfg_to_save','-v7');
        end
        names={records.name}; assert(all(ismember(completed_names(out),names)), ...
            'Unexpected extra completed run in the analysis view.');
        for j=1:numel(records)
            rec=records(j); exact_copy(rec.source,fullfile(out,'runs',rec.name),rec.sha256);
        end
        item=r4a_analyze(out);
        assert(item.coverage.complete_pairs==view_cfg.datasets*view_cfg.starts, ...
            'Analysis did not retain every paired start.');
        jobs(k).cfg=view_cfg;
    end
    % Analyse one case at a time; low/high have different method lists.
    plan=struct('stage','inner','stage_directory',view_root,'jobs',jobs);
    summary=r4a_study_analyze(plan);
    row=struct('case_id',p.id,'selection',p.name,'directory',view_root, ...
        'baseline_directory',baseline,'matched_sources',comparable,'historical',historical, ...
        'summary',summary);
    if isempty(report), report=row; else, report(end+1)=row; end %#ok<AGROW>
end
end

function [name,folders,saved]=find_study(base,candidates,tag,deltas)
for n=1:numel(candidates)
    name=char(candidates{n}); assert(~isempty(regexp(name,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
        'Invalid selection name.');
    folders=cell(size(deltas)); saved=cell(size(deltas)); complete=true;
    for j=1:numel(deltas)
        folders{j}=fullfile(base,'selected',name,'04_inner_off',['delta_',number_tag(deltas(j))],tag);
        if ~isfile(fullfile(folders{j},'manifest.mat')), complete=false; break; end
        saved{j}=read_manifest(folders{j}); cfg=saved{j}.cfg;
        if ~has_runs(folders{j},cfg,cfg.datasets,cfg.starts,cfg.methods), complete=false; break; end
    end
    if complete, return; end
end
error('No complete three-tolerance inner study was found for %s in %s.',tag,strjoin(candidates,', '));
end

function m=read_manifest(folder)
m=load(fullfile(folder,'manifest.mat'),'cfg','source_signature','engine_signature');
assert(all(isfield(m,{'cfg','source_signature','engine_signature'})) && ...
    isstruct(m.cfg) && isscalar(m.cfg) && ~isempty(m.source_signature) && ...
    all(isfield(m.engine_signature,{'matlab_version','platform'})), ...
    'Missing original solver provenance in %s.',folder);
end

function same_protocol(a,b,inner)
fields={'cases','seed','xi','normalize_data','max_time','max_iters','stop_tolerance', ...
    'kkt_target','stopping_rule','lbfgs_memory','cg_max_iters','cg_tol','max_total_iters'};
for i=1:numel(fields)
    f=fields{i}; assert(isfield(a,f) && isfield(b,f) && isequaln(a.(f),b.(f)), ...
        'Saved protocol differs in %s.',f);
end
assert(isequaln(optional(a,'gn_delta',[]),optional(b,'gn_delta',[])), ...
    'Saved GN initial trust radius differs.');
assert(~a.halpern_safeguard && ~b.halpern_safeguard && a.datasets>=b.datasets && a.starts>=b.starts, ...
    'Expected unchecked runs on a bank covering every requested start.');
if inner
    assert(a.datasets==b.datasets && a.starts==b.starts && isequal(a.methods,b.methods) && ...
        a.inner_iters==b.inner_iters && a.check_interval==b.check_interval, ...
        'Inner sweeps must contain the same methods, pairs and scan cap/window.');
end
end

function yes=same_environment(a,b)
yes=strcmp(a.engine_signature.matlab_version,b.engine_signature.matlab_version) && ...
    strcmp(a.engine_signature.platform,b.engine_signature.platform);
end

function yes=native_identity_recorded(m)
e=m.engine_signature;
yes=all(isfield(e,{'GN','LBFGSB'})) && isstruct(e.GN) && isstruct(e.LBFGSB) && ...
    all(isfield(e.GN,{'source_sha256','generated_sha256','kernel_files','kernel_sha256'})) && ...
    all(isfield(e.LBFGSB,{'binary_sha256','kernel_source_sha256','patched_source_sha256', ...
        'gateway_sha256','auxiliary_files','auxiliary_sha256'}));
if yes
    yes=~isempty(e.GN.source_sha256) && ~isempty(e.GN.generated_sha256) && ...
        ~isempty(e.GN.kernel_sha256) && ~isempty(e.LBFGSB.binary_sha256) && ...
        ~isempty(e.LBFGSB.kernel_source_sha256) && ~isempty(e.LBFGSB.patched_source_sha256) && ...
        ~isempty(e.LBFGSB.gateway_sha256) && ~isempty(e.LBFGSB.auxiliary_sha256);
end
end

function yes=has_runs(folder,cfg,D,S,methods)
methods=cellstr(string(methods)); expected=cell(1,D*S*numel(methods)); n=0;
for d=1:D
    for j=1:S
        id=pair_id(cfg,d,j);
        for m=1:numel(methods), n=n+1; expected{n}=run_name(id,methods{m}); end
    end
end
yes=all(ismember(expected,completed_names(folder)));
end

function names=completed_names(folder)
f=dir(fullfile(folder,'runs','*.mat')); f=f(~contains({f.name},'.partial.')); names={f.name};
end

function validate_inputs(folders,saved,reference,ref_cfg,control_methods)
cfg=saved{1}.cfg;
for d=1:cfg.datasets
    item=sprintf('c%02d_d%03d.mat',cfg.cases.id,d);
    a=r4a_load_instance(fullfile(reference,'instances',item));
    nY2=sum(a.Y(:).^2);
    for k=1:numel(folders)
        b=r4a_load_instance(fullfile(folders{k},'instances',item));
        assert(isequaln(a.Y,b.Y) && isequaln(a.Utrue,b.Utrue), ...
            'Actual tensor or true factors differ at dataset %d.',d);
        clear b;
    end
    clear a;
    for j=1:cfg.starts
        id=pair_id(cfg,d,j); U0=load_initial(reference,id);
        for k=1:numel(folders)
            assert(isequaln(load_initial(folders{k},id),U0),'Saved initial matrices differ: %s.',id);
            methods=cellstr(string(saved{k}.cfg.methods));
            for m=1:numel(methods)
                validate_run(folders{k},saved{k}.cfg,methods{m},d,j,U0,nY2,true);
            end
        end
        for m=1:numel(control_methods)
            validate_run(reference,ref_cfg,control_methods{m},d,j,U0,nY2,false);
        end
    end
end
fprintf('Verified exact tensor/truth/initial arrays and all relevant saved run metadata.\n');
end

function U=load_initial(folder,id)
path=fullfile(folder,'initials',[id,'.mat']);
if isfile(path), q=load(path,'U0'); U=q.U0; return; end
f=dir(fullfile(folder,'runs',[id,'_*.mat'])); f=f(~contains({f.name},'.partial.'));
assert(~isempty(f),'No actual saved initialization for %s.',id);
q=load(fullfile(f(1).folder,f(1).name),'result'); U=q.result.U0;
end

function validate_run(folder,cfg,method,d,j,U0,nY2,uses_inner)
id=pair_id(cfg,d,j); f=fullfile(folder,'runs',run_name(id,method));
q=load(f,'result'); r=q.result;
assert(strcmp(r.method,method) && strcmp(r.problem_id,id) && r.class_id==cfg.cases.id && ...
    r.dataset==d && r.start==j && r.xi==cfg.xi && isequaln(r.spec,cfg.cases) && ...
    isequaln(r.U0,U0) && abs(r.normY2-nY2)<=1e-11*max(1,abs(nY2)) && ...
    r.data_seed==cfg.seed+100000*cfg.cases.id+1000*d && ...
    r.init_seed==r.data_seed+j, 'Saved run identity or actual input differs: %s.',f);
spec=r4a_method_spec(method);
assert(strcmp(r.base_method,spec.base_method) && ~r.halpern_safeguard && ...
    strcmp(r.acceptance_mode,'always') && strcmp(r.stopping.rule,cfg.stopping_rule) && ...
    r.stopping.tolerance==cfg.stop_tolerance, 'Saved solver/stopping policy differs: %s.',f);
if uses_inner && ~any(strcmp(method,{'GN','L-BFGS-B'}))
    assert(r.inner_tolerance==cfg.inner_tolerance && r.details.requested_max_time==cfg.max_time, ...
        'Saved inner tolerance or budget differs: %s.',f);
end
assert(all(isfield(r.trace,{'t','iter','fit','F','kkt_rel','is_accepted'})) && ...
    ~isempty(r.trace.t),'Missing compact accepted-point trace: %s.',f);
end

function records=copy_plan(cfg,inner_methods,inner,baseline,controls)
records=repmat(struct('name','','source','','sha256',''),0,1);
for d=1:cfg.datasets
    for j=1:cfg.starts
        id=pair_id(cfg,d,j);
        for m=1:numel(cfg.methods)
            method=cfg.methods{m}; source=inner;
            if any(strcmp(method,controls)), source=baseline;
            else, assert(any(strcmp(method,inner_methods)),'Unexpected method.'); end
            name=run_name(id,method); path=fullfile(source,'runs',name);
            records(end+1,1)=struct('name',name,'source',path,'sha256',rr2_file_sha256(path)); %#ok<AGROW>
        end
    end
end
end

function exact_copy(source,dest,hash)
if isfile(dest)
    assert(strcmp(rr2_file_sha256(dest),hash),'Existing copy differs: %s.',dest); return;
end
temp=[dest,'.partial.mat']; [ok,msg]=copyfile(source,temp,'f'); assert(ok,'%s',msg);
assert(strcmp(rr2_file_sha256(temp),hash),'Copied run differs from its source.');
[ok,msg]=movefile(temp,dest); assert(ok,'%s',msg);
end

function id=pair_id(cfg,d,j)
id=sprintf('c%02d_d%03d_i%03d',cfg.cases.id,d,j);
end
function name=run_name(id,method)
name=[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat'];
end
function t=number_tag(v)
t=strrep(strrep(sprintf('%.12g',v),'.','p'),'-','m');
end
function v=optional(s,name,dflt)
v=dflt; if isfield(s,name), v=s.(name); end
end
