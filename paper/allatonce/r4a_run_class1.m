function outdir = r4a_run_class1(cfg)
%R4A_RUN_CLASS1 Unified paired run for block and whole-variable algorithms.
% cfg.source_class_dir optionally imports its actual Y, Utrue and saved U0.
% Solver results are always recomputed into a new output directory.
root=r4a_setup();
if nargin<1 || isempty(cfg), cfg=r4a_class1_config('pilot'); end
assert(isstruct(cfg) && isscalar(cfg),'Supply one configuration struct.');
cfg=r4a_options(cfg);
assert(numel(cfg.cases)==1 && cfg.cases.id==1,'This entry point is for Class 1 only.');
collinearity_mode=r4_collinearity_mode(cfg.cases);
if strcmp(collinearity_mode,'pairwise')
    validateattributes(cfg.cases.collinearity,{'numeric'}, ...
        {'real','finite','scalar','>=',0,'<',1},mfilename,'collinearity');
end
assert(isfinite(cfg.max_time),'Use a finite shared time budget for this comparison.');
assert(isscalar(cfg.datasets) && cfg.datasets>=1 && fix(cfg.datasets)==cfg.datasets);
assert(isscalar(cfg.starts) && cfg.starts>=1 && fix(cfg.starts)==cfg.starts);
assert(cfg.stop_tolerance>0 && cfg.kkt_target==cfg.stop_tolerance, ...
    'Use the same positive KKT tolerance for online stopping and profiles.');
assert(~cfg.store_trace_factors, ...
    'Keep scalar traces here; a separate selected-method median study can store factor trajectories.');
if ~isfield(cfg,'source_class_dir'), cfg.source_class_dir=''; end
if ~isfield(cfg,'share_source_instances'), cfg.share_source_instances=false; end
assert(isscalar(cfg.share_source_instances) && ...
    (islogical(cfg.share_source_instances) || ...
    (isnumeric(cfg.share_source_instances) && isreal(cfg.share_source_instances) && ...
    any(cfg.share_source_instances==[0,1]))), ...
    'R4A:InstanceStorage','share_source_instances must be scalar true or false.');
if ischar(cfg.methods) || isstring(cfg.methods), cfg.methods=cellstr(cfg.methods); end
specs=repmat(r4a_method_spec(cfg.methods{1}),1,numel(cfg.methods));
for k=1:numel(specs), specs(k)=r4a_method_spec(cfg.methods{k}); end
cfg.methods={specs.id};
assert(numel(unique(cfg.methods))==numel(cfg.methods),'Repeated method configuration.');
if cfg.halpern_local_linesearch
    h=[specs.is_halpern];
    assert(any(h) && all(strcmp({specs(h).base_method},'AHALS')), ...
        'R4A:LocalLinesearchScope','Include at least one AHALS-H and no whole-variable H method for local line search.');
end
for name=unique({specs.base_method})
    assert(any(strcmp(cfg.methods,name{1})), ...
        'Include the unaccelerated %s control for its accelerated variants.',name{1});
end
cfg.method_specs=specs;
if any(ismember({specs.base_method},{'AHALS','HER'}))
    if ~isfield(cfg,'inner_iters'), cfg.inner_iters=500; end
    if ~isfield(cfg,'inner_tolerance'), cfg.inner_tolerance=0.1; end
    if ~isfield(cfg,'trace_objective'), cfg.trace_objective=true; end
    validateattributes(cfg.inner_tolerance,{'numeric'}, ...
        {'real','finite','scalar','>=',0,'<=',1},mfilename,'inner_tolerance');
end
dependencies=r4a_dependencies(cfg.methods,true);
engine_signature=engine_identity(dependencies);
source=inspect_source(cfg);
if isempty(cfg.output_dir)
    cfg.output_dir=fullfile(root,'allatonce','results', ...
        [cfg.suite,'_',datestr(now,'yyyymmdd_HHMMSS')]);
end
outdir=cfg.output_dir;
assert(isempty(cfg.source_class_dir) || ~same_directory(outdir,cfg.source_class_dir), ...
    'Use a NEW output directory. source_class_dir supplies inputs only.');
for sub={'','runs','instances','initials'}
    location=fullfile(outdir,sub{1});
    if ~exist(location,'dir'), mkdir(location); end
end
signature=rmfield(cfg,{'output_dir','resume'});
source_signature=r4a_source_signature(root);
manifest=fullfile(outdir,'manifest.mat');
if exist(manifest,'file')
    old=load(manifest,'signature','source_signature','source','engine_signature');
    assert(cfg.resume && isequaln(signature,old.signature), ...
        'R4A:ConfigurationChanged','This output directory has another configuration; use a new output_dir.');
    assert(strcmp(source_signature,old.source_signature), ...
        'R4A:SourceChanged','Extension/shared MATLAB sources changed. Use a new output_dir; do not mix implementations.');
    assert(isfield(old,'engine_signature') && isequaln(engine_signature,old.engine_signature), ...
        'R4A:EngineChanged','Compiled engine/Tensorlab hook identity changed. Use a new output_dir; do not mix native implementations.');
    assert(isequaln(source,old.source),'R4A:InputSourceChanged', ...
        'The imported source manifest changed; keep the recorded source or use a new output_dir.');
else
    environment=struct('matlab',version,'computer',computer,'packages',ver, ...
        'created',datestr(now,30));
    save(manifest,'cfg','signature','source_signature','source','environment', ...
        'specs','dependencies','engine_signature','-v7');
end
fprintf('Paired tensor [%d %d %d], rank %d, %s cosine target %.6g.\n', ...
    cfg.cases.dims,cfg.cases.rank,collinearity_mode,cfg.cases.collinearity);
if cfg.halpern_safeguard
    fprintf('Halpern acceptance: periodic window q=%d, theta=%.8g; full-variable reference=%s; KKT at every actual iterate.\n', ...
        cfg.check_interval,cfg.safeguard_decrease_fraction,cfg.window_reference);
    if any(strcmp({specs.base_method},'AHALS'))
        fprintf('AHALS-H preserves the original exact-column reference scan.\n');
    end
elseif cfg.halpern_local_linesearch
    if strcmp(cfg.local_linesearch_mode,'descent_budget')
        fprintf('Halpern acceptance: local descent_budget, theta=%g; periodic safeguard OFF. KKT at every actual iterate.\n', ...
            cfg.local_linesearch_decrease_fraction);
    else
        fprintf('Halpern acceptance: local minimum (quadratic minimizer); periodic safeguard OFF. KKT at every actual iterate.\n');
    end
else
    fprintf('Halpern acceptance: always (unchecked); KKT at every actual iterate.\n');
end
fprintf('%d paired starts x %d methods = %d runs; cap sum %.2f h.\n', ...
    cfg.datasets*cfg.starts,numel(specs),cfg.datasets*cfg.starts*numel(specs), ...
    cfg.datasets*cfg.starts*numel(specs)*cfg.max_time/3600);
spec=cfg.cases;
for d=1:cfg.datasets
    data_seed=cfg.seed+100000*spec.id+1000*d;
    instancefile=fullfile(outdir,'instances',sprintf('c%02d_d%03d.mat',spec.id,d));
    if exist(instancefile,'file')
        data=r4a_load_instance(instancefile);
        Y=data.Y; Utrue=data.Utrue; generation=data.generation;
    elseif isempty(cfg.source_class_dir)
        [Y,Utrue,generation]=r4_generate_case(spec,data_seed,cfg.normalize_data);
        provenance=struct('mode','generated','data_seed',data_seed);
        save(instancefile,'Y','Utrue','generation','provenance','-v7');
    else
        imported=fullfile(cfg.source_class_dir,'instances',sprintf('c%02d_d%03d.mat',spec.id,d));
        assert(exist(imported,'file')==2,'Missing original instance: %s.',imported);
        data=r4a_load_instance(imported);
        assert(all(isfield(data,{'Y','Utrue','generation'})),'Original instance lacks Y/Utrue/generation.');
        Y=data.Y; Utrue=data.Utrue; generation=data.generation;
        validate_imported_cosines(Utrue,spec);
        provenance=struct('mode','imported','file',imported,'sha256',rr2_file_sha256(imported));
        if cfg.share_source_instances
            r4a_save_instance_reference(instancefile,imported,generation,provenance);
        else
            save(instancefile,'Y','Utrue','generation','provenance','-v7');
        end
    end
    assert(isequal(size(Y),spec.dims),'Original tensor dimensions do not match Class 1.');
    problem=r4_problem(Y,spec.rank,cfg.xi);
    for j=1:cfg.starts
        id=sprintf('c%02d_d%03d_i%03d',spec.id,d,j);
        init_seed=data_seed+j;
        initfile=fullfile(outdir,'initials',[id,'.mat']);
        if exist(initfile,'file')
            initial=load(initfile,'U0','init_seed'); U0=initial.U0;
            assert(initial.init_seed==init_seed,'Initialization seed metadata changed.');
        elseif isempty(cfg.source_class_dir)
            rng(init_seed,'twister');
            U0=cell(1,3);
            for n=1:3, U0{n}=rand(spec.dims(n),spec.rank); end
            X0=tensorForm(spec.dims,U0{1},U0{2},U0{3});
            scale=(norm(Y(:))/max(norm(X0(:)),realmin))^(1/3);
            for n=1:3, U0{n}=scale*U0{n}; end
            provenance=struct('mode','generated','init_seed',init_seed);
            save(initfile,'U0','init_seed','provenance','-v7');
        else
            candidates=dir(fullfile(cfg.source_class_dir,'runs',[id,'_*.mat']));
            candidates=candidates(~contains({candidates.name},'.partial.'));
            assert(~isempty(candidates),'No saved original U0 for %s.',id);
            [~,order]=sort({candidates.name}); candidates=candidates(order);
            imported=fullfile(candidates(1).folder,candidates(1).name);
            loaded=load(imported,'result'); previous=loaded.result;
            assert(isfield(previous,'U0') && strcmp(previous.problem_id,id) && ...
                previous.dataset==d && previous.start==j && previous.class_id==1, ...
                'Original run identifiers/U0 do not match %s.',id);
            U0=previous.U0;
            if cfg.halpern_local_linesearch || ...
                    (isfield(cfg,'local_linesearch_inherit_source') && cfg.local_linesearch_inherit_source)
                original_init=fullfile(cfg.source_class_dir,'initials',[id,'.mat']);
                if isfile(original_init)
                    source_initial=load(original_init,'U0','init_seed');
                    assert(isfield(source_initial,'U0') && isequaln(source_initial.U0,U0), ...
                        'R4A:LocalLinesearchSource','Original U0 differs between saved initial and solver result for %s.',id);
                    if isfield(source_initial,'init_seed')
                        assert(source_initial.init_seed==init_seed,'R4A:LocalLinesearchSource', ...
                            'Original initialization seed differs for %s.',id);
                    end
                end
            end
            provenance=struct('mode','imported','file',imported,'sha256',rr2_file_sha256(imported));
            save(initfile,'U0','init_seed','provenance','-v7');
            clear loaded previous;
        end
        r4_validate_start(U0,problem);
        % Independent fixed ordering seed: solver RNG usage never changes it.
        rng(init_seed+50000000,'twister'); order=randperm(numel(specs));
        for k=order
            method=specs(k);
            filename=fullfile(outdir,'runs',[id,'_',regexprep(method.id,'[^a-zA-Z0-9]','_'),'.mat']);
            if cfg.resume && exist(filename,'file'), continue; end
            fprintf('%s | %s\n',id,method.id);
            switch method.base_method
                case 'GN'
                    result=r4a_run_gn(problem,U0,cfg,method);
                case 'L-BFGS-B'
                    result=r4a_run_lbfgsb(problem,U0,cfg,method);
                case {'AHALS','HER'}
                    result=r4a_run_block(problem,U0,cfg,method);
                otherwise
                    error('R4A:Base','Unsupported base solver.');
            end
            result.method=method.id; result.method_spec=method;
            result.base_method=method.base_method;
            result.halpern_method=method.halpern_method;
            result.problem_id=id; result.class_id=1; result.dataset=d; result.start=j;
            result.data_seed=data_seed; result.init_seed=init_seed;
            result.U0=U0; result.spec=spec; result.xi=cfg.xi;
            result.normY2=problem.normY2;
            result=r4a_attach_factor_recovery(result,Utrue,cfg.max_time);
            temporary=[filename,'.partial.mat'];
            r4_save_result(temporary,result); movefile(temporary,filename,'f');
            clear result;
        end
    end
end
fprintf('Paired solver results saved to %s\n',outdir);
r4a_analyze(outdir);
end

function source=inspect_source(cfg)
source=struct('directory','','manifest_sha256','','mode','generated');
if isempty(cfg.source_class_dir), return; end
filename=fullfile(cfg.source_class_dir,'manifest.mat');
assert(exist(filename,'file')==2,'source_class_dir must contain manifest.mat.');
old=load(filename,'cfg');
assert(isfield(old,'cfg') && any([old.cfg.cases.id]==1),'Source lacks the Class 1 configuration.');
oldspec=old.cfg.cases([old.cfg.cases.id]==1);
same_case=numel(oldspec)==1;
case_fields={'id','kind','dims','rank','collinearity','zero_fraction', ...
    'noise_levels','noise_distribution'};
for k=1:numel(case_fields)
    field=case_fields{k};
    same_case=same_case && isfield(oldspec,field) && ...
        isequaln(oldspec.(field),cfg.cases.(field));
end
if same_case
    same_case=strcmp(r4_collinearity_mode(oldspec),r4_collinearity_mode(cfg.cases));
end
assert(same_case, ...
    ['Source size/rank/collinearity value or definition/noise differs. ', ...
     'A legacy mean-cosine instance cannot be imported into a pairwise-cosine experiment.']);
assert(old.cfg.normalize_data==cfg.normalize_data && old.cfg.xi==cfg.xi && old.cfg.seed==cfg.seed, ...
    'Source scaling, xi or input seed differs; preserve the shared objective and input protocol.');
assert(old.cfg.datasets>=cfg.datasets && old.cfg.starts>=cfg.starts, ...
    'Requested more instances/starts than the source manifest contains.');
source.directory=cfg.source_class_dir;
source.manifest_sha256=rr2_file_sha256(filename);
source.mode='import exact saved instances and initial factors; rerun all solvers';
end

function validate_imported_cosines(U,spec)
mode=r4_collinearity_mode(spec);
if strcmp(mode,'not_applicable'), return; end
assert(iscell(U) && numel(U)==3,'R4A:InputCosine', ...
    'Imported dense data must contain three ground-truth factor matrices.');
for n=1:3
    A=U{n};
    assert(isnumeric(A) && isreal(A) && isequal(size(A),[spec.dims(n),spec.rank]) && ...
        all(isfinite(A(:))) && all(A(:)>=0),'R4A:InputCosine', ...
        'Imported ground-truth factor dimensions or nonnegativity are invalid.');
    lengths=sqrt(sum(A.^2,1));
    assert(all(isfinite(lengths)) && all(lengths>0),'R4A:InputCosine', ...
        'Imported dense factors must have finite nonzero column norms.');
    normalized=bsxfun(@rdivide,A,lengths);
    gram=normalized.'*normalized;
    pairs=gram(triu(true(size(gram)),1));
    if strcmp(mode,'pairwise')
        ok=max(abs(pairs-spec.collinearity))<1e-10;
    else
        ok=abs(mean(pairs)-spec.collinearity)<1e-3;
    end
    assert(ok,'R4A:InputCosine', ...
        'Imported mode %d does not satisfy the requested %s cosine %.6g.', ...
        n,mode,spec.collinearity);
end
end

function yes=same_directory(a,b)
a=char(java.io.File(a).getCanonicalPath());
b=char(java.io.File(b).getCanonicalPath());
if ispc, yes=strcmpi(a,b); else, yes=strcmp(a,b); end
end

function identity=engine_identity(dependencies)
% Exclude build timestamps/cache-created flags; include actual engine bytes.
identity=struct('matlab_version',dependencies.matlab_version, ...
    'platform',dependencies.platform,'GN',struct(),'LBFGSB',struct());
fields={{'source_sha256','generated_sha256','kernel_files','kernel_sha256'}, ...
    {'binary_sha256','kernel_source_sha256','patched_source_sha256', ...
    'gateway_sha256','auxiliary_files','auxiliary_sha256'}};
engines={'GN','LBFGSB'};
for j=1:2
    source=dependencies.(engines{j});
    if isempty(fieldnames(source)), continue; end
    for k=1:numel(fields{j})
        field=fields{j}{k};
        assert(isfield(source,field),'Native build record lacks %s.',field);
        identity.(engines{j}).(field)=source.(field);
    end
end
end
