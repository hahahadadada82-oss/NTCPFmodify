function outdir = run_reviewer4(cfg)
% RUN_REVIEWER4 Reproducible paired experiments with incremental saving.
%   cfg=r4_config('smoke'); run_reviewer4(cfg)
%   cfg=r4_config('paper'); cfg.cases=cfg.cases(1:2); run_reviewer4(cfg)
root=r4_setup();
if nargin==0, cfg=r4_config('smoke'); end
if ischar(cfg) || isstring(cfg), cfg=r4_config(char(cfg)); end
assert(cfg.xi>=0 && isfinite(cfg.xi),'xi must be finite and nonnegative.');
if cfg.xi==0
    warning('run_reviewer4:Unregularized', ...
        'xi=0: empirical unregularized study; the positive-xi compactness theorem does not apply.');
end
% Resolve every ID once; an explicit BF/AF ID overrides the legacy fallback.
if ~isfield(cfg,'history'), cfg.history='BF'; end
if ~isfield(cfg,'halpern_safeguard'), cfg.halpern_safeguard=false; end
flag=cfg.halpern_safeguard;
assert(isscalar(flag) && (islogical(flag) || ...
    (isnumeric(flag) && isreal(flag) && any(flag==[0,1]))), ...
    'R4:SafeguardFlag','halpern_safeguard must be scalar true or false.');
cfg.halpern_safeguard=logical(flag);
method_specs=r4_method_specs(cfg.methods,cfg.history);
cfg.methods={method_specs.id}; cfg.method_specs=method_specs;
r4_dependencies(cfg.methods,true,cfg.history);
if isempty(cfg.output_dir)
    cfg.output_dir=fullfile(root,'revision','results', ...
        [cfg.suite,'_',datestr(now,'yyyymmdd_HHMMSS')]);
end
outdir=cfg.output_dir;
if ~exist(outdir,'dir'), mkdir(outdir); end
if ~exist(fullfile(outdir,'runs'),'dir'), mkdir(fullfile(outdir,'runs')); end
if ~exist(fullfile(outdir,'instances'),'dir'), mkdir(fullfile(outdir,'instances')); end
manifest=fullfile(outdir,'manifest.mat');
signature=rmfield(cfg,{'output_dir','resume'});
source_signature=r4_source_signature(root);
if exist(manifest,'file')
    previous=load(manifest,'signature','source_signature');
    assert(cfg.resume && isequaln(signature,previous.signature), ...
        'Existing result directory has a different configuration; use another output_dir.');
    assert(isfield(previous,'source_signature') && strcmp(source_signature,previous.source_signature), ...
        'MATLAB sources changed since this run began; use a new output_dir to avoid mixing implementations.');
else
    environment.matlab=version;
    environment.computer=computer;
    environment.packages=ver;
    environment.lbfgsb=which('lbfgsb_wrapper');
    environment.tensorlab=which('nlsb_gndl');
    environment.created=datestr(now,30);
    save(manifest,'cfg','signature','source_signature','environment','method_specs');
end
for c=1:numel(cfg.cases)
    spec=cfg.cases(c);
    for d=1:cfg.datasets
        data_seed=cfg.seed+100000*spec.id+1000*d;
        instancefile=fullfile(outdir,'instances',sprintf('c%02d_d%03d.mat',spec.id,d));
        if exist(instancefile,'file')
            data=load(instancefile,'Y','Utrue','generation');
            Y=data.Y; Utrue=data.Utrue; generation=data.generation;
        else
            [Y,Utrue,generation]=r4_generate_case(spec,data_seed,cfg.normalize_data);
            save(instancefile,'Y','Utrue','generation','-v7.3');
        end
        problem=r4_problem(Y,spec.rank,cfg.xi);
        for j=1:cfg.starts
            init_seed=data_seed+j;
            rng(init_seed,'twister');
            U0=cell(1,3);
            for n=1:3, U0{n}=rand(spec.dims(n),spec.rank); end
            % Scale this one common feasible start once, before
            % passing the identical arrays to every method.
            X0=tensorForm(spec.dims,U0{1},U0{2},U0{3});
            scale=(norm(Y(:))/max(norm(X0(:)),realmin))^(1/3);
            for n=1:3, U0{n}=scale*U0{n}; end
            order=randperm(numel(cfg.methods));
            for k=order
                method=cfg.methods{k};
                method_spec=method_specs(k);
                method_cfg=cfg;
                if method_spec.is_halpern, method_cfg.history=method_spec.history; end
                id=sprintf('c%02d_d%03d_i%03d',spec.id,d,j);
                filename=fullfile(outdir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
                if cfg.resume && exist(filename,'file'), continue; end
                fprintf('%s | %s\n',id,method);
                switch method_spec.family
                    case 'L-BFGS-B'
                        result=r4_run_lbfgsb(problem,U0,method_cfg);
                    case 'GN'
                        result=r4_run_tensorlab_gn(problem,U0,method_cfg);
                    otherwise
                        result=r4_run_block(problem,U0,method_cfg,method);
                end
                result.problem_id=id;
                result.method=method;
                result.method_family=method_spec.family;
                result.method_history=method_spec.history;
                result.method_modification=method_spec.modification;
                result.gamma_rule=method_spec.gamma_rule;
                result.method_trajectory_id=method_spec.trajectory_id;
                result.method_canonical_id=method_spec.canonical_id;
                result.method_spec=method_spec;
                result.class_id=spec.id;
                result.dataset=d;
                result.start=j;
                result.init_seed=init_seed;
                result.data_seed=data_seed;
                result.U0=U0;
                result.spec=spec;
                result.xi=cfg.xi;
                result.factor_recovery=r4_factor_error(result.factors,Utrue);
                % Atomic replacement: interrupted writes never look complete.
                temporary=[filename,'.partial.mat'];
                r4_save_result(temporary,result);
                movefile(temporary,filename,'f');
                clear result
            end
        end
    end
end
fprintf('Solver runs saved to %s\nAnalysis follows; solver-result saving is complete.\n',outdir);
end
