function outdir = r4u_run_real(prepared_file,rank_value,options)
%R4U_RUN_REAL Paired real-data experiments using the current common solvers.
% A prepared MAT file must contain numeric nonnegative Y, metadata, and
% optional image labels. No synthetic ground truth is invented.
% Root-only entry point: no numerical solver source is changed.
%
% options.action: 'plan', 'new', 'resume', or 'analyze'
% options.output_dir: explicit separate result directory (required to resume/analyze).
% options.allow_large_dense: acknowledge the memory demand of direct dense CP.
if nargin<3 || isempty(options), options=struct(); end
root=r4a_setup();
defaults=struct('action','new','output_dir','','methods', ...
    {{'AHALS','HER','GN','L-BFGS-B','AHALS-HFA-E-BF','AHALS-HFB-E-BF', ...
      'AHALS-HFB-R-AF','AHALS-HA-R-AF'}}, ...
    'starts',20,'seed',1,'max_time',600,'max_iters',1000, ...
    'inner_iters',500,'inner_tolerance',0.1,'kkt_tolerance',1e-6, ...
    'xi',1e-30,'halpern_safeguard',false,'check_interval',5, ...
    'safeguard_decrease_fraction',0.1,'allow_large_dense',false, ...
    'gap_fraction',1e-4,'case_id',101,'lbfgs_memory',10, ...
    'cg_max_iters',15,'cg_tol',1e-6,'normalize_data',false);
assert(isstruct(options) && isscalar(options),'options must be a scalar struct.');
assert(all(ismember(fieldnames(options),fieldnames(defaults))), ...
    'Unknown real-data option; inspect the defaults in r4u_run_real.m.');
for key=reshape(fieldnames(defaults),1,[])
    if ~isfield(options,key{1}), options.(key{1})=defaults.(key{1}); end
end
action=lower(char(options.action));
assert(any(strcmp(action,{'plan','new','resume','analyze'})), ...
    'Use action=plan, new, resume or analyze.');
outdir=char(options.output_dir);
if strcmp(action,'analyze')
    assert(~isempty(outdir) && isfile(fullfile(outdir,'manifest.mat')), ...
        'Analyze requires the existing result directory.');
    analyze_real(outdir); return;
end
prepared_file=absolute_path(char(prepared_file));
assert(isfile(prepared_file),'Missing prepared tensor: %s',prepared_file);
reject_lfs(prepared_file);
variables=whos('-file',prepared_file);
yn=variables(strcmp({variables.name},'Y'));
assert(isscalar(yn),'Prepared file must contain exactly one Y variable.');
if any(strcmp({variables.name},'labels'))
    hdr=load(prepared_file,'metadata');
if any(strcmp({variables.name},'labels'))
    label_data=load(prepared_file,'labels');
    hdr.labels=label_data.labels;
end
else
    hdr=load(prepared_file,'metadata');
end
assert(isfield(hdr,'metadata') && isstruct(hdr.metadata) && isscalar(hdr.metadata) ...
    && all(isfield(hdr.metadata,{'dataset_name','preprocessing','objective_space'})), ...
    'Prepared metadata must describe dataset_name, preprocessing and objective_space.');
metadata=hdr.metadata; labels=[];
if isfield(hdr,'labels'), labels=hdr.labels(:); end
dims=yn.size; dims(end+1:3)=1;
assert(numel(dims)==3 && all(dims>=1) && dims(3)>=2, ...
    'The real-data block benchmark requires an actual third-order tensor.');
validateattributes(rank_value,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(options.starts,{'numeric'},{'real','finite','scalar','integer','positive','<=',999});
validateattributes(options.case_id,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(options.seed,{'numeric'},{'real','finite','scalar','integer','nonnegative'});
assert(options.seed+100000*options.case_id+options.starts+50000000 < double(intmax('uint32')), ...
    'The derived random seeds exceed the uint32 limit.');
validateattributes(options.xi,{'numeric'},{'real','finite','scalar','nonnegative'});
validateattributes(options.gap_fraction,{'numeric'},{'real','finite','scalar','>',0,'<',1});
validateattributes(options.kkt_tolerance,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(options.inner_iters,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(options.inner_tolerance,{'numeric'},{'real','finite','scalar','>=',0,'<=',1});
validateattributes(options.max_time,{'numeric'},{'real','finite','scalar','positive'});
validateattributes(options.safeguard_decrease_fraction,{'numeric'},{'real','finite','scalar','>',0,'<=',1});
assert(isempty(labels) || numel(labels)==dims(3),'Labels must match mode-3 rows.');
assert(valid_flag(options.allow_large_dense) && valid_flag(options.normalize_data), ...
    'allow_large_dense and normalize_data must be scalar true/false.');
methods=options.methods;
if ischar(methods) || isstring(methods), methods=cellstr(methods); end
assert(iscell(methods) && ~isempty(methods),'Use a cell array of method identifiers.');
specs=repmat(r4a_method_spec(methods{1}),1,numel(methods));
for k=1:numel(specs), specs(k)=r4a_method_spec(methods{k}); end
methods={specs.id};
assert(numel(unique(methods))==numel(methods),'Methods must not repeat.');
for k=1:numel(specs)
    if specs(k).is_halpern
        assert(strcmp(specs(k).base_method,'AHALS'), ...
            'The real-data study evaluates AHALS-H variants and independent GN/L-BFGS-B.');
        assert(any(strcmp(methods,'AHALS')),'Include AHALS as the unaccelerated control.');
    end
end
cfg=rmfield(options,{'action','allow_large_dense','case_id'});
cfg.methods=methods; cfg.method_specs=specs;
cfg.datasets=1; cfg.suite='real_data'; cfg.xi=double(options.xi);
cfg.cases=struct('id',options.case_id,'name',char(metadata.dataset_name), ...
    'kind','observed','dims',dims,'rank',double(rank_value), ...
    'collinearity',NaN,'collinearity_mode','not_applicable', ...
    'zero_fraction',NaN,'noise_levels',[NaN NaN], ...
    'noise_distribution','not_synthetic');
cfg.stopping_rule='projected_kkt_relative_v1';
cfg.stop_tolerance=options.kkt_tolerance;
cfg.kkt_target=options.kkt_tolerance;
cfg.trace=true; cfg.store_trace_factors=false; cfg.trace_objective=true;
cfg.window_reference='certified_pg'; cfg.recovery_threshold=1e-8;
cfg=r4a_options(cfg);
cfg.resume=strcmp(action,'resume');
if isempty(outdir)
    assert(~cfg.resume,'Resume needs the exact existing output_dir.');
    outdir=fullfile(root,'allatonce','results','real', ...
        sprintf('%s_R%d_%s',char(metadata.dataset_name),rank_value,datestr(now,'yyyymmdd_HHMMSS')));
else
    outdir=absolute_path(outdir);
end
cfg.output_dir=outdir;
% Memory planning: this is a conservative workspace estimate, not a measured
% upper bound. Current solvers materialize dense unfoldings and temporaries.
D=prod(double(dims));
dense_gib=8*D/2^30;
largest_kr_gib=8*(D/min(double(dims)))*double(rank_value)/2^30;
planning_gib=8*dense_gib+2*largest_kr_gib;
fprintf('\n[real] %s, [%d %d %d], R=%d, %d starts x %d methods.\n', ...
    char(metadata.dataset_name),dims,rank_value,cfg.starts,numel(methods));
fprintf('Dense double tensor %.2f GiB; largest KR %.2f GiB; rough planning workspace %.2f GiB.\n', ...
    dense_gib,largest_kr_gib,planning_gib);
fprintf('Common KKT %.3g, max time %.1f s, max iter %d, inner tolerance %.6g, safeguard %d.\n', ...
    cfg.kkt_target,cfg.max_time,cfg.max_iters,cfg.inner_tolerance,cfg.halpern_safeguard);
fprintf('Output: %s\n',outdir);
if strcmp(action,'plan')
    fprintf('Plan only: no dense tensor loaded and no solver run.\n'); return;
end
if dense_gib>=1 && ~logical(options.allow_large_dense)
    error('R4U:LargeDenseReal', ...
        ['This full tensor needs substantial RAM with the existing dense kernels. ', ...
         'Inspect the plan and set allow_large_dense=true only with sufficient available memory. ', ...
         'No compression or low-rank preprocessing is performed automatically.']);
end
if ispc
    try
        [~,systemview]=memory;
        available_gib=double(systemview.PhysicalMemory.Available)/2^30;
    catch
        available_gib=NaN;
    end
    if isfinite(available_gib) && available_gib<planning_gib
        warning('R4U:RealMemory','Estimated %.2f GiB workspace exceeds %.2f GiB available physical RAM; paging/OOM is possible.', ...
            planning_gib,available_gib);
    end
end
assert(exist('r4a_attach_factor_recovery','file')==2, ...
    ['Update to the current solver branch containing budget_endpoint support before ', ...
     'running this real-data workflow. Older solvers cannot provide matched in-budget features.']);
cfg.input_file=prepared_file; cfg.input_sha256=rr2_file_sha256(prepared_file);
cfg.driver_sha256=rr2_file_sha256([mfilename('fullpath'),'.m']);
deps=r4a_dependencies(methods,true);
engine_signature=engine_identity(deps);
source_signature=r4a_source_signature(root);
signature=rmfield(cfg,{'resume','output_dir'});
manifest=fullfile(outdir,'manifest.mat');
if isfile(manifest)
    old=load(manifest,'signature','source_signature','engine_signature');
    assert(cfg.resume && isequaln(old.signature,signature), ...
        'R4U:RealConfiguration','Existing study differs. Resume matching inputs/settings only, or choose a new output_dir.');
    assert(strcmp(old.source_signature,source_signature) ...
        && isequaln(old.engine_signature,engine_signature), ...
        'R4U:RealSource','Solver or native engine changed; do not mix implementations.');
elseif cfg.resume
    error('R4U:RealResume','No manifest in the requested resume directory.');
end
% Delay loading the tensor until all metadata/memory/resume checks pass.
loaded=load(prepared_file,'Y');
Y=loaded.Y; clear loaded;
assert(isnumeric(Y) && isreal(Y) && ~issparse(Y) && isequal(size(Y),dims), ...
    'Prepared Y must be a real dense numeric array.');
Y=double(Y);
assert(all(isfinite(Y(:))) && all(Y(:)>=0),'Prepared Y must be finite and nonnegative.');
raw_norm=norm(Y(:)); data_scale=1;
assert(raw_norm>0 && isfinite(raw_norm),'The observation tensor must have a finite nonzero norm.');
if cfg.normalize_data
    data_scale=raw_norm; Y=Y/data_scale;
end
problem=r4_problem(Y,rank_value,cfg.xi); clear Y;
normY2=problem.normY2;
if ~isfile(manifest)
    if ~isfolder(outdir), mkdir(outdir); end
    for name={'runs','initials'}
        if ~isfolder(fullfile(outdir,name{1})), mkdir(fullfile(outdir,name{1})); end
    end
    environment=struct('matlab',version,'computer',computer,'packages',ver, ...
        'created',datestr(now,30));
    method_specs=specs; %#ok<NASGU>
    save(manifest,'cfg','signature','source_signature','engine_signature', ...
        'deps','environment','metadata','labels','raw_norm','data_scale','normY2','method_specs','-v7');
end
assert(isfolder(fullfile(outdir,'runs')) && isfolder(fullfile(outdir,'initials')), ...
    'Saved run/initial directory is missing; restore it before resuming.');
for j=1:cfg.starts
    id=sprintf('c%02d_d001_i%03d',cfg.cases.id,j);
    init_seed=cfg.seed+100000*cfg.cases.id+j;
    initfile=fullfile(outdir,'initials',[id,'.mat']);
    if isfile(initfile)
        saved=load(initfile,'U0','init_seed');
        assert(saved.init_seed==init_seed,'Saved initialization seed differs.');
        U0=saved.U0;
    else
        rng(init_seed,'twister');
        U0=cell(1,3); G=ones(rank_value);
        for n=1:3
            U0{n}=rand(dims(n),rank_value);
            G=G.*(U0{n}.'*U0{n});
        end
        % Exact CP norm from Gram matrices avoids a full initial CP tensor.
        normX02=sum(G(:)); assert(normX02>0 && isfinite(normX02));
        scale=(normY2/normX02)^(1/6);
        for n=1:3, U0{n}=scale*U0{n}; end
        save(initfile,'U0','init_seed','-v7');
    end
    r4_validate_start(U0,problem);
    rng(init_seed+50000000,'twister'); order=randperm(numel(methods));
    for k=order
        method=specs(k);
        filename=runfile(outdir,cfg.cases.id,j,method.id);
        if isfile(filename)
            assert(cfg.resume,'Existing result file in a new experiment: %s',filename);
            saved=load(filename,'result'); r=saved.result;
            assert(strcmp(r.problem_id,id) && strcmp(r.method,method.id) ...
                && isequaln(r.U0,U0) && r.xi==cfg.xi, ...
                'Saved run identity/initialization differs: %s',filename);
            clear saved r;
            continue;
        end
        fprintf('%s | %s\n',id,method.id);
        switch method.base_method
            case 'GN'
                result=r4a_run_gn(problem,U0,cfg,method);
            case 'L-BFGS-B'
                result=r4a_run_lbfgsb(problem,U0,cfg,method);
            case {'AHALS','HER'}
                result=r4a_run_block(problem,U0,cfg,method);
            otherwise
                error('Unsupported method %s.',method.id);
        end
        validate_budget_endpoint(result,cfg.max_time);
        result.method=method.id; result.method_spec=method;
        result.base_method=method.base_method;
        result.halpern_method=method.halpern_method;
        result.problem_id=id; result.class_id=cfg.cases.id;
        result.dataset=1; result.start=j; result.init_seed=init_seed;
        result.data_seed=NaN; result.U0=U0; result.spec=cfg.cases;
        result.xi=cfg.xi; result.normY2=normY2;
        % No true latent factors are supplied by real observations.
        result.factor_recovery=struct('direction_error',NaN,'weight_error',NaN, ...
            'no_zero_columns',false);
        result.factor_recovery_endpoint='unavailable_observed';
        result.ground_truth_available=false;
        temporary=[filename,'.partial.mat'];
        r4_save_result(temporary,result);
        movefile(temporary,filename,'f');
        clear result;
    end
end
clear problem U0;
analyze_real(outdir);
end

function analyze_real(outdir)
% Observed-data analysis: no synthetic cosine or true-factor error plots.
% Retain the exact same common time-to-target definition as r4a_analyze.
M=load(fullfile(outdir,'manifest.mat'),'cfg','metadata');
cfg=M.cfg; methods=cfg.methods;
N=cfg.starts; J=numel(methods);
kkt_times=Inf(N,J); gap_times=Inf(N,J);
fits=NaN(N,J); residuals=NaN(N,J); traces=cell(N,J);
recorded=false(N,J); rows=struct([]);
for j=1:N
    id=sprintf('c%02d_d001_i%03d',cfg.cases.id,j);
    for k=1:J
        filename=runfile(outdir,cfg.cases.id,j,methods{k});
        if ~isfile(filename), continue; end
        loaded=load(filename,'result'); r=loaded.result;
        assert(strcmp(r.method,methods{k}) && strcmp(r.problem_id,id) && ...
            r.start==j && r.dataset==1,'Saved result identity differs.');
        assert(r.xi==cfg.xi && strcmp(r.stopping.rule,cfg.stopping_rule) && ...
            r.stopping.tolerance==cfg.stop_tolerance,'Saved stopping policy differs.');
        if k>1
            prev=find(recorded(j,1:k-1),1);
            if ~isempty(prev)
                assert(isequaln(traces{j,prev}.U0,r.U0),'Paired start differs.');
            end
        end
        validate_budget_endpoint(r,cfg.max_time);
        t=r.trace.t(:); values=r.trace.fit(:); kkt=r.trace.kkt_rel(:);
        take=logical(r.trace.is_accepted(:)) & isfinite(t) & t>=0 & t<=cfg.max_time;
        validfit=take & isfinite(values) & values>=0;
        last=find(take,1,'last');
        [time_to_kkt,hit]=r4_time_to_kkt(r,cfg.kkt_target,cfg.max_time);
        kkt_times(j,k)=time_to_kkt;
        row=struct('problem',id,'dataset',1,'start',j,'method',methods{k}, ...
            'status',r.status,'runtime',r.runtime,'time_to_kkt',time_to_kkt, ...
            'kkt_success',isfinite(time_to_kkt),'iterations_to_kkt',NaN, ...
            'last_record_time',NaN,'iterations_within_budget',NaN, ...
            'f_data_last_within_budget',NaN,'F_xi_last_within_budget',NaN, ...
            'kkt_last_within_budget',NaN,'relative_residual_within_budget',NaN, ...
            'f_data_terminal',r.metrics.fit,'F_xi_terminal',r.metrics.objective, ...
            'relative_residual_terminal',r.metrics.relerr,'kkt_terminal',r.metrics.kkt_rel);
        if ~isempty(hit), row.iterations_to_kkt=r.trace.iter(hit); end
        if ~isempty(last)
            row.last_record_time=t(last); row.iterations_within_budget=r.trace.iter(last);
            row.f_data_last_within_budget=values(last);
            row.F_xi_last_within_budget=r.trace.F(last);
            row.kkt_last_within_budget=kkt(last);
            if isfinite(values(last)) && values(last)>=0
                fits(j,k)=values(last);
                residuals(j,k)=sqrt(2*values(last)/max(r.normY2,realmin));
                row.relative_residual_within_budget=residuals(j,k);
            end
        end
        traces{j,k}=struct('t',t(validfit),'fit',values(validfit), ...
            'f0',values(1),'U0',{r.U0});
        recorded(j,k)=true;
        if isempty(rows), rows=row; else, rows(end+1,1)=row; end %#ok<AGROW>
        clear r loaded;
    end
end
if isempty(rows)
    warning('R4U:RealAnalysis','No completed results in %s.',outdir); return;
end
quality=struct2table(rows);
writetable(quality,fullfile(outdir,'quality_by_run.csv'));
complete=all(recorded,2); starts=find(complete);
coverage=struct('expected_pairs',N,'complete_pairs',numel(starts), ...
    'incomplete_started_pairs',sum(any(recorded,2)&~complete), ...
    'not_started_pairs',sum(~any(recorded,2)));
save(fullfile(outdir,'analysis_coverage.mat'),'coverage','-v7');
if isempty(starts)
    warning('R4U:RealAnalysis','No complete paired initialization yet.'); return;
elseif numel(starts)<N
    warning('R4U:RealAnalysis','Profiles use only %d/%d completed paired starts.',numel(starts),N);
end
initial=NaN(N,1); best=NaN(N,1); target=NaN(N,1);
for j=reshape(starts,1,[])
    f0=cellfun(@(r)r.f0,traces(j,:));
    assert(all(isfinite(f0)) && max(f0)-min(f0)<=1e-9*max(1,abs(f0(1))), ...
        'Paired initial fitting objectives differ.');
    initial(j)=f0(1); observed=[];
    for k=1:J, observed=[observed;traces{j,k}.fit]; end %#ok<AGROW>
    if isempty(observed), continue; end
    best(j)=min(observed); progress=initial(j)-best(j);
    if progress<=100*eps*max([1,abs(initial(j)),abs(best(j))]), continue; end
    target(j)=best(j)+cfg.gap_fraction*max(progress,1e-14);
    for k=1:J
        r=traces{j,k}; hit=find(r.fit<=target(j),1);
        if ~isempty(hit), gap_times(j,k)=r.t(hit); end
    end
end
ids=arrayfun(@(j)sprintf('c%02d_d001_i%03d',cfg.cases.id,j),starts,'UniformOutput',false);
heading=sprintf('%s, rank %d; %d complete paired starts', ...
    char(M.metadata.dataset_name),cfg.cases.rank,numel(starts));
export_profile(outdir,'all_methods_kkt_profile',ids,methods,kkt_times(starts,:), ...
    [heading,'; regularized KKT']);
export_profile(outdir,'all_methods_objective_gap_profile',ids,methods,gap_times(starts,:), ...
    [heading,'; observed fitting gap']);
summary=table(string(methods(:)),repmat(numel(starts),J,1), ...
    sum(isfinite(kkt_times(starts,:)),1).',sum(isfinite(fits(starts,:)),1).', ...
    finite_column_median(fits(starts,:)).',finite_column_median(residuals(starts,:)).', ...
    finite_column_median(kkt_times(starts,:)).', ...
    'VariableNames',{'method','paired_starts','kkt_success_count','valid_fit_count', ...
    'f_data_median','relative_residual_median','time_to_kkt_median_successful'});
writetable(summary,fullfile(outdir,'quality_summary.csv'));
writetable(table(ids,initial(starts),best(starts),target(starts), ...
    'VariableNames',{'problem','initial_f_data','best_observed_f_data','target_f_data'}), ...
    fullfile(outdir,'objective_gap_reference.csv'));
endpoint_plot(outdir,'all_methods_objective_distribution',methods,fits(starts,:), ...
    isfinite(kkt_times(starts,:)),heading,'Unregularized fitting objective');
endpoint_plot(outdir,'all_methods_residual_distribution',methods,residuals(starts,:), ...
    isfinite(kkt_times(starts,:)),heading,'Relative fitting residual');
policy=struct('profile_denominator','Complete paired starts; all selected methods; failures Inf.', ...
    'objective_gap','Best observed fit across selected traces, not certified optimum.', ...
    'endpoint','Last in-budget accepted scalar record; no ground-truth factors available.');
report=struct('quality',quality,'summary',summary,'coverage',coverage,'policy',policy);
save(fullfile(outdir,'allatonce_analysis.mat'),'report','-v7');
fprintf('[real] Saved profiles, endpoint plots and summaries to %s.\n',outdir);
end

function export_profile(outdir,name,ids,methods,costs,heading)
[tau,rho,ratios]=r4_performance_profile(costs);
success_fraction=mean(isfinite(costs),1);
policy='Complete paired starts; all-method denominator; failed runs have Inf ratio.';
save(fullfile(outdir,[name,'.mat']),'tau','rho','ratios','ids','methods', ...
    'costs','success_fraction','policy','-v7');
names=matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(methods));
T=array2table(costs,'VariableNames',names);
T=addvars(T,ids,'Before',1,'NewVariableNames','problem');
if strcmp(name,'all_methods_kkt_profile'), csvname='time_to_kkt_target.csv';
else, csvname='time_to_objective_gap_target.csv'; end
writetable(T,fullfile(outdir,csvname));
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2,2,18,12]);
guard=onCleanup(@() close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on');
colors=lines(numel(methods)); styles={'-','--',':','-.'};
for k=1:numel(methods)
    stairs(ax,tau,rho(:,k),'LineWidth',1.5,'Color',colors(k,:), ...
        'LineStyle',styles{mod(k-1,numel(styles))+1},'DisplayName',methods{k});
end
set(ax,'XScale','log','FontSize',9); xlim(ax,[1 100]); ylim(ax,[0 1.02]);
xlabel(ax,'Time ratio \tau'); ylabel(ax,'Fraction reaching common target'); grid(ax,'on');
title(ax,heading,'Interpreter','none','FontSize',9);
legend(ax,'show','Location','southoutside','NumColumns',3,'Interpreter','none','FontSize',8);
exportgraphics(fig,fullfile(outdir,[name,'.pdf']),'ContentType','vector');
end

function endpoint_plot(outdir,name,methods,values,success,heading,metric)
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 19 10]);
guard=onCleanup(@() close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on'); colors=lines(numel(methods));
positive=values(isfinite(values)&values>0); floor_value=1e-16;
if ~isempty(positive), floor_value=max(realmin,min(positive)*0.5); end
labels=methods;
for k=1:numel(methods)
    v=values(:,k); good=isfinite(v)&v>=0;
    labels{k}=sprintf('%s (%d/%d)',methods{k},sum(good),numel(v));
    y=k+linspace(-0.15,0.15,numel(v)).';
    x=max(v,floor_value);
    hit=good&success(:,k); miss=good&~success(:,k);
    scatter(ax,x(hit),y(hit),12,colors(k,:),'filled');
    scatter(ax,x(miss),y(miss),12,colors(k,:),'x');
    if any(good)
        quart=finite_quartiles(v(good));
        plot(ax,max(quart([1 3]),floor_value),[k k],'-','Color',colors(k,:),'LineWidth',3);
        plot(ax,max(quart(2),floor_value),k,'o','MarkerEdgeColor','k', ...
            'MarkerFaceColor','w','MarkerSize',6);
    end
end
yticks(ax,1:numel(methods)); yticklabels(ax,labels);
set(ax,'XScale','log','YDir','reverse','TickLabelInterpreter','none','FontSize',8);
ylim(ax,[0.5,numel(methods)+0.5]); xlabel(ax,metric);
title(ax,{heading,'Filled: KKT reached; x: not reached; bar: IQR; circle: median'}, ...
    'Interpreter','none','FontSize',9); grid(ax,'on');
exportgraphics(fig,fullfile(outdir,[name,'.pdf']),'ContentType','vector');
save(fullfile(outdir,[name,'.mat']),'values','success','methods','floor_value','-v7');
end

function med=finite_column_median(x)
med=NaN(1,size(x,2));
for k=1:size(x,2), v=x(isfinite(x(:,k)),k); if ~isempty(v), med(k)=median(v); end, end
end

function q=finite_quartiles(x)
v=sort(x(isfinite(x))); q=NaN(1,3);
if isempty(v), return; end
z=1+(numel(v)-1)*[.25 .5 .75];
lo=floor(z); hi=ceil(z);
q=reshape(v(lo),1,[])+(z-lo).*(reshape(v(hi),1,[])-reshape(v(lo),1,[]));
end

function validate_budget_endpoint(r,time_budget)
required={'valid','factors','time','iteration','trace_index','fit','F','kkt_rel'};
assert(isfield(r,'budget_endpoint') && all(isfield(r.budget_endpoint,required)), ...
    'R4U:RealBudgetEndpoint','Update current solvers to support in-budget factors.');
e=r.budget_endpoint;
t=r.trace.t(:);
take=logical(r.trace.is_accepted(:)) & isfinite(t) & t>=0 & t<=time_budget;
last=find(take,1,'last');
if isempty(last)
    assert(~e.valid && isnan(e.trace_index),'Endpoint exists outside the time budget.');
else
    assert(e.trace_index==last && e.time==t(last) && ...
        e.iteration==r.trace.iter(last) && isequaln(e.fit,r.trace.fit(last)) && ...
        isequaln(e.F,r.trace.F(last)) && isequaln(e.kkt_rel,r.trace.kkt_rel(last)), ...
        'Retained budget factors and the last eligible scalar record disagree.');
end
end

function filename=runfile(outdir,case_id,j,method)
id=sprintf('c%02d_d001_i%03d',case_id,j);
filename=fullfile(outdir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
end

function identity=engine_identity(deps)
identity=struct('matlab_version',deps.matlab_version,'platform',deps.platform, ...
    'GN',struct(),'LBFGSB',struct());
keys={{'source_sha256','generated_sha256','kernel_files','kernel_sha256'}, ...
    {'binary_sha256','kernel_source_sha256','patched_source_sha256', ...
    'gateway_sha256','auxiliary_files','auxiliary_sha256'}};
families={'GN','LBFGSB'};
for j=1:2
    source=deps.(families{j});
    if isempty(fieldnames(source)), continue; end
    for i=1:numel(keys{j})
        key=keys{j}{i};
        assert(isfield(source,key),'Native build identity lacks %s.',key);
        identity.(families{j}).(key)=source.(key);
    end
end
end

function p=absolute_path(p)
p=char(java.io.File(p).getCanonicalPath());
end

function reject_lfs(filename)
fid=fopen(filename,'rb'); assert(fid>=0,'Cannot read %s',filename);
guard=onCleanup(@() fclose(fid)); %#ok<NASGU>
head=char(fread(fid,64,'*uint8').');
assert(~startsWith(head,'version https://git-lfs.github.com/spec/v1'), ...
    'This is a Git LFS pointer, not the actual prepared MAT file: %s',filename);
end

function yes=valid_flag(v)
yes=isscalar(v) && (islogical(v) || (isnumeric(v) && isreal(v) && isfinite(v) && any(v==[0 1])));
end
