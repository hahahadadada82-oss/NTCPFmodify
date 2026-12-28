function report = r4u_real_factor_collinearity(result_dir,outdir,opts)
%R4U_REAL_FACTOR_COLLINEARITY Diagnose fitted real-data CP factor columns.
% report = r4u_real_factor_collinearity(result_dir)
% report = r4u_real_factor_collinearity(result_dir,outdir,opts)
%   result_dir: existing rank_XX folder from run_real_experiments.m
%   outdir: defaults to result_dir/collinearity; no solver files are changed
%   opts.methods: optional subset from manifest (default all)
%   opts.plot: export a run-level distribution PDF (default true)
%
% Every record uses the actual last accepted factors within the shared time
% budget. Missing, invalid and KKT-unconverged runs are counted separately.
% A column is zero only if all its entries are exactly zero; no numerical
% threshold tied to the arbitrary CP scaling is applied. A component is
% inactive if its column vanishes in ANY mode. Main cosine statistics use
% all nonzero columns within the mode; active-only statistics use globally
% nonzero components. No CP term alignment is required within a run.
%
% These are empirical collinearities of fitted factors, not ground-truth
% latent collinearities of the observed tensor. No decomposition is run.

if nargin<2 || isempty(outdir)
    outdir=fullfile(result_dir,'collinearity');
end
if nargin<3 || isempty(opts), opts=struct(); end
assert(isstruct(opts)&&isscalar(opts)&& ...
    all(ismember(fieldnames(opts),{'methods','plot'})), 'Use options methods and/or plot.');
make_plot=true;
if isfield(opts,'plot')
    make_plot=opts.plot;
    assert(islogical(make_plot)&&isscalar(make_plot),'opts.plot must be true or false.');
end
result_dir=char(string(result_dir)); outdir=char(string(outdir));
assert(isfile(fullfile(result_dir,'manifest.mat')), ...
    'Missing manifest.mat in result directory: %s',result_dir);
M=load(fullfile(result_dir,'manifest.mat'),'cfg','metadata');
assert(isfield(M,'cfg')&&isfield(M,'metadata')&&isfield(M.metadata,'dataset_name'), ...
    'Expected the real-data experiment manifest from run_real_experiments.');
cfg=M.cfg;
assert(cfg.datasets==1 && isscalar(cfg.cases) && ...
    numel(cfg.cases.dims)==3,'Expected one observed three-way tensor per rank.');
dims=double(cfg.cases.dims(:).'); R=double(cfg.cases.rank); N=double(cfg.starts);
validateattributes(dims,{'double'},{'vector','integer','positive','finite'});
validateattributes(R,{'double'},{'scalar','integer','positive','finite'});
validateattributes(N,{'double'},{'scalar','integer','positive','finite'});
assert(isfinite(cfg.max_time)&&cfg.max_time>0&& ...
    isfinite(cfg.kkt_target)&&cfg.kkt_target>0,'Invalid budget or KKT target.');
methods=cellstr(string(cfg.methods(:))).';
if isfield(opts,'methods')&&~isempty(opts.methods)
    methods=cellstr(string(opts.methods(:))).';
end
assert(~isempty(methods) && numel(unique(methods))==numel(methods) && ...
    all(ismember(methods,cfg.methods)), 'Choose distinct methods from the saved manifest.');
dataset=char(string(M.metadata.dataset_name));
nm=numel(methods);
row0=struct('dataset',dataset,'rank',R,'method','','start',0,'mode',0, ...
    'file_present',false,'record_valid',false,'solver_status','', ...
    'analysis_status','missing_run','message','','kkt_hit_known',false, ...
    'kkt_hit',false,'time_to_kkt',NaN,'endpoint_valid',false, ...
    'endpoint_seconds',NaN,'endpoint_iteration',NaN,'endpoint_fit',NaN, ...
    'endpoint_kkt',NaN,'zero_columns',NaN,'nonzero_columns',NaN, ...
    'inactive_components',NaN,'active_components',NaN,'n_pairs',0, ...
    'mean_cosine',NaN,'median_cosine',NaN,'q90_cosine',NaN,'max_cosine',NaN, ...
    'frac_ge_080',NaN,'frac_ge_090',NaN,'frac_ge_095',NaN,'n_active_pairs',0, ...
    'active_mean_cosine',NaN,'active_median_cosine',NaN,'active_q90_cosine',NaN, ...
    'active_max_cosine',NaN,'active_frac_ge_080',NaN, ...
    'active_frac_ge_090',NaN,'active_frac_ge_095',NaN);
rows=repmat(row0,N*nm*3,1);
cosines=cell(N,nm,3); active_cosines=cell(N,nm,3);
gram_matrices=cell(N,nm,3); nonzero_col_indices=cell(N,nm,3);
active_col_indices=cell(N,nm); % Original CP column labels.

for j=1:N
    id=sprintf('c%02d_d001_i%03d',cfg.cases.id,j);
    for k=1:nm
        method=methods{k};
        key=regexprep(method,'[^a-zA-Z0-9]','_');
        file=fullfile(result_dir,'runs',[id,'_',key,'.mat']);
        base=row0; base.method=method; base.start=j;
        items=repmat(base,3,1);
        if isfile(file)
            base.file_present=true;
            base.analysis_status='invalid_record';
            try
                S=load(file,'result'); r=S.result;
                assert(isstruct(r)&&isscalar(r)&&strcmp(r.method,method)&& ...
                    strcmp(r.problem_id,id)&&r.start==j&&r.dataset==1&& ...
                    r.class_id==cfg.cases.id,'Run identity differs from manifest.');
                assert(r.xi==cfg.xi && strcmp(r.stopping.rule,cfg.stopping_rule) && ...
                    r.stopping.tolerance==cfg.stop_tolerance,'Stopping policy differs from manifest.');
                base.solver_status=char(string(r.status));
                % Determine the ONLINE accepted-point KKT hit, not a later
                % independently validated terminal point.
                tr=r.trace; t=tr.t(:); v=tr.kkt_rel(:);
                assert(all(isfield(tr,{'is_accepted','fit','F','iter'})), ...
                    'Accepted-point trace is incomplete.');
                a=tr.is_accepted(:);
                assert((isnumeric(a)||islogical(a))&&all(a==0|a==1)&& ...
                    all([numel(a),numel(v),numel(tr.fit),numel(tr.F),numel(tr.iter)]==numel(t)), ...
                    'Trace lengths, or accepted-point flags, are invalid.');
                take=logical(a)&isfinite(t)&t>=0&t<=cfg.max_time;
                hit=find(take&isfinite(v)&v>=0&v<=cfg.kkt_target,1);
                base.record_valid=true; base.kkt_hit_known=true;
                base.kkt_hit=~isempty(hit);
                base.time_to_kkt=Inf;
                if ~isempty(hit), base.time_to_kkt=t(hit); end

                base.analysis_status='invalid_endpoint';
                e=r.budget_endpoint;
                assert(isstruct(e)&&isscalar(e)&&all(isfield(e, ...
                    {'valid','factors','time','iteration','trace_index','fit','F','kkt_rel'})), ...
                    'Missing retained in-budget factors (current real-data solver required).');
                last=find(take,1,'last');
                assert(isscalar(e.valid)&&(islogical(e.valid)||isnumeric(e.valid))&& ...
                    any(e.valid==[0 1]),'Malformed endpoint validity indicator.');
                if ~e.valid
                    base.analysis_status='no_valid_endpoint';
                    base.message='No valid factor tuple was retained within the common time budget.';
                    items=repmat(base,3,1);
                else
                    assert(~isempty(last)&&e.trace_index==last && e.time==t(last) && ...
                        e.iteration==tr.iter(last)&&isequaln(e.fit,tr.fit(last))&& ...
                        isequaln(e.F,tr.F(last))&&isequaln(e.kkt_rel,v(last)), ...
                        'Retained factors do not match the last eligible scalar record.');
                    assert(isfinite(e.fit)&&e.fit>=0&&isfinite(e.F)&&e.F>=0&& ...
                        isfinite(e.kkt_rel)&&e.kkt_rel>=0,'Endpoint numerical metrics are invalid.');
                    assert(iscell(e.factors)&&numel(e.factors)==3,'Expected three factor matrices.');
                    Z=cell(1,3); nz=false(3,R);
                    for n=1:3
                        A=e.factors{n};
                        assert(isnumeric(A)&&isreal(A)&&isequal(size(A),[dims(n),R])&& ...
                            all(isfinite(A(:)))&&all(A(:)>=0), ...
                            'Invalid size, finiteness or nonnegativity of a factor.');
                        A=double(A);
                        scale=max(A,[],1);
                        nz(n,:)=scale>0;
                        % Scale by the column maximum first: stable even for
                        % extremely large/small nonzero CP column norms.
                        V=A(:,nz(n,:))./scale(nz(n,:));
                        lengths=sqrt(sum(V.^2,1));
                        Z{n}=V./lengths;
                    end
                    active=all(nz,1);
                    active_col_indices{j,k}=find(active);
                    base.endpoint_valid=true;
                    base.analysis_status='valid_endpoint';
                    base.endpoint_seconds=e.time;
                    base.endpoint_iteration=e.iteration;
                    base.endpoint_fit=e.fit;
                    base.endpoint_kkt=e.kkt_rel;
                    base.active_components=nnz(active);
                    base.inactive_components=R-nnz(active);
                    items=repmat(base,3,1);
                    for n=1:3
                        B=Z{n}; indices=find(nz(n,:));
                        G=min(1,max(0,B.'*B));  % Real nonnegative cosine.
                        all_pairs=G(triu(true(size(G)),1));
                        active_g=G(active(indices),active(indices));
                        active_pairs=active_g(triu(true(size(active_g)),1));
                        cosines{j,k,n}=all_pairs(:);
                        active_cosines{j,k,n}=active_pairs(:);
                        gram_matrices{j,k,n}=G;
                        nonzero_col_indices{j,k,n}=indices;
                        item=items(n);
                        item.zero_columns=R-numel(indices);
                        item.nonzero_columns=numel(indices);
                        item.n_pairs=numel(all_pairs);
                        item.n_active_pairs=numel(active_pairs);
                        item=assign_stats(item,cosine_stats(all_pairs),'');
                        item=assign_stats(item,cosine_stats(active_pairs),'active_');
                        items(n)=item;
                    end
                end
                clear S r e Z
            catch ME
                % Retain the reason rather than silently omitting the run.
                base.endpoint_valid=false;
                if base.record_valid
                    base.analysis_status='invalid_endpoint';
                else
                    base.analysis_status='invalid_record';
                end
                base.message=ME.message;
                items=repmat(base,3,1);
                for n=1:3
                    cosines{j,k,n}=[]; active_cosines{j,k,n}=[];
                    gram_matrices{j,k,n}=[]; nonzero_col_indices{j,k,n}=[];
                end
                active_col_indices{j,k}=[];
                warning('R4U:FactorCollinearity','%s: %s',file,ME.message);
                clear S r e Z
            end
        end
        for n=1:3
            items(n).mode=n;
            rows(((j-1)*nm+k-1)*3+n)=items(n);
        end
    end
end
by_run=struct2table(rows);
by_run.dataset=string(by_run.dataset);
by_run.method=string(by_run.method);
% Both pooling conventions are explicit: pooled column-pair statistics
% weight each comparable pair equally; median run means weight each run
% with eligible pairs equally, independent of the number of zero columns.
summ0=struct('dataset',dataset,'rank',R,'method','','mode',0,'expected_runs',N, ...
    'present_runs',0,'valid_records',0,'invalid_records',0,'missing_runs',0, ...
    'known_kkt_runs',0,'kkt_hit_runs',0,'valid_endpoints',0,'invalid_endpoints',0, ...
    'kkt_hit_valid_endpoints',0,'kkt_hit_runs_with_active_pairs',0, ...
    'kkt_hit_pooled_active_pairs',0,'kkt_hit_median_run_active_mean_cosine',NaN, ...
    'kkt_hit_active_mean_cosine',NaN,'kkt_hit_active_frac_ge_095',NaN, ...
    'runs_with_zero_columns',0,'runs_with_inactive_components',0, ...
    'runs_with_pairs',0,'runs_with_active_pairs',0,'pooled_pairs',0, ...
    'pooled_active_pairs',0,'median_run_mean_cosine',NaN, ...
    'median_run_active_mean_cosine',NaN,'median_run_max_cosine',NaN, ...
    'median_endpoint_fit',NaN,'mean_cosine',NaN,'median_cosine',NaN, ...
    'q90_cosine',NaN,'max_cosine',NaN,'frac_ge_080',NaN,'frac_ge_090',NaN, ...
    'frac_ge_095',NaN,'active_mean_cosine',NaN,'active_median_cosine',NaN, ...
    'active_q90_cosine',NaN,'active_max_cosine',NaN, ...
    'active_frac_ge_080',NaN,'active_frac_ge_090',NaN,'active_frac_ge_095',NaN);
summ=repmat(summ0,3*nm,1);
for k=1:nm
    for n=1:3
        sub=by_run(strcmp(by_run.method,methods{k})&by_run.mode==n,:);
        x=vertcat(cosines{:,k,n}); y=vertcat(active_cosines{:,k,n});
        item=summ0; item.method=methods{k}; item.mode=n;
        item.present_runs=nnz(sub.file_present);
        item.valid_records=nnz(sub.record_valid);
        item.invalid_records=nnz(sub.file_present&~sub.record_valid);
        item.missing_runs=N-item.present_runs;
        item.known_kkt_runs=nnz(sub.kkt_hit_known);
        item.kkt_hit_runs=nnz(sub.kkt_hit);
        item.valid_endpoints=nnz(sub.endpoint_valid);
        item.invalid_endpoints=nnz(sub.record_valid&~sub.endpoint_valid);
        hit=sub.kkt_hit&sub.endpoint_valid;
        item.kkt_hit_valid_endpoints=nnz(hit);
        item.kkt_hit_runs_with_active_pairs=nnz(hit&sub.n_active_pairs>0);
        item.kkt_hit_median_run_active_mean_cosine=finite_median(sub.active_mean_cosine(hit));
        hit_cells=active_cosines(hit,k,n);
        hit_pairs=[];
        if ~isempty(hit_cells), hit_pairs=vertcat(hit_cells{:}); end
        item.kkt_hit_pooled_active_pairs=numel(hit_pairs);
        hit_stats=cosine_stats(hit_pairs);
        item.kkt_hit_active_mean_cosine=hit_stats(1);
        item.kkt_hit_active_frac_ge_095=hit_stats(7);
        item.runs_with_zero_columns=nnz(sub.endpoint_valid&sub.zero_columns>0);
        item.runs_with_inactive_components=nnz(sub.endpoint_valid&sub.inactive_components>0);
        item.runs_with_pairs=nnz(sub.n_pairs>0);
        item.runs_with_active_pairs=nnz(sub.n_active_pairs>0);
        item.pooled_pairs=numel(x); item.pooled_active_pairs=numel(y);
        item.median_run_mean_cosine=finite_median(sub.mean_cosine);
        item.median_run_active_mean_cosine=finite_median(sub.active_mean_cosine);
        item.median_run_max_cosine=finite_median(sub.max_cosine);
        item.median_endpoint_fit=finite_median(sub.endpoint_fit(sub.endpoint_valid));
        item=assign_stats(item,cosine_stats(x),'');
        item=assign_stats(item,cosine_stats(y),'active_');
        summ((k-1)*3+n)=item;
    end
end
summary=struct2table(summ);
summary.dataset=string(summary.dataset);
summary.method=string(summary.method);
if ~isfolder(outdir), mkdir(outdir); end
writetable(by_run,fullfile(outdir,'factor_collinearity_by_run.csv'));
writetable(summary,fullfile(outdir,'factor_collinearity_summary.csv'));
report=struct('dataset',dataset,'dims',dims,'rank',R,'methods',{methods}, ...
    'expected_starts',N,'time_budget',cfg.max_time,'kkt_target',cfg.kkt_target, ...
    'result_dir',result_dir,'by_run',by_run,'summary',summary, ...
    'cosines',{cosines},'active_cosines',{active_cosines}, ...
    'gram_matrices',{gram_matrices},'nonzero_col_indices',{nonzero_col_indices}, ...
    'active_col_indices',{active_col_indices}, ...
    'interpretation','Estimated factor collinearity at the last accepted point within budget.');
save(fullfile(outdir,'factor_collinearity.mat'),'report','-v7');
if make_plot, plot_run_means(report,outdir); end
fprintf('\n%s R=%d: factor collinearity of saved in-budget CP fits.\n',dataset,R);
disp(summary(:,{'method','mode','valid_endpoints','kkt_hit_runs', ...
    'runs_with_inactive_components','median_run_active_mean_cosine', ...
    'frac_ge_095','active_frac_ge_095'}));
fprintf('Saved factor collinearity statistics to %s\n',outdir);
end

function stats=cosine_stats(c)
stats=NaN(1,7);
if isempty(c), return; end
c=sort(c(:));
p=1+0.9*(numel(c)-1);
q90=c(floor(p))+(p-floor(p))*(c(ceil(p))-c(floor(p)));
stats=[mean(c),median(c),q90,max(c),mean(c>=.8),mean(c>=.9),mean(c>=.95)];
end

function item=assign_stats(item,s,prefix)
names={'mean_cosine','median_cosine','q90_cosine','max_cosine', ...
    'frac_ge_080','frac_ge_090','frac_ge_095'};
for i=1:numel(names)
    item.([prefix,names{i}])=s(i);
end
end

function m=finite_median(x)
x=x(isfinite(x));
m=NaN;
if ~isempty(x), m=median(x); end
end

function plot_run_means(report,outdir)
% One dot per valid in-budget run with at least one eligible column pair.
% KKT misses remain visible (crosses); other missing runs appear in counts.
methods=report.methods; nm=numel(methods); N=report.expected_starts;
data=report.by_run;
fig=figure('Visible','off','Color','w','Units','centimeters', ...
    'Position',[2,2,24,max(17,1.8*nm+4)]);
cleanup=onCleanup(@()close(fig)); %#ok<NASGU>
layout=tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
for n=1:3
    ax=nexttile(layout); hold(ax,'on'); labels=cell(1,nm);
    for k=1:nm
        sub=data(strcmp(data.method,methods{k})&data.mode==n,:);
        x=sub.active_mean_cosine; good=isfinite(x);
        hit=good&sub.kkt_hit; miss=good&~sub.kkt_hit;
        y=k+0.12*sin(1.9*sub.start);
        scatter(ax,x(hit),y(hit),15,[.13 .4 .7],'filled');
        scatter(ax,x(miss),y(miss),15,[.85 .33 .10],'x');
        if any(good)
            plot(ax,median(x(good)),k,'kd','MarkerSize',6,'MarkerFaceColor','w');
        end
        labels{k}=sprintf('%s (%d/%d)',methods{k},nnz(good),N);
    end
    set(ax,'YDir','reverse','FontSize',9,'TickLabelInterpreter','none');
    yticks(ax,1:nm); ylim(ax,[.5 nm+.5]); xlim(ax,[0 1]); grid(ax,'on');
    if n==1, yticklabels(ax,labels); else, yticklabels(ax,{}); end
    xlabel(ax,'Run mean active pair cosine'); title(ax,sprintf('Mode %d',n));
end
title(layout,{sprintf('%s, rank %d: globally active CP components',report.dataset,report.rank), ...
    'Filled: KKT hit; cross: miss; diamond: median; labels: comparable runs / starts'}, ...
    'Interpreter','none','FontSize',10);
exportgraphics(fig,fullfile(outdir,'factor_collinearity.pdf'),'ContentType','vector');
end
