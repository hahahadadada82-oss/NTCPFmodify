function report = r4u_plot_real_median(result_dir,outdir,opts)
%R4U_PLOT_REAL_MEDIAN Pointwise median raw fit, gap, and best-run curves.
% The raw fit is the actual stored unregularized half-squared residual.
% The best run is selected by the final in-budget raw fit, not by a
% pointwise minimum across runs and not by the KKT hit time.
% report=r4u_plot_real_median(result_dir,outdir,opts)
% result_dir: one rank directory produced by r4u_run_real
% outdir: independent plot directory (default result_dir/pointwise_median)
% opts.methods: displayed method IDs (default ALL saved methods)
% opts.labels: optional explicit legend labels, in the same method order
% opts.time_points: number of uniform time samples (default 1201, plus early samples)
% opts.show_trials: show each start as a thin curve (default false)
% opts.time_limit: displayed time limit in seconds (default 50); [] uses actual maximum.
% opts.best_selection_mode: 'full_run' (default) selects by full in-budget
% terminal fit; 'within_plot_time' selects by last available fit at cutoff.
%
% Each start uses a fixed f_min equal to the smallest actual finite
% unregularized f_data seen at an accepted in-budget point, across EVERY
% saved method and iteration for that shared start. It is an empirical
% reference, not a known optimal value. Displaying a subset never changes it.
% The plotted thick line is the POINTWISE median over all saved starts, not
% one selected median-terminal-objective trajectory.
%
% Time comparison: the latest actual accepted value available by time t is
% held until the next record; after termination it remains the returned
% in-budget value (no extrapolated improvement or additional iterations).
% By default the display ends at 50 seconds; opts.time_limit=[] restores
% the longest actual selected runtime. This does not alter endpoint selection.
% The configured budget continues to define admissible fitting records.
% Iteration comparison: only indices actually recorded by EVERY start of
% that method are used. Nonfinite values/unavailable time records rank as
% Inf in the median rather than silently dropping failed starts.
% No solver, data regeneration, CP reconstruction, or Utrue is required.

if nargin<2 || isempty(outdir), outdir=fullfile(result_dir,'pointwise_median'); end
if nargin<3 || isempty(opts), opts=struct(); end
assert(isstruct(opts)&&isscalar(opts) && ...
    all(ismember(fieldnames(opts),{'methods','labels','time_points','show_trials','time_limit','best_selection_mode'})), ...
    'Use options methods, labels, time_points, show_trials, time_limit and/or best_selection_mode.');
if ~isfield(opts,'methods'), opts.methods={}; end
if ~isfield(opts,'labels'), opts.labels={}; end
if ~isfield(opts,'time_points'), opts.time_points=1201; end
if ~isfield(opts,'show_trials'), opts.show_trials=false; end
if ~isfield(opts,'time_limit'), opts.time_limit=50; end
if ~isfield(opts,'best_selection_mode'), opts.best_selection_mode='full_run'; end
opts.best_selection_mode=lower(char(string(opts.best_selection_mode)));
assert(ismember(opts.best_selection_mode,{'full_run','within_plot_time'}), ...
    'best_selection_mode must be full_run or within_plot_time.');
if ~isempty(opts.time_limit)
    validateattributes(opts.time_limit,{'numeric'},{'real','finite','scalar','positive'});
    opts.time_limit=double(opts.time_limit);
end
validateattributes(opts.time_points,{'numeric'},{'scalar','real','finite','integer','>=',2});
assert(islogical(opts.show_trials)&&isscalar(opts.show_trials),'show_trials must be logical.');
result_dir=char(string(result_dir)); outdir=char(string(outdir));
mf=fullfile(result_dir,'manifest.mat');
assert(isfile(mf),'Missing saved study manifest: %s',mf);
M=load(mf,'cfg','metadata','normY2'); cfg=M.cfg;
assert(cfg.datasets==1 && isscalar(cfg.cases) && ...
    strcmp(cfg.cases.kind,'observed'), 'Expected a saved real-data rank directory.');
assert(isfinite(cfg.max_time)&&cfg.max_time>0&&cfg.starts>=1, ...
    'Invalid saved time budget/start count.');
all_methods=cellstr(string(cfg.methods(:))).';
assert(~isempty(all_methods)&&numel(unique(all_methods))==numel(all_methods), ...
    'Malformed saved method list.');
methods=all_methods;
if ~isempty(opts.methods)
    methods=cellstr(string(opts.methods(:))).';
end
assert(numel(unique(methods))==numel(methods)&&all(ismember(methods,all_methods)), ...
    'Select distinct method IDs as saved in the manifest.');
if isempty(opts.labels)
    labels=regexprep(methods,'^AHALS-(H.*)$','$1');
else
    labels=cellstr(string(opts.labels(:))).';
    assert(numel(labels)==numel(methods)&&numel(unique(labels))==numel(labels), ...
        'Legend labels must be distinct and follow the selected method order.');
end
[~,showidx]=ismember(methods,all_methods);
J=numel(all_methods); N=cfg.starts; cid=cfg.cases.id;
traces=cell(N,J); shared=cell(N,1); fmin=Inf(N,1);
runtime_by_start=NaN(N,J);
endpoint_fit=Inf(N,J); endpoint_time=NaN(N,J); endpoint_iter=NaN(N,J);
for k=1:J
    name=all_methods{k}; suffix=regexprep(name,'[^a-zA-Z0-9]','_');
    for j=1:N
        id=sprintf('c%02d_d001_i%03d',cid,j);
        fn=fullfile(result_dir,'runs',[id,'_',suffix,'.mat']);
        assert(isfile(fn), 'Missing run %s. Complete all methods/starts first.',fn);
        S=load(fn,'result'); r=S.result;
        assert(strcmp(r.method,name)&&strcmp(r.problem_id,id)&& ...
            r.start==j&&r.dataset==1&&r.class_id==cid, 'Saved run identity differs: %s',fn);
        assert(r.xi==cfg.xi&&strcmp(r.stopping.rule,cfg.stopping_rule)&& ...
            r.stopping.tolerance==cfg.stop_tolerance, 'Saved stopping policy differs: %s',fn);
        if isfield(M,'normY2')
            assert(isfinite(r.normY2)&&abs(r.normY2-M.normY2)<=256*eps(max([1,r.normY2,M.normY2])), ...
                'Saved observation norm differs: %s',fn);
        end
        if k==1, shared{j}=r.U0;
        else, assert(isequaln(shared{j},r.U0),'Unpaired start %d: %s',j,fn); end
        assert(isfield(r,'runtime') && isnumeric(r.runtime) && ...
            isscalar(r.runtime) && isreal(r.runtime) && ...
            isfinite(r.runtime) && r.runtime>=0, 'Invalid saved solver runtime: %s',fn);
        runtime_by_start(j,k)=double(r.runtime);
        tr=r.trace; t=tr.t(:); it=tr.iter(:); f=tr.fit(:);
        a=tr.is_accepted(:);
        assert(numel(t)==numel(it)&&numel(t)==numel(f)&&numel(t)==numel(a)&& ...
            all(isfinite(t))&&all(t>=0)&&all(diff(t)>=0)&& ...
            all(isfinite(it))&&all(it>=0)&&all(it==fix(it))&&all(diff(it)>=0)&& ...
            all(a==0|a==1), 'Malformed scalar trace: %s',fn);
        take=a==1&t<=cfg.max_time;
        t=t(take); it=it(take); f=f(take);
        good=isfinite(f)&f>=0;
        if any(good), fmin(j)=min(fmin(j),min(f(good))); end
        f(~good)=Inf;
        traces{j,k}=struct('t',t,'iter',it,'f_data',f);
        if ~isempty(f)
            endpoint_fit(j,k)=f(end);
            endpoint_time(j,k)=t(end);
            endpoint_iter(j,k)=it(end);
        end
        clear S r tr
    end
    fprintf('[pointwise median] Read %d/%d methods (%d starts)\n',k,J,N);
end
assert(all(isfinite(fmin)),'A start has no finite in-budget reference objective.');

% Only DISPLAYED methods determine the actual plot horizon. Unselected
% methods are still read to preserve the empirical f_min reference.
selected_runtime=runtime_by_start(:,showidx);
[actual_time_max,imax]=max(selected_runtime(:));
assert(isfinite(actual_time_max)&&actual_time_max>0, ...
    'The requested methods have no positive actual solver runtime.');
[slowest_start,slowest_method_index]=ind2sub(size(selected_runtime),imax);
plot_time_max=actual_time_max;
if ~isempty(opts.time_limit), plot_time_max=opts.time_limit; end
fprintf('[pointwise median] Display limit = %.9g seconds; longest actual run = %.9g seconds (%s, start %d).\n', ...
    plot_time_max,actual_time_max,methods{slowest_method_index},slowest_start);
% Rebuild the grid over the actual display range, keeping extra early points.
T=unique([linspace(0,plot_time_max,opts.time_points), ...
    plot_time_max*logspace(-7,0,201),plot_time_max]).';
D=numel(methods);
time_median=Inf(numel(T),D); time_valid=zeros(numel(T),D);
time_record_span=zeros(numel(T),D); time_trials=cell(D,1);
iteration_index=cell(D,1); iteration_median=cell(D,1);
iteration_valid=cell(D,1); iteration_trials=cell(D,1);
raw_time_median=Inf(numel(T),D); raw_time_trials=cell(D,1);
raw_iteration_median=cell(D,1); raw_iteration_trials=cell(D,1);
for h=1:D
    k=showidx(h); Ft=Inf(N,numel(T)); FtRaw=Inf(N,numel(T));
    span=zeros(1,numel(T));
    common_iter=[]; iter_vals=cell(N,1); iter_f=cell(N,1); iter_raw=cell(N,1);
    for j=1:N
        r=traces{j,k}; gap=max(0,r.f_data-fmin(j));
        [x,ix]=unique(r.t,'last'); y=gap(ix); y_raw=r.f_data(ix);
        % Index scan uses previous ACTUAL record, not linear interpolation.
        % Handle zero/one/duplicate time stamps without interp1 errors.
        p=0;
        for q=1:numel(T)
            while p<numel(x)&&x(p+1)<=T(q), p=p+1; end
            if p>0, Ft(j,q)=y(p); FtRaw(j,q)=y_raw(p); end
        end
        if ~isempty(x), span=span+(T.'>=x(1)&T.'<=x(end)); end
        [ixv,last]=unique(r.iter,'last');
        iter_vals{j}=ixv; iter_f{j}=gap(last); iter_raw{j}=r.f_data(last);
        if j==1, common_iter=ixv;
        else, common_iter=intersect(common_iter,ixv); end
    end
    time_median(:,h)=median(Ft,1).';
    time_valid(:,h)=sum(isfinite(Ft),1).';
    time_record_span(:,h)=span(:);
    time_trials{h}=Ft;
    raw_time_median(:,h)=median(FtRaw,1).';
    raw_time_trials{h}=FtRaw;
    Fi=Inf(N,numel(common_iter)); FiRaw=Inf(N,numel(common_iter));
    if ~isempty(common_iter)
        for j=1:N
            [ok,loc]=ismember(common_iter,iter_vals{j});
            assert(all(ok),'Internal iteration support error.');
            Fi(j,:)=iter_f{j}(loc).';
            FiRaw(j,:)=iter_raw{j}(loc).';
        end
    end
    iteration_index{h}=common_iter;
    iteration_median{h}=median(Fi,1).';
    iteration_valid{h}=sum(isfinite(Fi),1).';
    iteration_trials{h}=Fi;
    raw_iteration_median{h}=median(FiRaw,1).';
    raw_iteration_trials{h}=FiRaw;
end

% Choose exactly one ACTUAL start per method. Full-run selection preserves
% the previous definition. The optional time-window policy instead ranks
% the last accepted record available by the selected cutoff.
selection_fit=endpoint_fit;
selection_time=endpoint_time;
selection_iter=endpoint_iter;
if strcmp(opts.best_selection_mode,'within_plot_time')
    for h=1:D
        k=showidx(h);
        for j=1:N
            r=traces{j,k};
            pos=find(r.t<=plot_time_max,1,'last');
            selection_fit(j,k)=Inf;
            selection_time(j,k)=NaN;
            selection_iter(j,k)=NaN;
            if ~isempty(pos)
                selection_fit(j,k)=r.f_data(pos);
                selection_time(j,k)=r.t(pos);
                selection_iter(j,k)=r.iter(pos);
            end
        end
    end
end
best_start=NaN(D,1); best_endpoint=Inf(D,1);
best_selection_fit=Inf(D,1); best_selection_time=NaN(D,1);
best_selection_iter=NaN(D,1);
best_runtime=NaN(D,1); best_endpoint_time=NaN(D,1);
best_endpoint_iter=NaN(D,1);
best_t=cell(D,1); best_ft=cell(D,1);
best_i=cell(D,1); best_fi=cell(D,1);
best_trace_rows=table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'method','start','outer_iteration','time_seconds','f_data'});
for h=1:D
    k=showidx(h);
    [v,j]=min(selection_fit(:,k));
    if ~isfinite(v)
        warning('R4U:NoBestRealRun','No finite final in-budget value for %s.',methods{h});
        continue;
    end
    best_start(h)=j; best_endpoint(h)=endpoint_fit(j,k);
    best_selection_fit(h)=v;
    best_selection_time(h)=selection_time(j,k);
    best_selection_iter(h)=selection_iter(j,k);
    best_runtime(h)=runtime_by_start(j,k);
    best_endpoint_time(h)=endpoint_time(j,k);
    best_endpoint_iter(h)=endpoint_iter(j,k);
    r=traces{j,k};
    [best_t{h},idx]=unique(r.t,'last'); best_ft{h}=r.f_data(idx);
    if strcmp(opts.best_selection_mode,'within_plot_time')
        keep=r.t<=plot_time_max;
        r_iter=r.iter(keep); r_fit=r.f_data(keep);
    else
        r_iter=r.iter; r_fit=r.f_data;
    end
    [best_i{h},idx]=unique(r_iter,'last'); best_fi{h}=r_fit(idx);
    L=numel(r.t);
    best_trace_rows=[best_trace_rows;table(repmat(string(methods{h}),L,1), ...
        repmat(j,L,1),r.iter(:),r.t(:),r.f_data(:), ...
        'VariableNames',best_trace_rows.Properties.VariableNames)]; %#ok<AGROW>
end
finite_best_runtime=best_runtime(isfinite(best_runtime));
assert(~isempty(finite_best_runtime)&&max(finite_best_runtime)>0, ...
    'No best run with positive actual solver runtime.');
best_actual_time_max=max(finite_best_runtime);
best_plot_time_max=best_actual_time_max;
if ~isempty(opts.time_limit), best_plot_time_max=opts.time_limit; end

% Explicitly truncate the time DISPLAY data as well as the axes. Do not
% pass post-cutoff samples to plotting, since they can affect autoscaling.
% If the run continues beyond the cutoff, the preceding actual output is
% available at the boundary (zero-order hold, no invented improvement).
best_plot_t=cell(D,1); best_plot_ft=cell(D,1);
best_visible_rows=table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1),false(0,1), ...
    'VariableNames',{'method','start','time_seconds','f_data','held_at_cutoff'});
for h=1:D
    t=best_t{h}(:); f=best_ft{h}(:);
    take=t<=best_plot_time_max;
    x=t(take); y=f(take); held=false(numel(x),1);
    if ~isempty(x) && x(end)<best_plot_time_max && ...
            (any(t>best_plot_time_max) || best_runtime(h)>best_plot_time_max)
        x(end+1,1)=best_plot_time_max; y(end+1,1)=y(end);
        held(end+1,1)=true;
    end
    best_plot_t{h}=x; best_plot_ft{h}=y;
    assert(isempty(x)||all(x<=best_plot_time_max),'Best time trace exceeds the display limit.');
    L=numel(x);
    best_visible_rows=[best_visible_rows;table(repmat(string(methods{h}),L,1), ...
        repmat(best_start(h),L,1),x,y,held, ...
        'VariableNames',best_visible_rows.Properties.VariableNames)]; %#ok<AGROW>
end
% Raw values are never shifted by f_min. A positive floor is used only
% for exact zeros on the log axis; saved CSV/MAT values remain unchanged.
raw_positive=raw_time_median(isfinite(raw_time_median)&raw_time_median>0);
for h=1:D
    v=raw_iteration_median{h};
    raw_positive=[raw_positive;v(isfinite(v)&v>0)]; %#ok<AGROW>
    v=best_ft{h};
    raw_positive=[raw_positive;v(isfinite(v)&v>0)]; %#ok<AGROW>
    v=best_fi{h};
    raw_positive=[raw_positive;v(isfinite(v)&v>0)]; %#ok<AGROW>
    if opts.show_trials
        v=raw_time_trials{h}; raw_positive=[raw_positive;v(isfinite(v)&v>0)]; %#ok<AGROW>
        v=raw_iteration_trials{h}; raw_positive=[raw_positive;v(isfinite(v)&v>0)]; %#ok<AGROW>
    end
end
raw_display_floor=1e-16;
if ~isempty(raw_positive), raw_display_floor=max(realmin,min(raw_positive)*0.1); end
% Keep exact zeros and Inf in stored data, only clip exact zeros for log plot.
positive=time_median(isfinite(time_median)&time_median>0);
for h=1:D
    v=iteration_median{h}; positive=[positive;v(isfinite(v)&v>0)]; %#ok<AGROW>
end
display_floor=1e-16;
if ~isempty(positive), display_floor=max(realmin,min(positive)*0.1); end
if ~isfolder(outdir), mkdir(outdir); end
names=matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(methods));
writetable(table(string(methods(:)),min(selected_runtime,[],1).', ...
    median(selected_runtime,1).',max(selected_runtime,[],1).', ...
    'VariableNames',{'method','min_runtime_seconds','median_runtime_seconds','max_runtime_seconds'}), ...
    fullfile(outdir,'median_plot_runtime_summary.csv'));
writetable(addvars(array2table(time_median,'VariableNames',names),T, ...
    'Before',1,'NewVariableNames','time_seconds'),fullfile(outdir,'median_gap_time.csv'));
writetable(addvars(array2table(time_valid,'VariableNames',names),T, ...
    'Before',1,'NewVariableNames','time_seconds'),fullfile(outdir,'finite_time_counts.csv'));
writetable(addvars(array2table(time_record_span,'VariableNames',names),T, ...
    'Before',1,'NewVariableNames','time_seconds'),fullfile(outdir,'recorded_time_span_counts.csv'));
writetable(table((1:N).',fmin,'VariableNames',{'start','best_observed_f_data'}), ...
    fullfile(outdir,'gap_reference.csv'));
iter_rows=table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'method','outer_iteration','median_objective_gap','finite_starts'});
for h=1:D
    L=numel(iteration_index{h});
    iter_rows=[iter_rows;table(repmat(string(methods{h}),L,1), ...
        iteration_index{h}(:),iteration_median{h}(:),iteration_valid{h}(:), ...
        'VariableNames',iter_rows.Properties.VariableNames)]; %#ok<AGROW>
end
writetable(iter_rows,fullfile(outdir,'median_gap_iteration.csv'));
writetable(addvars(array2table(raw_time_median,'VariableNames',names),T, ...
    'Before',1,'NewVariableNames','time_seconds'),fullfile(outdir,'median_fit_time.csv'));
raw_iter_rows=table(strings(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'method','outer_iteration','median_f_data','finite_starts'});
for h=1:D
    L=numel(iteration_index{h});
    raw_iter_rows=[raw_iter_rows;table(repmat(string(methods{h}),L,1), ...
        iteration_index{h}(:),raw_iteration_median{h}(:),iteration_valid{h}(:), ...
        'VariableNames',raw_iter_rows.Properties.VariableNames)]; %#ok<AGROW>
end
writetable(raw_iter_rows,fullfile(outdir,'median_fit_iteration.csv'));
selected_endpoint=endpoint_fit(:,showidx);
best_summary=table(string(methods(:)),best_start,best_endpoint, ...
    median(selected_endpoint,1).',best_runtime,best_endpoint_time,best_endpoint_iter, ...
    sum(isfinite(selected_endpoint),1).',best_selection_fit,best_selection_time,best_selection_iter, ...
    repmat(string(opts.best_selection_mode),D,1), ...
    'VariableNames',{'method','best_start','best_final_f_data','median_final_f_data', ...
    'best_runtime_seconds','best_endpoint_time_seconds','best_endpoint_iteration','finite_final_runs', ...
    'selection_f_data','selection_time_seconds','selection_iteration','selection_mode'});
writetable(best_summary,fullfile(outdir,'best_run_summary.csv'));
writetable(best_trace_rows,fullfile(outdir,'best_fit_trajectories.csv'));
writetable(best_visible_rows,fullfile(outdir,'best_fit_time_visible.csv'));

name=cfg.cases.name; if isfield(M,'metadata')&&isfield(M.metadata,'dataset_name')
    name=char(string(M.metadata.dataset_name));
end
plot_args={name,cfg.cases.rank,N,plot_time_max,methods,labels,T,time_median,time_trials, ...
    iteration_index,iteration_median,iteration_trials,display_floor,opts.show_trials};
g_both=render_fit_plot(fullfile(outdir,'median_gap.pdf'),'both',plot_args{:},'gap');
g_time=render_fit_plot(fullfile(outdir,'median_gap_time.pdf'),'time',plot_args{:},'gap');
render_fit_plot(fullfile(outdir,'median_gap_iteration.pdf'),'iteration',plot_args{:},'gap');
raw_args={name,cfg.cases.rank,N,plot_time_max,methods,labels,T,raw_time_median, ...
    raw_time_trials,iteration_index,raw_iteration_median,raw_iteration_trials, ...
    raw_display_floor,opts.show_trials};
m_both=render_fit_plot(fullfile(outdir,'median_fit.pdf'),'both',raw_args{:},'raw_median');
m_time=render_fit_plot(fullfile(outdir,'median_fit_time.pdf'),'time',raw_args{:},'raw_median');
render_fit_plot(fullfile(outdir,'median_fit_iteration.pdf'),'iteration',raw_args{:},'raw_median');
best_args={name,cfg.cases.rank,N,best_plot_time_max,methods,labels,best_plot_t,best_plot_ft, ...
    {},best_i,best_fi,{},raw_display_floor,false};
b_both=render_fit_plot(fullfile(outdir,'best_fit.pdf'),'both',best_args{:},'best');
b_time=render_fit_plot(fullfile(outdir,'best_fit_time.pdf'),'time',best_args{:},'best');
render_fit_plot(fullfile(outdir,'best_fit_iteration.pdf'),'iteration',best_args{:},'best');
axis_pdf=["median_gap.pdf";"median_gap_time.pdf";"median_fit.pdf";"median_fit_time.pdf"; ...
    "best_fit.pdf";"best_fit_time.pdf"];
axis_limits=[g_both;g_time;m_both;m_time;b_both;b_time];
axis_requested=[repmat(plot_time_max,4,1);repmat(best_plot_time_max,2,1)];
writetable(table(axis_pdf,axis_requested,axis_limits(:,1),axis_limits(:,2), ...
    'VariableNames',{'pdf','requested_seconds','actual_xmin_seconds','actual_xmax_seconds'}), ...
    fullfile(outdir,'plot_axis_limits.csv'));
policy=struct('reference','Per-start minimum across every saved method and every finite accepted in-budget f_data record; not an optimum.', ...
    'median','Pointwise median across all starts; raw unregularized half-squared data-fit gap.', ...
    'time','Previous actual accepted point; hold last in-budget output after end, no extrapolated improvement.', ...
    'time_horizon','Requested display cutoff (default 50 seconds); [] uses maximum actual solver runtime of displayed trials. Full-run best selection remains unchanged unless explicitly set to within_plot_time.', ...
    'iteration','Intersection of actual in-budget iteration indices across starts of each method, duplicate indices use latest record.', ...
    'invalid','Nonfinite/unavailable fit ranks Inf, not dropped; Inf medians are not displayed, count files retain availability.', ...
    'zero_display','Exact zero values plotted at a positive display floor; exact values retained in CSV/MAT.', ...
    'raw_fit','Actual unregularized half-squared fitting residual, not f minus reference.', ...
    'best_fit',opts.best_selection_mode, ...
    'best_display','Actual time records explicitly cut to plot limit. Last available value held to cutoff only if solver continued; full trajectory retained separately.', ...
    'best_time_horizon','Same requested display cutoff; [] uses maximum actual solver runtime among selected best runs.');
report=struct('methods',{methods},'legend_labels',{labels},'all_methods',{all_methods},'dataset',name, ...
    'rank',cfg.cases.rank,'starts',N,'max_time',cfg.max_time,'fmin',fmin, ...
    'plot_time_max',plot_time_max,'actual_time_max',actual_time_max,'selected_runtime',selected_runtime, ...
    'slowest_method',methods{slowest_method_index},'slowest_start',slowest_start, ...
    'time',T,'time_median',time_median,'time_trials',{time_trials}, ...
    'time_valid',time_valid,'time_record_span',time_record_span, ...
    'iteration_index',{iteration_index},'iteration_median',{iteration_median}, ...
    'iteration_trials',{iteration_trials},'iteration_valid',{iteration_valid}, ...
    'display_floor',display_floor,'policy',policy,'result_dir',result_dir,'outdir',outdir);
save(fullfile(outdir,'median_gap_curves.mat'),'report','-v7');
raw_report=struct('methods',{methods},'legend_labels',{labels},'starts',N, ...
    'dataset',name,'rank',cfg.cases.rank,'plot_time_max',plot_time_max,'actual_time_max',actual_time_max, ...
    'time',T,'time_median',raw_time_median,'time_trials',{raw_time_trials}, ...
    'iteration_index',{iteration_index},'iteration_median',{raw_iteration_median}, ...
    'iteration_trials',{raw_iteration_trials},'time_valid',time_valid, ...
    'iteration_valid',{iteration_valid},'endpoint_fit',selected_endpoint, ...
    'display_floor',raw_display_floor,'policy',policy);
save(fullfile(outdir,'median_fit_curves.mat'),'raw_report','-v7');
best_report=struct('methods',{methods},'legend_labels',{labels},'starts',N, ...
    'dataset',name,'rank',cfg.cases.rank,'plot_time_max',best_plot_time_max,'actual_time_max',best_actual_time_max, ...
    'summary',best_summary,'time',{best_plot_t},'time_fit',{best_plot_ft}, ...
    'full_time',{best_t},'full_time_fit',{best_ft},'selection_mode',opts.best_selection_mode, ...
    'iteration_index',{best_i},'iteration_fit',{best_fi}, ...
    'display_floor',raw_display_floor,'policy',policy);
save(fullfile(outdir,'best_fit_curves.mat'),'best_report','-v7');
report.raw_fit=raw_report; report.best_fit=best_report;
fprintf('[pointwise median] %d starts. Saved raw-fit median, gap median, and best-run plots in %s\n',N,outdir);
fprintf('[best run] Display limit = %.9g seconds; maximum actual best-run time = %.9g seconds.\n',best_plot_time_max,best_actual_time_max);
disp(best_summary);
fprintf('[pointwise median] Exact zero gaps use positive plot floor %.3g.\n',display_floor);
end

function checked_xlim=render_fit_plot(filename,mode,name,R,N,plot_time_max,methods,labels,T,tm,tt,ix,im,it,floorvalue,show_trials,kind)
D=numel(methods); panels={'iteration','time'};
if ~strcmp(mode,'both'), panels={mode}; end
width=31; if numel(panels)==1, width=19; end
fig=figure('Visible','off','Color','w','Units','centimeters', ...
    'Position',[2 2 width max(11,9+ceil(D/4)*0.56)]);
guard=onCleanup(@()close(fig)); %#ok<NASGU>
layout=tiledlayout(fig,1,numel(panels),'TileSpacing','compact','Padding','compact');
colors=lines(D); ls={'-','--',':','-.'};
axeslist=gobjects(numel(panels),1);
checked_xlim=[NaN NaN];
for p=1:numel(panels)
    ax=nexttile(layout); axeslist(p)=ax; hold(ax,'on');
    handles=gobjects(D,1);
    for h=1:D
        c=colors(h,:); st=ls{mod(h-1,4)+1};
        if strcmp(panels{p},'time')
            if strcmp(kind,'best')
                x=T{h}; y=tm{h}; trials=[]; painter=@stairs;
            else
                x=T; y=tm(:,h); trials=tt{h}; painter=@stairs;
            end
        else
            x=ix{h}; y=im{h}; painter=@plot;
            if strcmp(kind,'best'), trials=[]; else, trials=it{h}; end
        end
        if show_trials && ~isempty(x)
            light=.78+.22*c;
            for j=1:N
                painter(ax,x,display_value(trials(j,:).',floorvalue), ...
                    'Color',light,'LineWidth',.35,'HandleVisibility','off');
            end
        end
        if isempty(x), x=NaN; y=NaN; end
        handles(h)=painter(ax,x,display_value(y,floorvalue), ...
            'Color',c,'LineStyle',st,'LineWidth',1.5,'DisplayName',labels{h});
        if strcmp(kind,'best') && isfinite(x(end)) && isfinite(y(end))
            plot(ax,x(end),display_value(y(end),floorvalue),'Marker','o','MarkerSize',4, ...
                'Color',c,'LineStyle','none','HandleVisibility','off');
        elseif numel(x)==1 && isfinite(x)
            plot(ax,x,display_value(y,floorvalue),'Marker','o','MarkerSize',4, ...
                'Color',c,'LineStyle','none','HandleVisibility','off');
        end
    end
    set(ax,'YScale','log','FontSize',10); grid(ax,'on'); box(ax,'on');
    if strcmp(kind,'gap')
        ylabel(ax,'Median objective gap $f-f_{\min}$','Interpreter','latex');
    elseif strcmp(kind,'raw_median')
        ylabel(ax,'Median fitting objective $f(U)$','Interpreter','latex');
    else
        ylabel(ax,'Fitting objective $f(U)$','Interpreter','latex');
    end
    if strcmp(panels{p},'time')
        xlabel(ax,'Elapsed seconds'); xlim(ax,[0 plot_time_max]);
        if strcmp(kind,'best'), title(ax,sprintf('Best-run history, 0-%g s',plot_time_max),'FontSize',10);
        else, title(ax,'Last available in-budget output','FontSize',10); end
    else
        xlabel(ax,'Outer iterations');
        if strcmp(kind,'best'), title(ax,'Actual best-run iteration history','FontSize',10);
        else, title(ax,'Common recorded iteration support','FontSize',10); end
    end
end
% Best time and iteration panels may contain different visible ranges.
if numel(axeslist)>1 && ~strcmp(kind,'best'), linkaxes(axeslist,'y'); end
leg=legend(axeslist(end),handles,labels,'Interpreter','none', ...
    'NumColumns',min(4,D),'FontSize',9); leg.Layout.Tile='south';
if strcmp(kind,'best')
    desc=sprintf('best terminal fitting objective among %d starts',N);
else
    desc=sprintf('pointwise median of %d starts',N);
end
title(layout,sprintf('%s, rank %d; %s',name,R,desc), ...
    'Interpreter','none','FontSize',10);
% Reapply limits AFTER layout/legend creation, force manual scaling, and
% verify the actual axes immediately before PDF export.
time_panel=find(strcmp(panels,'time'),1);
if ~isempty(time_panel)
    tax=axeslist(time_panel);
    set(tax,'XLim',[0 plot_time_max],'XLimMode','manual');
    drawnow;
    checked_xlim=get(tax,'XLim');
    assert(max(abs(checked_xlim-[0 plot_time_max]))<=1e-10*max(1,plot_time_max), ...
        'Time axis does not match the requested cutoff.');
    [~,nm,ext]=fileparts(filename);
    fprintf('[verified time axis] %s%s: [%.9g, %.9g] s\n',nm,ext,checked_xlim);
end
exportgraphics(fig,filename,'ContentType','vector');
end

function y=display_value(v,floorvalue)
y=v(:); finite=isfinite(y); y(~finite)=NaN; y(finite)=max(y(finite),floorvalue);
end
