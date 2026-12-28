function report=r4u_plot_mnist_fit(result_dir,outdir,opts)
% R4U_PLOT_MNIST_FIT Raw objective time histories from actual saved runs.
% Plot pointwise median (last actual record held until next; no interpolation)
% and actual BEST TERMINAL-objective run selected independently of display
% time cutoff. No solver/native adapter or data preparation is invoked.
if nargin<2||isempty(outdir), outdir=fullfile(result_dir,'median10'); end
if nargin<3||isempty(opts), opts=struct(); end
assert(isstruct(opts)&&isscalar(opts)&&all(ismember(fieldnames(opts),{'methods','time_limit'})), ...
    'Options are methods and time_limit.');
if ~isfield(opts,'methods'), opts.methods={}; end
if ~isfield(opts,'time_limit'), opts.time_limit=[]; end
if ~isempty(opts.time_limit)
    validateattributes(opts.time_limit,{'numeric'},{'scalar','real','finite','positive'});
end
M=load(fullfile(result_dir,'manifest.mat'),'cfg','metadata');
cfg=M.cfg; N=cfg.starts;
assert(cfg.datasets==1&&isscalar(cfg.cases)&&strcmp(cfg.cases.kind,'observed')&& ...
    strcmp(char(string(M.metadata.dataset_name)),'mnist'), ...
    'This function expects a real MNIST training-tensor run.');
methods=cellstr(string(cfg.methods(:))).';
if ~isempty(opts.methods), methods=cellstr(string(opts.methods(:))).'; end
assert(~isempty(methods)&&numel(unique(methods))==numel(methods)&&all(ismember(methods,cfg.methods)), ...
    'Select distinct methods saved in the manifest.');
K=numel(methods); trace=cell(N,K); starts=cell(N,1); terminal=Inf(N,K);
last_time=0;
for k=1:K
    method=methods{k};
    for j=1:N
        id=sprintf('c%02d_d001_i%03d',cfg.cases.id,j);
        filename=fullfile(result_dir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
        assert(isfile(filename),'Complete the selected paired run first: %s',filename);
        S=load(filename,'result'); r=S.result;
        assert(strcmp(r.method,method)&&strcmp(r.problem_id,id)&&r.start==j&&r.class_id==cfg.cases.id, ...
            'Invalid run identity: %s.',filename);
        if k==1, starts{j}=r.U0;
        else, assert(isequaln(r.U0,starts{j}),'Unpaired initial factors: %s.',filename); end
        assert(r.xi==cfg.xi&&strcmp(r.stopping.rule,cfg.stopping_rule)&& ...
            r.stopping.tolerance==cfg.stop_tolerance,'Saved stopping policy differs.');
        t=double(r.trace.t(:)); f=double(r.trace.fit(:)); a=r.trace.is_accepted(:);
        assert(numel(t)==numel(f)&&numel(t)==numel(a)&&all(isfinite(t)&t>=0)&&all(diff(t)>=0)&& ...
            all(a==0|a==1),'Malformed scalar trace in %s.',filename);
        take=logical(a)&t<=cfg.max_time;
        index=find(take);
        endpoint=r.budget_endpoint;
        if isempty(index)
            assert(~endpoint.valid,'Saved endpoint cannot be valid without any in-budget accepted records.');
        else
            assert(endpoint.trace_index==index(end)&&isequaln(endpoint.fit,f(index(end)))&& ...
                endpoint.time==t(index(end)), ...
                'Budget endpoint and final accepted scalar record differ: %s.',filename);
            if endpoint.valid&&isfinite(endpoint.fit)&&endpoint.fit>=0
                terminal(j,k)=endpoint.fit;
            end
        end
        t=t(take); f=f(take);
        % Keep true failures/unavailable values explicitly in the histories.
        f(~isfinite(f)|f<0)=Inf;
        [t,keep]=unique(t,'last'); f=f(keep);
        trace{j,k}=[t,f];
        if ~isempty(t), last_time=max(last_time,t(end)); end
        clear S r endpoint
    end
end
assert(last_time>0,'No positive recorded wall-clock times across selected runs.');
if isempty(opts.time_limit), stop_time=min(last_time,cfg.max_time);
else, stop_time=min(double(opts.time_limit),cfg.max_time); end
% Every actual event is retained, not a uniform time interpolation.
curves=cell(1,K); best_curve=cell(1,K); best_start=nan(1,K);
median_rows=cell(1,K); best_rows=cell(1,K);
disp_floor=Inf;
for k=1:K
    grid=[0;stop_time];
    for j=1:N
        v=trace{j,k}; grid=[grid;v(v(:,1)<=stop_time,1)]; %#ok<AGROW>
    end
    grid=unique(grid);
    values=Inf(numel(grid),N);
    for j=1:N
        v=trace{j,k}; pos=0;
        for h=1:numel(grid)
            while pos<size(v,1)&&v(pos+1,1)<=grid(h), pos=pos+1; end
            if pos>0, values(h,j)=v(pos,2); end
        end
    end
    med=median(values,2); count=sum(isfinite(values),2);
    curves{k}=table(grid,med,count,'VariableNames',{'time_seconds','median_f_data','finite_starts'});
    median_rows{k}=addvars(curves{k},repmat(string(methods{k}),numel(grid),1), ...
        'Before',1,'NewVariableNames','method');

    [best_value,j]=min(terminal(:,k));
    if isfinite(best_value)
        best_start(k)=j;
        v=trace{j,k}; v=v(v(:,1)<=stop_time,:);
        best_curve{k}=table(v(:,1),v(:,2), ...
            'VariableNames',{'time_seconds','f_data'});
        best_rows{k}=addvars(best_curve{k},repmat(string(methods{k}),size(v,1),1), ...
            repmat(j,size(v,1),1),'Before',1,'NewVariableNames',{'method','best_terminal_start'});
    else
        best_curve{k}=table(zeros(0,1),zeros(0,1),'VariableNames',{'time_seconds','f_data'});
        best_rows{k}=addvars(best_curve{k},strings(0,1),zeros(0,1), ...
            'Before',1,'NewVariableNames',{'method','best_terminal_start'});
    end
    pos=[med(isfinite(med)&med>0);best_curve{k}.f_data(isfinite(best_curve{k}.f_data)&best_curve{k}.f_data>0)];
    if ~isempty(pos), disp_floor=min(disp_floor,min(pos)*0.1); end
end
if ~isfinite(disp_floor)||disp_floor<=0, disp_floor=eps; end
if ~isfolder(outdir), mkdir(outdir); end
writetable(vertcat(median_rows{:}),fullfile(outdir,'median_fit_time.csv'));
writetable(vertcat(best_rows{:}),fullfile(outdir,'best_fit_time.csv'));
best_value=min(terminal,[],1);
selection=table(string(methods(:)),best_start(:),best_value(:), ...
    'VariableNames',{'method','best_terminal_start','best_terminal_f_data'});
writetable(selection,fullfile(outdir,'best_terminal_selection.csv'));
report=struct('methods',{methods},'median_curves',{curves},'best_curves',{best_curve}, ...
    'best_start',best_start,'terminal_fit',terminal,'time_limit',stop_time,'display_floor',disp_floor);
save(fullfile(outdir,'mnist_fit_curves.mat'),'report','cfg','-v7');
plot_family(curves,'median_f_data','Pointwise median across starts','median_fit_time.pdf');
plot_family(best_curve,'f_data','Actual best-terminal-objective run','best_fit_time.pdf');
fprintf('Saved raw median and best-fit histories: %s\n',outdir);

    function plot_family(items,value_field,description,filename)
        fig=figure('Color','w','Visible','off','Units','centimeters','Position',[1,1,18,11.5]);
        cleaner=onCleanup(@()close(fig)); %#ok<NASGU>
        ax=axes(fig); hold(ax,'on'); palette=lines(K); styles={'-','--',':','-.'};
        h=gobjects(K,1);
        for q=1:K
            T=items{q}; y=T.(value_field);
            % NaNs break unavailable/nonfinite portions; zeros are clipped ONLY visually.
            y(~isfinite(y))=NaN; y(y==0)=disp_floor;
            x=T.time_seconds;
            if isempty(x), x=NaN; y=NaN; end
            h(q)=stairs(ax,x,y,'LineWidth',1.35, ...
                'Color',palette(q,:),'LineStyle',styles{1+mod(q-1,numel(styles))}, ...
                'DisplayName',methods{q});
        end
        set(ax, 'YScale', 'log', ...
        'XGrid', 'on', ...
        'YGrid', 'on', ...
        'Box', 'on');
        xlim(ax,[0,stop_time]); xlabel(ax,'Elapsed time (s)'); ylabel(ax,'Fitting objective f(U)');
        title(ax,{sprintf('MNIST training tensor, rank %d, %d starts',cfg.cases.rank,N),description});
        legend(ax,h,'Interpreter','none','Location','southoutside','NumColumns',min(4,K));
        exportgraphics(fig,fullfile(outdir,filename),'ContentType','vector');
    end
end
