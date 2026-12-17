function report=plot_paper_enron(result_dir,outdir,time_limit,show_figures,save_fig)
%PLOT_PAPER_ENRON Final Enron figure: two vertical panels and a shared legend.
% Reads the saved rank-5 manifest and accepted run histories. The top panel
% shows the pointwise median across ten starts; the lower panel shows the
% run with lowest valid in-budget terminal fit for each displayed method.
% The display cutoff does not change run selection. No solver runs.
%
% Use plot_paper_figures('enron', options) for repository defaults.
if nargin<3, time_limit=10; end
if nargin<4, show_figures=false; end
if nargin<5, save_fig=true; end
requested={'HER','GN','L-BFGS-B','AHALS-HFA-E-BF', ...
    'AHALS-HFB-E-BF','AHALS-HFB-R-AF','AHALS-HA-R-AF'};
if ~isempty(time_limit)
    validateattributes(time_limit,{'numeric'},{'scalar','real','finite','positive'});
end
assert(isfile(fullfile(result_dir,'manifest.mat'))&&isfolder(fullfile(result_dir,'runs')), ...
    'Expected the completed Enron rank-5 directory: %s.', result_dir);
M=load(fullfile(result_dir,'manifest.mat'),'cfg','metadata');
cfg=M.cfg; N=cfg.starts;
assert(cfg.datasets==1&&N==10&&isscalar(cfg.cases)&&cfg.cases.rank==5&&strcmp(cfg.cases.kind,'observed')&& ...
    ismember(lower(string(M.metadata.dataset_name)),["enron","enron_rebuilt"]), ...
    'This function expects a saved real Enron tensor run.');
methods=cellstr(string(cfg.methods(:))).';

% Resolve only exact method identifiers, or unique legacy names differing
% in punctuation (e.g. AHALS-HFBEBF vs AHALS-HFB-E-BF).
normalized=regexprep(upper(string(methods)),'[^A-Z0-9]','');
chosen=cell(1,numel(requested));
for q=1:numel(requested)
    if any(strcmp(methods,requested{q})), chosen{q}=requested{q}; continue; end
    match=find(normalized==regexprep(upper(string(requested{q})),'[^A-Z0-9]',''));
    assert(numel(match)==1,'Missing or ambiguous method %s in manifest.',requested{q});
    chosen{q}=methods{match};
end

methods=chosen;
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
if isempty(time_limit), stop_time=min(last_time,cfg.max_time);
else, stop_time=min(double(time_limit),cfg.max_time); end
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
save(fullfile(outdir,'enron_fit_curves.mat'),'report','cfg','-v7');
plot_family();
fprintf('Saved title-free Enron median and best-fit histories: %s\n',outdir);

    function plot_family()
        % The caption, not the graphics file, identifies which panel is
        % the pointwise median and which is the best terminal-fit run.
        vis='off'; if show_figures, vis='on'; end
        fig=figure('Color','w','Visible',vis,'Units','inches', ...
            'Position',[1,1,3.45,4.10]);
        lay=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
        % Two columns leave enough room for every method name at single-column width.
        legend_columns=2;
        labels=regexprep(requested,'^AHALS-(H.*)$','$1');
        palette=[0.000 0.447 0.741; 0.850 0.325 0.098; ...
            0.929 0.694 0.125; 0.494 0.184 0.556; ...
            0.466 0.674 0.188; 0.301 0.745 0.933; 0.635 0.078 0.184];
        styles_for_method={'-','--',':','-.','-','--',':'};
        data_sets={curves,best_curve}; value_fields={'median_f_data','f_data'};
        for p=1:2
            ax=nexttile(lay);hold(ax,'on');
            h=gobjects(K,1);
            for q=1:K
                T=data_sets{p}{q};y=T.(value_fields{p}); x=T.time_seconds;
                % Do not change stored values; break unavailable history
                % visually and display exact zero at a documented log floor.
                y(~isfinite(y))=NaN; y(y==0)=disp_floor;
                if isempty(x), x=NaN; y=NaN; end
                h(q)=stairs(ax,x,y,'LineWidth',1.1,'Color',palette(q,:), ...
                    'LineStyle',styles_for_method{q},'DisplayName',labels{q});
                if p==2 && isfinite(best_start(q))
                    v=trace{best_start(q),q};
                    if ~isempty(v)&&v(end,1)<=stop_time&&isfinite(v(end,2))&&v(end,2)>=0
                        yy=v(end,2);if yy==0,yy=disp_floor;end
                        plot(ax,v(end,1),yy,'o','Color',palette(q,:),'MarkerSize',3, ...
                            'HandleVisibility','off');
                    end
                end
            end
            set(ax,'YScale','log','FontSize',8,'Box','on','XGrid','on','YGrid','on');
            xlim(ax,[0,stop_time]);
            if stop_time==5, xticks(ax,0:5); end
            if stop_time==10, xticks(ax,0:2:10); end
            ylabel(ax,'Fitting objective f(U)');
            if p==2
                leg=legend(ax,h,labels,'Interpreter','none', ...
                    'NumColumns',legend_columns,'Orientation','horizontal', ...
                    'FontSize',7.5,'Box','off');
                leg.Layout.Tile='south';
                leg.ItemTokenSize=[16 8];
            end
        end
        xlabel(lay,'Elapsed time (s)');
        drawnow;
        exportgraphics(fig,fullfile(outdir,'enron_fitting_profiles.pdf'), ...
            'ContentType','vector','BackgroundColor','white');
        if save_fig, savefig(fig,fullfile(outdir,'enron_fitting_profiles.fig')); end
        if ~show_figures, close(fig); end
    end
end
