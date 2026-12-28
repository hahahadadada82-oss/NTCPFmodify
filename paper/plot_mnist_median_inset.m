function outfile = plot_mnist_median_inset(result_dir,output_dir)
%PLOT_MNIST_MEDIAN_INSET  Title-free median curve with an embedded zoom inset.
% Run with the default study or pass its rank directory and output folder:
%   plot_mnist_median_inset
% Reads the completed MNIST manifest and runs/. No decomposition, classifier,
% Python, or previously truncated median CSV is needed.
% Main axes: 0--100 s; inset: 0--5 s. Wide, shallow paper figure.
% Seven legend entries per row; identical median objective data.
% Thin dashed zoom box and subtle connector line; no internal titles.

%% ========================= USER SETTINGS =========================
repo=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(result_dir)
    result_dir=fullfile(repo,'allatonce','results','real_data', ...
    'mnist_inductive_train1000_R20_s10_seed1_kkt1e4_d03_off','mnist','rank_20');
end
if nargin<2, output_dir=''; end
% If the default does not exist, a directory selection dialog opens.
cfg.methods={};        % {} = all completed methods (11 in the paper)
% Example:
% cfg.methods={'AHALS','HER','GN','L-BFGS-B','AHALS-HFB-E-BF','AHALS-HFB-E-AF'};
cfg.full_time=100;     % overall panel, seconds
cfg.zoom_time=5;      % enlarged early-time panel, seconds
cfg.full_ylim=[];     % [] = automatic log range, or e.g. [1e3 1e5]
cfg.zoom_ylim=[];     % [] = same y limits as overall; or [lo hi]
cfg.figure_size=[7.00 2.16]; % width and height, inches
cfg.inset_position=[0.43 0.35 0.49 0.60]; % relative to the main axes
cfg.main_position=[0.086 0.3166667 0.898 0.6525]; % main axes [x y w h]
cfg.legend_position=[0.020 0.008333 0.960 0.148333]; % two rows below xlabel
cfg.legend_columns=7;
cfg.legend_token_size=[16 8];
cfg.inset_font_size=7.2;
cfg.font_size=8.5;
cfg.legend_size=7.7;
cfg.line_width=1.05;
cfg.show_figure=true;
cfg.save_fig=true;
cfg.save_png=false;
cfg.reuse_saved_medians=false; % Rebuild from saved accepted iterates by default.
cfg.show_zoom_region=true;
cfg.show_connector=true;  % thin dashed linkage between selected area and inset
cfg.connector_color=[0.48 0.48 0.48];
cfg.output_dir=output_dir;    % []/'' = result_dir/median_inset
%% ======================= END USER SETTINGS =======================

if nargin>0
    assert(isfile(fullfile(result_dir,'manifest.mat')) && isfolder(fullfile(result_dir,'runs')), ...
        'The specified directory must contain manifest.mat and runs/.');
end
if ~isfile(fullfile(result_dir,'manifest.mat')) || ~isfolder(fullfile(result_dir,'runs'))
    selected=uigetdir(repo,'Select the completed MNIST rank_20 result folder');
    assert(~isequal(selected,0),'No result directory selected.');
    result_dir=selected;
end
assert(isfile(fullfile(result_dir,'manifest.mat'))&&isfolder(fullfile(result_dir,'runs')), ...
    'Select the directory containing manifest.mat and runs/.');
validateattributes(cfg.full_time,{'numeric'},{'real','finite','positive','scalar'});
validateattributes(cfg.zoom_time,{'numeric'},{'real','finite','positive','scalar','<',cfg.full_time});
M=load(fullfile(result_dir,'manifest.mat'),'cfg','metadata');
assert(isfield(M,'cfg')&&isfield(M,'metadata'),'Missing real-data manifest fields.');
saved=M.cfg; N=saved.starts;
assert(saved.datasets==1&&isscalar(saved.cases)&& ...
    strcmpi(char(string(M.metadata.dataset_name)),'mnist'), ...
    'Expected a completed MNIST real-data experiment.');
assert(isfinite(saved.max_time)&&cfg.full_time<=saved.max_time, ...
    'The overall range must be inside the original common solver time budget.');
all_methods=reshape(cellstr(string(saved.methods)),1,[]);
methods=all_methods;
if ~isempty(cfg.methods),methods=reshape(cellstr(string(cfg.methods)),1,[]);end
assert(~isempty(methods)&&numel(unique(methods))==numel(methods)&& ...
    all(ismember(methods,all_methods)), ...
    'Select distinct saved method IDs, with their exact names.');
K=numel(methods);
curves={};
if cfg.reuse_saved_medians
    source_dir=fullfile(result_dir,'median_inset');
    cache_stem=sprintf('mnist_median_inset_data_%gs_%gs_wide',cfg.full_time,cfg.zoom_time);
    candidate=[strrep(cache_stem,'.','p') '.mat'];
    candidates={fullfile(source_dir,candidate),fullfile(source_dir,'mnist_median_inset_data.mat')};
    for i=1:numel(candidates)
        if ~isfile(candidates{i}),continue;end
        C=load(candidates{i},'curves','methods','cfg');
        if ~all(isfield(C,{'curves','methods','cfg'}))|| ...
                ~isfield(C.cfg,'full_time')||C.cfg.full_time~=cfg.full_time,continue;end
        original_methods=reshape(cellstr(string(C.methods)),1,[]);
        [present,loc]=ismember(methods,original_methods);
        if ~all(present)||numel(C.curves)~=numel(original_methods),continue;end
        proposed=reshape(C.curves(loc),1,[]);
        valid=true;
        for j=1:K
            T=proposed{j};
            if ~istable(T)||~all(ismember({'time_seconds','median_f_data','finite_starts'},T.Properties.VariableNames))
                valid=false;break;
            end
            t=T.time_seconds;
            if isempty(t)||t(1)~=0||t(end)~=cfg.full_time||any(~isfinite(t))||any(diff(t)<=0)
                valid=false;break;
            end
            if ~any(t==cfg.zoom_time)
                m=find(t<cfg.zoom_time,1,'last');
                row=T(m,:);row.time_seconds=cfg.zoom_time;
                T=[T(1:m,:);row;T(m+1:end,:)];
                proposed{j}=T;
            end
        end
        if valid
            curves=proposed;
            fprintf('Using existing median plot data: %s\n',candidates{i});
            break;
        end
    end
end
if isempty(curves)
histories=cell(N,K); reference_starts=cell(N,1);
fprintf('Read-only median zoom: %d starts x %d methods.\n%s\n',N,K,result_dir);

%% Compute exact pointwise medians from saved accepted histories, not figures.
for k=1:K
    method=methods{k};
    for j=1:N
        id=sprintf('c%02d_d001_i%03d',saved.cases.id,j);
        name=[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat'];
        file=fullfile(result_dir,'runs',name);
        assert(isfile(file),'Missing paired run: %s',file);
        L=load(file,'result'); r=L.result;
        assert(strcmp(r.method,method)&&strcmp(r.problem_id,id)&& ...
            r.start==j&&r.class_id==saved.cases.id,'Run identity mismatch: %s',file);
        assert(isfield(r,'U0'),'Missing paired initialization: %s',file);
        if k==1, reference_starts{j}=r.U0;
        else, assert(isequaln(reference_starts{j},r.U0),'Unpaired starts: %s',file); end
        if isfield(r,'stopping')&&isfield(saved,'stop_tolerance')&&isfield(saved,'stopping_rule')
            assert(r.stopping.tolerance==saved.stop_tolerance&& ...
                strcmp(r.stopping.rule,saved.stopping_rule),'Stopping policy mismatch: %s',file);
        end
        t=double(r.trace.t(:)); f=double(r.trace.fit(:));
        assert(numel(t)==numel(f)&&all(isfinite(t)&t>=0)&&all(diff(t)>=0), ...
            'Malformed recorded time/fit history: %s',file);
        accept=true(size(t));
        if isfield(r.trace,'is_accepted')
            a=r.trace.is_accepted(:);
            assert(numel(a)==numel(t)&&all(a==0|a==1),'Invalid accepted flags.');
            accept=logical(a);
        end
        take=accept&t<=saved.max_time&t<=cfg.full_time;
        tt=t(take); ff=f(take);
        % Do not discard a run because it misses the CP KKT tolerance.
        % Unavailable or invalid objective values remain Inf in medians.
        ff(~isfinite(ff)|ff<0)=Inf;
        [tt,ix]=unique(tt,'last'); ff=ff(ix);
        histories{j,k}=[tt,ff];
        clear L r
    end
    fprintf('  Read %s: %d starts.\n',method,N);
end
curves=cell(1,K); rows=cell(1,K);
positive=[]; any_zero=false;
for k=1:K
    time_grid=[0;cfg.zoom_time;cfg.full_time];
    for j=1:N
        T=histories{j,k}; time_grid=[time_grid;T(:,1)]; %#ok<AGROW>
    end
    time_grid=unique(time_grid);
    vals=Inf(numel(time_grid),N);
    for j=1:N
        T=histories{j,k}; pos=0;
        for q=1:numel(time_grid)
            while pos<size(T,1)&&T(pos+1,1)<=time_grid(q)
                pos=pos+1;
            end
            % Last accepted objective held after last recorded iterate.
            % Before any accepted observation, the run is unavailable (Inf).
            if pos>0, vals(q,j)=T(pos,2); end
        end
    end
    med=median(vals,2); count=sum(isfinite(vals),2);
    curves{k}=table(time_grid,med,count,'VariableNames', ...
        {'time_seconds','median_f_data','finite_starts'});
    rows{k}=addvars(curves{k},repmat(string(methods{k}),height(curves{k}),1), ...
        'Before',1,'NewVariableNames','method');
    positive=[positive;med(isfinite(med)&med>0)]; %#ok<AGROW>
    any_zero=any_zero||any(med==0);
end
else
    rows=cell(1,K);positive=[];any_zero=false;
    for k=1:K
        med=curves{k}.median_f_data;
        assert(all((isfinite(med)&med>=0)|med==Inf),'Invalid saved median objectives.');
        rows{k}=addvars(curves{k},repmat(string(methods{k}),height(curves{k}),1), ...
            'Before',1,'NewVariableNames','method');
        positive=[positive;med(isfinite(med)&med>0)]; %#ok<AGROW>
        any_zero=any_zero||any(med==0);
    end
end
assert(~isempty(positive)||any_zero,'No valid median fitting history to display.');
% Display zero at a documented positive floor only because the plot is log.
% The saved data below retains exact zeros and Inf.
if isempty(positive),display_floor=eps;
else,display_floor=max(realmin,min(positive)/10);end
y_plot=positive;
if any_zero,y_plot=[y_plot;display_floor];end
if isempty(cfg.full_ylim)
    lo=10^floor(log10(min(y_plot)));
    hi=10^ceil(log10(max(y_plot)));
    if hi<=lo,hi=10*lo;end
    if max(y_plot)>=hi,hi=hi*1.08;end
    yl=[lo,hi];
else
    yl=cfg.full_ylim;
end
validateattributes(yl,{'numeric'},{'real','finite','positive','numel',2});
assert(yl(2)>yl(1),'Invalid overall log y-limits.');
yz=yl;
if ~isempty(cfg.zoom_ylim),yz=cfg.zoom_ylim;end
validateattributes(yz,{'numeric'},{'real','finite','positive','numel',2});
assert(yz(2)>yz(1)&&yz(1)>=yl(1)&&yz(2)<=yl(2), ...
    'Zoom y-limits must be an increasing subrange of full y-limits.');
if isempty(cfg.output_dir),cfg.output_dir=fullfile(result_dir,'median_inset');end
if ~isfolder(cfg.output_dir),mkdir(cfg.output_dir);end
data_stem=sprintf('mnist_median_inset_data_%gs_%gs_wide',cfg.full_time,cfg.zoom_time);
data_stem=strrep(data_stem,'.','p');
writetable(vertcat(rows{:}),fullfile(cfg.output_dir,[data_stem '.csv']));

%% Publication figure: one main axes plus an embedded inset.
vis='off';if cfg.show_figure,vis='on';end
fig=figure('Color','w','Visible',vis,'Renderer','painters','Units','inches', ...
    'Position',[0.6 0.6 cfg.figure_size]);
% Legend below the main axis; reserve enough rows for the eleven methods.
p=cfg.main_position;
assert(numel(cfg.inset_position)==4 && all(cfg.inset_position>=0) && ...
    all(cfg.inset_position(3:4)>0) && ...
    cfg.inset_position(1)+cfg.inset_position(3)<=1 && ...
    cfg.inset_position(2)+cfg.inset_position(4)<=1, ...
    'Specify an inset_position fully inside the main plotting axes.');
ip=cfg.inset_position;
q=[p(1)+ip(1)*p(3),p(2)+ip(2)*p(4),ip(3)*p(3),ip(4)*p(4)];
ax=axes('Parent',fig,'Units','normalized','Position',p);
hold(ax,'on');
set(ax,'YScale','log','XLim',[0 cfg.full_time],'YLim',yl);
% A pale region behind the curves highlights the time window, without
% artificial extra curves or raster-producing transparent fills.
if cfg.show_zoom_region
    patch(ax,[0 cfg.zoom_time cfg.zoom_time 0],[yz(1) yz(1) yz(2) yz(2)], ...
        [0.965 0.965 0.965],'EdgeColor','none','HandleVisibility','off');
end
h=gobjects(K,1);
for k=1:K
    T=curves{k};x=T.time_seconds;y=T.median_f_data;
    y(~isfinite(y))=NaN;y(y==0)=display_floor;
    [rgb,ls]=method_style(methods{k},k);
    h(k)=stairs(ax,x,y,'Color',rgb,'LineStyle',ls,'LineWidth',cfg.line_width);
end
if cfg.show_zoom_region
    plot(ax,[0 cfg.zoom_time cfg.zoom_time 0 0], ...
        [yz(1) yz(1) yz(2) yz(2) yz(1)],':', ...
        'Color',[0.42 0.42 0.42],'LineWidth',0.85,'HandleVisibility','off');
end
set(ax,'FontName','Arial','FontSize',cfg.font_size,'LineWidth',0.7, ...
    'TickDir','out','Box','on','XGrid','on','YGrid','on','GridAlpha',.20, ...
    'XMinorGrid','off','YMinorGrid','off','Layer','top');
xticks(ax,linspace(0,cfg.full_time,6));
xlabel(ax,'Elapsed time (s)');ylabel(ax,'Fitting objective f(U)');
labels=regexprep(methods,'^AHALS-(H.*)$','$1');
leg=legend(ax,h,labels,'Interpreter','none','Orientation','horizontal', ...
    'NumColumns',min(cfg.legend_columns,K),'FontSize',cfg.legend_size,'Box','off','Location','none');
leg.ItemTokenSize=cfg.legend_token_size;
leg.Units='normalized';leg.Position=cfg.legend_position;
ax.Position=p;

% White-backed inset is drawn above the main axes, inside its plotting box.
% It uses the exact same median histories and method styles.
az=axes('Parent',fig,'Units','normalized','Position',q,'Color','white');
hold(az,'on');
for k=1:K
    T=curves{k};x=T.time_seconds;y=T.median_f_data;
    y(~isfinite(y))=NaN;y(y==0)=display_floor;
    [rgb,ls]=method_style(methods{k},k);
    stairs(az,x,y,'Color',rgb,'LineStyle',ls,'LineWidth',max(.9,cfg.line_width-.1), ...
        'HandleVisibility','off');
end
set(az,'YScale','log','XLim',[0 cfg.zoom_time],'YLim',yz, ...
    'FontName','Arial','FontSize',cfg.inset_font_size,'LineWidth',0.7, ...
    'TickDir','in','Box','on','XGrid','on','YGrid','on','GridAlpha',.16, ...
    'XMinorGrid','off','YMinorGrid','off','Layer','top');
xticks(az,linspace(0,cfg.zoom_time,6));
% The inset's x ticks communicate the actual 0--5 s interval.
% No inset title/axis label is needed; the main figure caption describes it.
% Place y labels on the right so the connector does not cover them.
az.YAxisLocation='right';
if isequal(yl,yz),az.YTick=ax.YTick;end
drawnow;
if cfg.show_connector
    % A single understated dashed line is conventional for an inset zoom:
    % anchor at the upper-right of the highlighted early region and terminate
    % just outside the upper-left edge of the inset. No large arrows.
    xs=p(1)+(cfg.zoom_time/cfg.full_time)*p(3);
    % Convert the selected y upper bound to figure-normalized position on
    % the log-scaled main axes. Move slightly inward if the bound is at top.
    fs=(log10(yz(2))-log10(yl(1)))/(log10(yl(2))-log10(yl(1)));
    ys=p(2)+min(.95,max(0,fs))*p(4);
    xe=q(1)-0.006;ye=q(2)+.88*q(4);
    if xe>xs
        annotation(fig,'line',[xs xe],[ys ye], ...
            'Color',cfg.connector_color,'LineStyle','--','LineWidth',0.75);
    end
end

%% Export without changing any earlier experiment or figure.
stem=sprintf('mnist_median_fit_inset_%gs_%gs_wide',cfg.full_time,cfg.zoom_time);
stem=strrep(stem,'.','p');
outfile=fullfile(cfg.output_dir,[stem '.pdf']);
exportgraphics(fig,outfile,'ContentType','vector','BackgroundColor','white');
if cfg.save_fig
    savefig(fig,fullfile(cfg.output_dir,[stem '.fig']));
end
if cfg.save_png
    exportgraphics(fig,fullfile(cfg.output_dir,[stem '.png']),'Resolution',300);
end
save(fullfile(cfg.output_dir,[data_stem '.mat']),'curves','methods','cfg','display_floor','-v7');
fprintf('\nSaved title-free median inset figure:\n%s\n',outfile);
if ~cfg.show_figure,close(fig);end
end

function [rgb,ls]=method_style(method,k)
% Consistent IDs/colors with earlier paper plots. All user-selected methods
% remain visible; added methods obtain deterministic distinct styles.
ids={'AHALS','HER','GN','L-BFGS-B','AHALS-HFA-E-BF', ...
    'AHALS-HFB-E-BF','AHALS-HFB-R-AF','AHALS-HA-R-AF', ...
    'AHALS-HFB-E-AF','AHALS-HFA-R-AF','AHALS-HFB-N-AF'};
colors=[119 119 119;17 17 17;0 114 189;213 94 0; ...
        0 158 115;178 24 107;123 82 171;218 158 0; ...
        0 105 115;0 156 174;76 168 222]/255;
styles={'--','-','-.','-.','--','-','--','-','-.',':','--'};
j=find(strcmp(ids,method),1);
if isempty(j)
    rgb=hsv2rgb([mod(k*.61803398875,1),.70,.72]); alt={'-','--',':','-.'};
    ls=alt{1+mod(k-1,numel(alt))};
else
    rgb=colors(j,:);ls=styles{j};
end
end
