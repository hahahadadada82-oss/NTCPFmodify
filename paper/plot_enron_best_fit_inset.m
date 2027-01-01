function [fig,best,ax,az] = plot_enron_best_fit_inset(matFile,outDir,zoomX,zoomY)
%PLOT_ENRON_BEST_FIT_INSET  Enron best-fit traces with a first-second inset.
%   plot_enron_best_fit_inset
%   [fig,best,ax,az] = plot_enron_best_fit_inset('D:\results\enron_fit_curves.mat');
%   plot_enron_best_fit_inset([],[],[0 0.5],[2.95e6 6e6])
% Supply an eight-method report or the Enron rank_05 folder. No solver calls.
% The inset and main axes show the same selected start for each method.

% ----- Settings. Times are in seconds, objective limits in original units. -----
if nargin < 3 || isempty(zoomX), zoomX = [0 1]; end
if nargin < 4 || isempty(zoomY), zoomY = [2.95e6 8e6]; end
mainY = [2.85e6 1e8];
tickSize = 8; insetSize = 6.25; legendSize = 6.2;
W = 233; H = 160;             % Original figure width and height in points
mainPos = [27 51 200 103];   % [left bottom width height] in points
insetPos = [91 86 122 57];   % Move or resize the inset here
fontName = 'Arial';

if nargin < 1 || isempty(matFile)
    matFile = fullfile(fileparts(mfilename('fullpath')),'enron_fit_curves.mat');
    if ~isfile(matFile), matFile = fullfile(pwd,'enron_fit_curves.mat'); end
    if ~isfile(matFile)
        [f,p] = uigetfile('*.mat','Select enron_fit_curves.mat');
        if isequal(f,0), fig=[]; best=[]; ax=[]; az=[]; return; end
        matFile = fullfile(p,f);
    end
end
if isfolder(matFile)
    if nargin < 2 || isempty(outDir), outDir = fullfile(matFile,'results_figures'); end
    if isfile(fullfile(matFile,'manifest.mat')) && isfolder(fullfile(matFile,'runs'))
        r = enron_report(matFile);
    else
        matFile = fullfile(matFile,'enron_fit_curves.mat');
    end
end
if ~exist('r','var')
    assert(isfile(matFile),'File not found: %s',char(matFile));
    if nargin < 2 || isempty(outDir)
        outDir = fullfile(fileparts(char(matFile)),'results_figures');
    end
    S = load(matFile,'report');
    assert(isfield(S,'report') && isfield(S.report,'best_curves'), ...
        'Choose the eight-method enron_fit_curves.mat file.');
    r = S.report;
end
mainX = [0 min(10,double(r.time_limit))];
assert(numel(zoomX)==2 && zoomX(1)>=0 && zoomX(2)>zoomX(1) && ...
    zoomX(2)<=mainX(2),'zoomX must be inside the displayed time interval.');
assert(numel(zoomY)==2 && zoomY(1)>=mainY(1) && zoomY(2)>zoomY(1) && ...
    zoomY(2)<=mainY(2),'zoomY must be inside the main objective limits.');

labels = {'AHALS','HER','GN','L-BFGS-B','HFA-E-BF','HFB-E-BF','HFB-R-AF','HA-R-AF'};
colors = [0.150 0.150 0.150; 0.000 0.447 0.741; 0.850 0.325 0.098; ...
          0.929 0.694 0.125; 0.494 0.184 0.556; 0.466 0.674 0.188; ...
          0.301 0.745 0.933; 0.635 0.078 0.184];
styles = {'--','-','--',':','-.','-','--',':'};
names = regexprep(upper(string(r.methods(:))),'^AHALS[-_](?=H)','');
normID = @(s) regexprep(upper(string(s)),'[^A-Z0-9]','');
[found,idx] = ismember(normID(labels),normID(names));
assert(all(found),'Missing methods: %s. Use the all-eight MAT file.', ...
    strjoin(labels(~found),', '));
idx = idx(:);
K = numel(idx);
start = double(r.best_start(idx)); start = start(:);
assert(all(isfinite(start) & start==fix(start) & start>=1 & ...
    start<=size(r.terminal_fit,1)),'Invalid report.best_start.');
finalFit = r.terminal_fit(sub2ind(size(r.terminal_fit),start,idx));
best = table(string(labels(:)),start,finalFit(:), ...
    'VariableNames',{'Method','BestStart','TerminalObjective'});

% Read all accepted records before restricting either view. Clipping with
% axes limits retains the vertical stairs crossing the inset boundary.
t = cell(K,1); y = cell(K,1);
for k=1:K
    T = r.best_curves{idx(k)};
    t{k} = double(T.time_seconds(:));
    y{k} = double(T.f_data(:));
    assert(numel(t{k})==numel(y{k}) && ~isempty(t{k}) && ...
        all(isfinite(t{k}) & t{k}>=0) && all(diff(t{k})>=0), ...
        'Invalid history for %s.',labels{k});
    y{k}(~isfinite(y{k}) | y{k}<0) = NaN;
    y{k}(y{k}==0) = r.display_floor;
end

fig = figure('Color','w','Units','points','Position',[75 75 W H], ...
    'Name','Enron best fit with inset','NumberTitle','off', ...
    'MenuBar','none','ToolBar','none','InvertHardcopy','off');
set(fig,'PaperUnits','points','PaperSize',[W H], ...
    'PaperPositionMode','manual','PaperPosition',[0 0 W H]);
makeAxes = @(p) axes('Parent',fig,'Units','normalized', ...
    'Position',p./[W H W H],'FontName',fontName,'Color','w', ...
    'Box','on','LineWidth',0.5,'TickDir','in','Layer','top');
ax = makeAxes(mainPos);
hold(ax,'on');
set(ax,'YScale','log','XLim',mainX,'YLim',mainY,'FontSize',tickSize, ...
    'XGrid','on','YGrid','on','YMinorGrid','on','GridColor',[.82 .82 .82], ...
    'GridAlpha',1,'MinorGridAlpha',1,'MinorGridColor',[.84 .84 .84], ...
    'MinorGridLineStyle',':','YTick',[1e7 1e8],'YTickLabel',{'10^{7}','10^{8}'}, ...
    'TickLabelInterpreter','tex','TickLength',[0.011 0.011]);
if mainX(2)==10, xticks(ax,0:2:10); end
ylabel(ax,'Fitting objective f(U)','FontSize',tickSize,'Interpreter','none');
% Opaque light grey avoids EPS transparency/rasterization.
patch(ax,zoomX([1 2 2 1]),zoomY([1 1 2 2]),[.935 .935 .935], ...
    'EdgeColor',[.4 .4 .4],'LineStyle','--','LineWidth',.55, ...
    'HandleVisibility','off');
order = [2 3 4 5 7 8 6 1];
for k=order
    stairs(ax,t{k},y{k},'Color',colors(k,:),'LineStyle',styles{k}, ...
        'LineWidth',.87+.12*(k==1),'DisplayName',labels{k});
    if t{k}(end)<=mainX(2) && y{k}(end)==finalFit(k)
        plot(ax,t{k}(end),y{k}(end),'o','Color',colors(k,:), ...
            'MarkerSize',2.6,'LineWidth',.48,'HandleVisibility','off');
    end
end

% White backing keeps grid lines out of the inset tick labels.
back = [insetPos(1)-3 insetPos(2)-10 insetPos(3)+12 insetPos(4)+11];
% A separate axes stays behind the inset. A white annotation would cover it.
bg = makeAxes(back);
set(bg,'Visible','off','XLim',[0 1],'YLim',[0 1]);
patch('Parent',bg,'XData',[0 1 1 0],'YData',[0 0 1 1], ...
    'FaceColor','w','EdgeColor','none','HitTest','off');
% Convert the upper-right corner of the zoom box from data to figure
% coordinates. The main y-axis is logarithmic, so its fraction uses log.
fx = (zoomX(2)-mainX(1))/diff(mainX);
fy = log(zoomY(2)/mainY(1))/log(mainY(2)/mainY(1));
annotation(fig,'line',[mainPos(1)+mainPos(3)*fx insetPos(1)]/W, ...
    [mainPos(2)+mainPos(4)*fy insetPos(2)+insetPos(4)]/H, ...
    'LineStyle','--','Color',[.46 .46 .46],'LineWidth',.55);

az = makeAxes(insetPos);
hold(az,'on');
set(az,'YScale','log','XLim',zoomX,'YLim',zoomY/1e6, ...
    'YAxisLocation','right','FontSize',insetSize, ...
    'YMinorTick','off','YMinorGrid','off','XGrid','on','YGrid','on', ...
    'GridColor',[.82 .82 .82],'GridAlpha',1,'TickLength',[.014 .014]);
for k=order
    stairs(az,t{k},y{k}/1e6,'Color',colors(k,:),'LineStyle',styles{k}, ...
        'LineWidth',.79+.09*(k==1),'DisplayName',labels{k});
end
zx = linspace(zoomX(1),zoomX(2),6);
zy = [3 4 5 6 8];
zy = zy(zy>=zoomY(1)/1e6 & zy<=zoomY(2)/1e6);
if numel(zy)<3, zy=linspace(zoomY(1)/1e6,zoomY(2)/1e6,4); end
set(az,'XTick',zx,'XTickLabel',compose('%.3g',zx), ...
    'YTick',zy,'YTickLabel',compose('%.3g',zy));
text(az,1.04,1.045,'\times10^{6}','Units','normalized','Interpreter','tex', ...
    'HorizontalAlignment','right','VerticalAlignment','bottom', ...
    'FontName',fontName,'FontSize',insetSize,'BackgroundColor','w', ...
    'Margin',.2,'Clipping','off');

% Fixed, two-row key in points. It stays the same size in PDF and EPS.
key = makeAxes([0 0 W 35]);
set(key,'Visible','off','Color','none','XLim',[0 W],'YLim',[0 35]);
hold(key,'on');
rectangle(key,'Position',[29 12 196 18.5],'EdgeColor',[.15 .15 .15], ...
    'LineWidth',.55);
x0 = [32 74 123 172];
for k=1:K
    x = x0(ceil(k/2)); y0 = 25.1 - 7.8*mod(k-1,2);
    line(key,[x x+13],[y0 y0],'LineStyle',styles{k}, ...
        'Color',colors(k,:),'LineWidth',.87+.12*(k==1));
    text(key,x+15.5,y0,labels{k},'Interpreter','none','FontName',fontName, ...
        'FontSize',legendSize,'VerticalAlignment','middle');
end
text(key,mainPos(1)+mainPos(3)/2,1.1,'Elapsed time (s)', ...
    'Interpreter','none','FontName',fontName,'FontSize',tickSize, ...
    'HorizontalAlignment','center','VerticalAlignment','bottom');
drawnow;
if ~isfolder(outDir), mkdir(outDir); end
base = fullfile(char(outDir),'enron_best_fit_inset');
print(fig,[base '.pdf'],'-dpdf','-painters');
print(fig,[base '.eps'],'-depsc','-painters');
savefig(fig,[base '.fig']);
fprintf('Saved PDF, EPS and FIG in %s\n',char(outDir));
end

function report=enron_report(result_dir)
% The plotting window has no effect on which of the ten starts is selected.
opts.methods={'AHALS','HER','GN','L-BFGS-B','AHALS-HFA-E-BF','AHALS-HFB-E-BF', ...
              'AHALS-HFB-R-AF','AHALS-HA-R-AF'};
M=load(fullfile(result_dir,'manifest.mat'),'cfg','metadata');
cfg=M.cfg; N=cfg.starts;
assert(cfg.datasets==1&&isscalar(cfg.cases)&&strcmp(cfg.cases.kind,'observed')&& ...
    ismember(lower(string(M.metadata.dataset_name)),["enron","enron_rebuilt"]), ...
    'This function expects a saved real Enron tensor run.');
methods=cellstr(string(cfg.methods(:))).';
manifest_methods=methods;
if ~isempty(opts.methods)
    requested=cellstr(string(opts.methods(:))).';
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
end
assert(~isempty(methods)&&numel(unique(methods))==numel(methods)&&all(ismember(methods,manifest_methods)), ...
    'Select distinct methods saved in the manifest.');
assert(N==10 && cfg.cases.rank==5 && abs(cfg.stop_tolerance-1e-6)<1e-15, ...
    'Expected the rank-five Enron study at KKT tolerance 1e-6 with ten starts.');
K=numel(methods); trace=cell(N,K); starts=cell(N,1); terminal=Inf(N,K);
last_time=0;
for k=1:K
    method=methods{k};
    for j=1:N
        id=sprintf('c%02d_d001_i%03d',cfg.cases.id,j);
        filename=fullfile(result_dir,'runs',[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat']);
        assert(isfile(filename),'Saved run not found. Check the rank folder and manifest: %s',filename);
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

[best_value,best_start]=min(terminal,[],1);
assert(all(isfinite(best_value)),'At least one method has no finite terminal fit.');
best_curves=cell(1,K);
for k=1:K
    v=trace{best_start(k),k};
    best_curves{k}=table(v(:,1),v(:,2),'VariableNames',{'time_seconds','f_data'});
end
report=struct('methods',{methods},'best_curves',{best_curves}, ...
    'best_start',best_start,'terminal_fit',terminal,'time_limit',cfg.max_time, ...
    'display_floor',realmin);
end
