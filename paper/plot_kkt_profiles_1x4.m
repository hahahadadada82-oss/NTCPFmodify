function [fig, ax, P] = plot_kkt_profiles_1x4(screen, outDir, showCaseNames)
%PLOT_KKT_PROFILES_1X4 Fig. 5. Supply 01_screen or the four case directories.
% Ratios use every method in the saved screen. Misses stay in the denominator.
if nargin < 2 || isempty(outDir), outDir = fullfile(pwd,'results_figures'); end
if nargin < 3 || isempty(showCaseNames), showCaseNames = false; end
if ~isfolder(outDir), mkdir(outDir); end
fileBase = fullfile(outDir,'main_kkt_profiles_1x4');

% ---- Adjust fonts and curves here (all sizes in points) ----
tickFS   = 8;
labelFS  = 9;
legendFS = 8;
curveLW  = 1.05;
fontName = 'Arial';
caseID = {'C01','C02','C05','C06'};
methods = {'AHALS','HER','GN','L-BFGS-B', ...
           'HFA-E-BF','HFB-E-BF','HFB-R-AF','HA-R-AF'};
style = {'--','-','-.','-.','--','-','--','-'};
rgb = [119 119 119; 17 17 17; 0 114 189; 213 94 0; ...
       0 158 115; 178 24 107; 123 82 171; 218 158 0]/255;
ticks = {[1 2 5 10], [1 2 5 10], [1 2 5 10 20 50 100], [1 2 5 10]};
if ~iscell(screen)
    tags = {'C01_dense_low_clean_R5','C02_dense_low_noisy_R5', ...
            'C05_sparse_clean_R5','C06_sparse_noisy_R5'};
    screen = cellfun(@(tag)fullfile(screen,tag),tags,'UniformOutput',false);
end
assert(numel(screen)==4,'Provide C01, C02, C05 and C06 in order.');
P = cell(4,8);
for j = 1:4
    [names,R] = pf_read_profile(screen{j},1e-6,str2double(caseID{j}(2:end)));
    short = regexprep(upper(string(names)),'^AHALS[-_](?=H)','');
    keys = regexprep(short,'[^A-Z0-9]','');
    for k = 1:8
        match = find(keys==string(regexprep(methods{k},'[^A-Z0-9]','')));
        assert(isscalar(match),'Missing or ambiguous method %s.',methods{k});
        ratios = R(:,match);
        right = ticks{j}(end);
        tau = unique([1; ratios(ratios>1 & ratios<right); right]);
        rho = mean(ratios <= tau.',1).';
        P{j,k} = [tau,rho];
    end
end

% All four data axes have identical dimensions. Extra space at the
% bottom is reserved for a single x label and a shared legend.
W = 518; H = 142 + 12*double(showCaseNames);
left = 32; right = 10; gap = 16; bottom = 44; panelH = 91;
panelW = (W-left-right-3*gap)/4;
fig = figure('Color','w','Units','points','Position',[50 80 W H], ...
    'Name','Rank-5 KKT profiles','NumberTitle','off', ...
    'Renderer','painters','InvertHardcopy','off');
ax = gobjects(1,4);
h = gobjects(1,8);
for j = 1:4
    rect = [left+(j-1)*(panelW+gap), bottom, panelW, panelH];
    a = axes('Parent',fig,'Units','normalized','Position',rect./[W H W H]);
    ax(j) = a;
    hold(a,'on');
    set(a,'XScale','log','XLim',[1 ticks{j}(end)],'YLim',[0 1.025], ...
        'XTick',ticks{j},'XTickLabel',arrayfun(@num2str,ticks{j},'UniformOutput',false), ...
        'YTick',0:0.25:1,'XMinorTick','off','YMinorTick','off', ...
        'XMinorGrid','off','YMinorGrid','off','XGrid','on','YGrid','on', ...
        'GridColor',[0 0 0],'GridAlpha',0.12,'GridLineStyle','-', ...
        'Box','on','TickDir','out','TickLength',[0.018 0.018], ...
        'LineWidth',0.6,'XColor','k','YColor','k','FontName',fontName, ...
        'FontSize',tickFS,'Layer','bottom','Color','w');
    for k = 1:8
        v = P{j,k};
        ln = stairs(a,v(:,1),v(:,2),'LineStyle',style{k}, ...
            'Color',rgb(k,:),'LineWidth',curveLW,'DisplayName',methods{k});
        if j == 1, h(k) = ln; end
    end
    if j == 1
        set(a,'YTickLabel',{'0','.25','.5','.75','1'});
        ylabel(a,'\rho_m(\tau)','Interpreter','tex','FontSize',labelFS, ...
            'FontName',fontName,'FontWeight','normal');
    else
        set(a,'YTickLabel',[]);
    end
    if showCaseNames
        title(a,caseID{j},'FontWeight','normal','FontSize',labelFS);
    end
    hold(a,'off');
end

% Use the same handles for all panels. No additional axes or legend copies.
annotation(fig,'textbox',[left/W 15/H (W-left-right)/W 15/H], ...
    'String','Time ratio \tau','Interpreter','tex','EdgeColor','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'FontName',fontName,'FontSize',labelFS,'Margin',0);
lg = legend(ax(1),h,methods,'Orientation','horizontal','NumColumns',8, ...
    'Location','north','Box','off','Interpreter','none','FontName',fontName, ...
    'FontSize',legendFS,'Units','points');
if isprop(lg,'ItemTokenSize'), lg.ItemTokenSize = [15 9]; end
drawnow;
pos = lg.Position;
if pos(3) > W-6
    lg.FontSize = max(6,legendFS*(W-10)/pos(3));
    drawnow;
    pos = lg.Position;
end
pos(1:2) = [(W-pos(3))/2, 0.5];
lg.Position = pos;
lg.Units = 'normalized';
drawnow;

% Exact paper size for a two-column IEEE figure, with vector text/curves.
set(fig,'PaperUnits','points','PaperSize',[W H], ...
    'PaperPositionMode','manual','PaperPosition',[0 0 W H]);
print(fig,[fileBase '.pdf'],'-dpdf','-painters');
print(fig,[fileBase '.eps'],'-depsc2','-painters');
print(fig,[fileBase '.png'],'-dpng','-r600');
savefig(fig,[fileBase '.fig']);
fprintf('Saved PDF, EPS, PNG and FIG in %s\n',outDir);
end

function [names,R,ids]=pf_read_profile(source,tol,case_id)
% Prefer the actual saved per-pair profile matrix, NOT a PDF/selected subset.
source=char(source);
if isfolder(source)
    file=fullfile(source,'all_methods_kkt_profile.mat');
    manifest=fullfile(source,'manifest.mat');
    if isfile(manifest)
        M=load(manifest,'cfg');
        if isfield(M,'cfg')
            c=M.cfg;
            if isfield(c,'kkt_target')
                assert(abs(c.kkt_target-tol)<=eps(tol)*8, ...
                    'Wrong KKT threshold in %s; expected %.0e.',source,tol);
            elseif isfield(c,'stop_tolerance')
                assert(abs(c.stop_tolerance-tol)<=eps(tol)*8, ...
                    'Wrong KKT threshold in %s; expected %.0e.',source,tol);
            end
            if isfield(c,'halpern_safeguard')
                assert(~c.halpern_safeguard,'Expected Main experiment without safeguard: %s.',source);
            end
            if isfield(c,'cases')&&isscalar(c.cases)
                spec=c.cases;
                if isfield(spec,'rank')
                    assert(spec.rank==5,'Expected rank-5 main experiment: %s.',source);
                end
                if isfield(spec,'kind')
                    want='dense'; if case_id>=5,want='sparse';end
                    assert(strcmpi(char(spec.kind),want),'Incorrect factor type for C%02d: %s.',case_id,source);
                end
                if isfield(spec,'noise_levels')
                    assert(any(spec.noise_levels(:)>0)==(mod(case_id,2)==0), ...
                        'Incorrect noise case for C%02d: %s.',case_id,source);
                end
                if case_id<=4&&isfield(spec,'collinearity')&&isscalar(spec.collinearity)
                    target=.2; if case_id>=3,target=.95;end
                    assert(abs(spec.collinearity-target)<1e-8, ...
                        'Incorrect collinearity for C%02d: %s.',case_id,source);
                end
            end
        end
    end
else
    file=source;
end
assert(isfile(file), ...
    'Missing %s. Set the matching experiment directory in the file configuration.',file);
S=load(file);
assert(all(isfield(S,{'methods','ids'})),'Incomplete saved profile: %s.',file);
names=reshape(cellstr(string(S.methods)),1,[]);
ids=string(S.ids(:));
assert(numel(ids)==100&&numel(unique(ids))==100&& ...
    numel(names)==23&&numel(unique(names))==23, ...
    'Expected all 100 pairs and all 23 reference methods for this paper: %s.',file);
if isfield(S,'costs')
    C=double(S.costs);
    assert(isequal(size(C),[100 23]),'Incorrect cost matrix in %s.',file);
    R=pf_ratios(C);
    if isfield(S,'ratios')
        stored=double(S.ratios);
        assert(isequal(size(stored),size(R))&&isequal(isfinite(stored),isfinite(R))&& ...
            all(abs(stored(isfinite(R))-R(isfinite(R)))<=1e-12*max(1,abs(R(isfinite(R))))), ...
            'Saved reference ratios disagree with original all-method costs in %s.',file);
    end
else
    assert(isfield(S,'ratios'), 'No original pairwise costs/ratios in %s.',file);
    R=double(S.ratios); % saved ALL-method ratios, not recomputed from selected methods
    assert(isequal(size(R),[100 23])&&all((isfinite(R(:))&R(:)>=1-1e-12)|R(:)==Inf), ...
        'Invalid saved all-method ratios in %s.',file);
end
fprintf('Loaded original 100 x 23 profile: %s\n',file);
end

function R=pf_ratios(C)
assert(isnumeric(C)&&ismatrix(C)&&~isempty(C)&& ...
    all((isfinite(C(:))&C(:)>=0)|C(:)==Inf), 'Invalid costs; failures must remain +Inf.');
b=min(C,[],2);R=Inf(size(C));good=isfinite(b)&b>0;
R(good,:)=C(good,:)./b(good);
R((b==0)&(C==0))=1; % tied zero hit times, same rule as r4_performance_profile
end
