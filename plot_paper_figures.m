function plot_paper_figures(which, options)
%PLOT_PAPER_FIGURES Regenerate the final numerical figures from saved results.
%   plot_paper_figures
%   plot_paper_figures('synthetic')      % both synthetic figures
%   plot_paper_figures('profiles')       % four KKT profiles (Fig. 5)
%   plot_paper_figures('endpoints')      % 2-by-3 endpoint panel (Fig. 6)
%   plot_paper_figures('enron')          % vertically stacked histories (Fig. 7)
%   plot_paper_figures('mnist')          % 100 s / 5 s inset and accuracy (Fig. 8)
%   plot_paper_figures(which, options)
%
% OPTIONS is a scalar struct. Specify only paths that differ from defaults:
%   result_root        Parent results directory (default: allatonce/results)
%   main_profile_dirs  Four saved case directories or profile MAT paths
%                      in the order C01, C02, C05, C06
%   endpoint_source    Four case directories in that same order (default);
%                      also accepts their screen directory or the archived
%                      case-suffixed distribution-CSV folder/ZIP
%   enron_dir          Completed Enron rank_05 folder (manifest.mat + runs)
%   enron_time_limit   Display cutoff in seconds, default 10; [] uses
%                      the latest observed event within the saved budget
%   mnist_dir          Completed MNIST rank_20 folder
%   mnist_inset_data   Explicit saved median MAT path; default searches
%                      rank_20/median_inset, otherwise reads actual histories
%   output_dir         Destination (default: results/paper_figures)
%   show_figures       Display plot windows (default false)
%   save_fig           Save editable FIG files as well as PDFs (default true)
%
% MATLAB R2024a. Plots use only recorded data; no solvers or classifiers run.
% Figure titles and panel descriptions belong in the LaTeX captions.
if nargin < 1 || isempty(which), which = 'all'; end
if nargin < 2 || isempty(options), options = struct(); end
which = validatestring(which, {'all','synthetic','profiles','endpoints','enron','mnist'});
assert(isstruct(options) && isscalar(options), 'Options must be a scalar struct.');
supported = {'result_root','main_profile_dirs','endpoint_source','enron_dir', ...
    'enron_time_limit','mnist_dir','mnist_inset_data','output_dir','show_figures','save_fig'};
assert(all(ismember(fieldnames(options),supported)), 'An unknown options field was supplied.');

repo = fileparts(mfilename('fullpath'));
if ~isfile(fullfile(repo,'run_experiments.m')) && ...
        isfile(fullfile(fileparts(repo),'run_experiments.m'))
    repo = fileparts(repo); % also permit keeping these plotters in a subfolder
end
root = pf_get(options,'result_root',fullfile(repo,'allatonce','results'));
screen = fullfile(root,'studies','paper_revision_6classes_seed1_t600_noise3_3','01_screen');
cases = {'C01_dense_low_clean_R5','C02_dense_low_noisy_R5', ...
    'C05_sparse_clean_R5','C06_sparse_noisy_R5'};
default_cases = cellfun(@(name) fullfile(screen,name),cases,'UniformOutput',false);
cfg = options;
cfg.main_profile_dirs = pf_get(cfg,'main_profile_dirs',default_cases);
if isstring(cfg.main_profile_dirs), cfg.main_profile_dirs = cellstr(cfg.main_profile_dirs); end
cfg.endpoint_source = pf_get(cfg,'endpoint_source',default_cases);
cfg.enron_dir = pf_get(cfg,'enron_dir',fullfile(root,'real_data','real_s10_d03_off_tol4','enron','rank_05'));
cfg.enron_time_limit = pf_get(cfg,'enron_time_limit',10);
cfg.mnist_dir = pf_get(cfg,'mnist_dir',fullfile(root,'real_data', ...
    'mnist_inductive_train1000_R20_s10_seed1_kkt1e4_d03_off','mnist','rank_20'));
cfg.mnist_inset_data = pf_get(cfg,'mnist_inset_data','');
cfg.show_figures = pf_get(cfg,'show_figures',false);
cfg.save_fig = pf_get(cfg,'save_fig',true);
cfg.output_dir = pf_get(cfg,'output_dir',fullfile(root,'paper_figures'));
validateattributes(cfg.show_figures, {'logical','numeric'}, {'scalar','binary'});
validateattributes(cfg.save_fig, {'logical','numeric'}, {'scalar','binary'});

if ismember(which,{'all','synthetic','profiles'})
    draw_main_profiles(cfg);
end
if ismember(which,{'all','synthetic','endpoints'})
    plot_paper_endpoint_quality(cfg.endpoint_source,cfg.output_dir,cfg.show_figures,cfg.save_fig);
end
if ismember(which,{'all','enron'})
    plot_paper_enron(cfg.enron_dir,cfg.output_dir,cfg.enron_time_limit,cfg.show_figures,cfg.save_fig);
end
if ismember(which,{'all','mnist'})
    draw_mnist(cfg);
end
end

function draw_main_profiles(cfg)
% Fig. 5: C01, C02, C05, C06 in row-major order.
req={'AHALS','HER','GN','L-BFGS-B','AHALS-HFA-E-BF', ...
     'AHALS-HFB-E-BF','AHALS-HFB-R-AF','AHALS-HA-R-AF'};
methods=req; max_tau=[10 10 100 10];
assert(iscell(cfg.main_profile_dirs)&&numel(cfg.main_profile_dirs)==4, ...
    'main_profile_dirs order must be C01,C02,C05,C06.');
f=pf_newfig(cfg,[7 3.9]);tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
for j=1:4
    case_ids=[1 2 5 6];
    [names,R]=pf_read_profile(cfg.main_profile_dirs{j},1e-6,case_ids(j));
    ax=nexttile(tl,j);
    h=pf_draw_panel(ax,R,names,methods,max_tau(j),cfg);
    if j==1, handles=h; end
    if j>2,xlabel(ax,'Time ratio \tau');end
    if mod(j-1,2)==0,ylabel(ax,'\rho_m(\tau)');else,ax.YTickLabel=[];end
end
pf_legend(tl,handles,methods,cfg);
pf_save(f,cfg,'main_kkt_profiles_selected');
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

function value=pf_get(cfg,field,default)
if isfield(cfg,field), value=cfg.(field);else,value=default;end
end

function f=pf_newfig(cfg,sz)
vis='off';if pf_get(cfg,'show_figures',true),vis='on';end
f=figure('Visible',vis,'Color','w','Renderer','painters','Units','inches', ...
    'Position',[.5 .5 sz]);
end

function h=pf_draw_panel(ax,R,names,methods,tmax,cfg)
assert(all(ismember(methods,names)), ...
    'A requested method is missing in the original reference pool.');
hold(ax,'on');h=gobjects(numel(methods),1);
for m=1:numel(methods)
    col=find(strcmp(names,methods{m}),1);r=R(:,col);
    x=unique([1;r(isfinite(r)&r>=1&r<=tmax);tmax]);
    y=arrayfun(@(t)sum(r<=t)/size(R,1),x);
    [c,ls]=pf_style(methods{m},m);
    h(m)=stairs(ax,x,y,'LineWidth',pf_get(cfg,'line_width',1.3),'Color',c,'LineStyle',ls);
end
font_size=pf_get(cfg,'font_size',8);
set(ax,'XScale','log','XLim',[1 tmax],'YLim',[0 1.025], ...
    'XTick',[1 2 5 10 20 50 100],'YTick',[0 .25 .5 .75 1], ...
    'FontName','Arial','FontSize',font_size,'LineWidth',.65,'TickDir','out', ...
    'Box','on','Layer','top','XMinorGrid','off','YMinorGrid','off', ...
    'XGrid','on','YGrid','on','GridAlpha',.23);
ticks=[1 2 5 10 20 50 100];ticks=ticks(ticks<=tmax);
xticks(ax,ticks);xticklabels(ax,arrayfun(@num2str,ticks,'UniformOutput',false));
end

function [c,ls]=pf_style(method,n)
ids={'AHALS','HER','GN','L-BFGS-B','AHALS-HFA-E-BF','AHALS-HFB-E-BF', ...
    'AHALS-HFB-R-AF','AHALS-HA-R-AF','AHALS-HFB-E-AF','AHALS-HFB-N-AF'};
rgb=[119 119 119;17 17 17;0 114 189;213 94 0;0 158 115;178 24 107; ...
    123 82 171;218 158 0;0 158 115;76 168 222];
styles={'--','-','-.','-.','--','-','--','-','-','--'};
key=find(strcmp(ids,method),1);
if isempty(key)
    c=hsv2rgb([mod(n*.61803398875,1),.72,.72]);ls='-';
else
    c=rgb(key,:)/255;ls=styles{key};
end
end

function pf_legend(tl,h,methods,cfg)
lg=legend(h,regexprep(methods,'^AHALS-(H.*)$','$1'),'Interpreter','none', ...
    'FontName','Arial','FontSize',pf_get(cfg,'legend_size',8), ...
    'NumColumns',min(4,numel(methods)),'Box','off','Orientation','horizontal');
lg.Layout.Tile='south';
end

function pf_save(f,cfg,name)
if ~isfolder(cfg.output_dir),mkdir(cfg.output_dir);end
drawnow;
output=fullfile(cfg.output_dir,[name,'.pdf']);
exportgraphics(f,output,'ContentType','vector','BackgroundColor','white');
if pf_get(cfg,'save_fig',true),savefig(f,fullfile(cfg.output_dir,[name,'.fig']));end
if ~pf_get(cfg,'show_figures',true),close(f);end
fprintf('Saved %s\n',output);
end

function draw_mnist(cfg)
% Both panels use the exact method order in the manuscript.
assert(isfolder(cfg.mnist_dir),'Missing completed MNIST rank directory: %s',cfg.mnist_dir);
requested={'AHALS','HER','GN','L-BFGS-B','AHALS-HFA-E-BF','AHALS-HFB-E-BF', ...
    'AHALS-HFB-R-AF','AHALS-HA-R-AF','AHALS-HFB-E-AF','AHALS-HFA-R-AF','AHALS-HFB-N-AF'};
[acc,class_methods]=repo_load_mnist_accuracy(cfg.mnist_dir);
[curves,fit_methods,opts,display_floor]=repo_load_mnist_medians(cfg,requested);
[has_curve,curve_cols]=ismember(requested,fit_methods);
[has_class,class_cols]=ismember(requested,class_methods);
assert(all(has_curve)&&all(has_class), ...
    'The MNIST result files must include all eleven methods reported in the paper.');
draw_mnist_inset(curves(curve_cols),requested,opts,display_floor,cfg);
draw_mnist_classification(acc(:,class_cols),requested,cfg);
end

function [acc,methods]=repo_load_mnist_accuracy(directory)
mat_file=fullfile(directory,'mnist_classification.mat');
csv_file=fullfile(directory,'mnist_classification_by_trial.csv');
if isfile(mat_file)
    S=load(mat_file,'acc','methods');
    assert(isfield(S,'acc')&&isfield(S,'methods')&&isnumeric(S.acc)&& ...
        size(S.acc,2)==numel(S.methods),'Invalid saved MNIST classification MAT.');
    methods=reshape(cellstr(string(S.methods)),1,[]);
    acc=double(S.acc);
else
    assert(isfile(csv_file),'Missing per-trial MNIST classification data.');
    T=readtable(csv_file,'TextType','string');
    assert(all(ismember({'start','method','accuracy','classification_valid'},T.Properties.VariableNames)), ...
        'Classification CSV must contain start, method, accuracy and classification_valid.');
    st=to_numeric(T.start); names=string(T.method);
    assert(all(isfinite(st)&st>=1&st<=10&st==fix(st)), 'Invalid trial identifiers.');
    methods=reshape(cellstr(unique(names,'stable')),1,[]);
    N=10;acc=NaN(N,numel(methods));
    for m=1:numel(methods)
        take=names==string(methods{m});
        assert(nnz(take)==N&&numel(unique(st(take)))==N,'Missing or duplicate classifier trials.');
        flags=lower(strtrim(string(T.classification_valid(take))));
        assert(all(ismember(flags,["true","false","1","0"])), ...
            'Invalid saved classification validity flags.');
        valid=flags=="true"|flags=="1";
        vals=to_numeric(T.accuracy(take)); vals(~valid)=NaN;
        assert(all(isfinite(vals(valid))&vals(valid)>=0&vals(valid)<=1), ...
            'Expected saved per-trial accuracy fractions in [0,1].');
        acc(st(take),m)=100*vals; % by-trial CSV stores fractions; MAT stores percentages
    end
end
assert(size(acc,1)==10 && all(isnan(acc(:))| ...
    (isfinite(acc(:))&acc(:)>=0&acc(:)<=100)), ...
    'Expected ten saved classification trials with percentages in [0,100].');
assert(numel(unique(methods))==numel(methods),'Duplicate classification method IDs.');
fprintf('Loaded actual MNIST classification: %d starts x %d methods.\n',size(acc));
end

function [curves,methods,opts,display_floor]=repo_load_mnist_medians(cfg,requested)
% Use the saved curve MAT from plot_mnist_median_inset if it exists.
opts=repo_mnist_inset_defaults();
datafile=cfg.mnist_inset_data;
if isempty(datafile)
    local_dir=fullfile(cfg.mnist_dir,'median_inset');
    candidate=fullfile(local_dir,'mnist_median_inset_data_100s_5s_wide.mat');
    if isfile(candidate),datafile=candidate;
    else,datafile=fullfile(local_dir,'mnist_median_inset_data.mat');end
end
if ~isempty(cfg.mnist_inset_data)
    assert(isfile(datafile),'Explicit MNIST median MAT was not found: %s.', char(datafile));
end
if isfile(datafile)
    S=load(datafile,'curves','methods','cfg','display_floor');
    assert(all(isfield(S,{'curves','methods','cfg','display_floor'})), ...
        'Missing saved inset curve fields in %s.',datafile);
    assert(S.cfg.full_time==opts.full_time, ...
        'Select saved median data with the original 100-second overall window.');
    % Preserve recorded limits but keep the final paper layout.
    for name={'full_ylim','zoom_ylim'}
        if isfield(S.cfg,name{1}), opts.(name{1})=S.cfg.(name{1}); end
    end
    % Changing an inset does not change the pointwise median.
    % Insert the zoom boundary, if absent, using the previous event.
    methods=reshape(cellstr(string(S.methods)),1,[]);
    curves=reshape(S.curves,1,[]);display_floor=double(S.display_floor);
    for k=1:numel(curves)
        T=curves{k}; t=T.time_seconds; z=opts.zoom_time;
        if ~any(t==z)
            i=find(t<z,1,'last');
            assert(~isempty(i)&&i<height(T),'Saved median grid does not span the zoom range.');
            row=T(i,:);row.time_seconds=z;
            curves{k}=[T(1:i,:);row;T(i+1:end,:)];
        end
    end
    fprintf('Loaded saved MNIST median curves: %s\n',datafile);
else
    [curves,methods,display_floor]=repo_rebuild_mnist_medians(cfg.mnist_dir,opts,requested);
end
assert(iscell(curves)&&numel(curves)==numel(methods)&& ...
    numel(unique(methods))==numel(methods)&& ...
    isscalar(display_floor)&&isfinite(display_floor)&&display_floor>0, ...
    'Invalid saved median curve data.');
for k=1:numel(curves)
    T=curves{k};assert(istable(T)&& ...
        all(ismember({'time_seconds','median_f_data','finite_starts'},T.Properties.VariableNames)), ...
        'Invalid saved median curve table.');
    t=double(T.time_seconds(:)); y=double(T.median_f_data(:));
    assert(~isempty(t)&&all(isfinite(t)&t>=0&t<=100)&&all(diff(t)>0)&& ...
        t(1)==0&&t(end)==100&&any(t==opts.zoom_time)&& ...
        all((isfinite(y)&y>=0)|y==Inf),'Invalid 100/5-second median history.');
end
end

function opts=repo_mnist_inset_defaults()
opts=struct('full_time',100,'zoom_time',5,'full_ylim',[],'zoom_ylim',[], ...
    'show_zoom_region',true,'show_connector',true, ...
    'connector_color',[0.48 0.48 0.48]);
end

function [curves,methods,display_floor]=repo_rebuild_mnist_medians(result_dir,cfg,methods)
assert(isfile(fullfile(result_dir,'manifest.mat'))&&isfolder(fullfile(result_dir,'runs')), ...
    'Missing saved median data and original MNIST run bank. No solver was run.');
M=load(fullfile(result_dir,'manifest.mat'),'cfg','metadata');
assert(isfield(M,'cfg')&&isfield(M,'metadata'),'Missing real-data manifest fields.');
saved=M.cfg; N=saved.starts;
assert(saved.datasets==1&&N==10&&isscalar(saved.cases)&&saved.cases.rank==20&& ...
    strcmpi(char(string(M.metadata.dataset_name)),'mnist'), ...
    'Expected a completed MNIST real-data experiment.');
assert(isfinite(saved.max_time)&&cfg.full_time<=saved.max_time, ...
    'The overall range must be inside the original common solver time budget.');
all_methods=reshape(cellstr(string(saved.methods)),1,[]);
assert(~isempty(methods)&&numel(unique(methods))==numel(methods)&& ...
    all(ismember(methods,all_methods)), ...
    'Select distinct saved method IDs, with their exact names.');
K=numel(methods);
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
curves=cell(1,K);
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
    positive=[positive;med(isfinite(med)&med>0)]; %#ok<AGROW>
    any_zero=any_zero||any(med==0);
end
assert(~isempty(positive)||any_zero,'No valid median fitting history to display.');
% Display zero at a documented positive floor only because the plot is log.
% The saved data below retains exact zeros and Inf.
if isempty(positive),display_floor=eps;
else,display_floor=max(realmin,min(positive)/10);end
end

function draw_mnist_inset(curves,methods,cfg,display_floor,paper_cfg)
% Final paper layout: 7 in wide, 100 s full view, 5 s inset.
cfg.figure_size=[7.00 2.16];
cfg.main_position=[0.086 0.3166667 0.898 0.6525];
cfg.inset_position=[0.43 0.35 0.49 0.60];
cfg.legend_position=[0.020 0.008333 0.960 0.148333];
cfg.font_size=8.5;
cfg.inset_font_size=7.2;
cfg.legend_size=7.7;
cfg.line_width=1.05;
legend_columns=7;
K=numel(methods);positive=[];any_zero=false;
for k=1:K
    med=curves{k}.median_f_data;
    positive=[positive;med(isfinite(med)&med>0)]; %#ok<AGROW>
    any_zero=any_zero||any(med==0);
end
assert(~isempty(positive)||any_zero,'No valid saved MNIST objective values.');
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
%% Publication figure: one main axes plus an embedded inset.
vis='off';if paper_cfg.show_figures,vis='on';end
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
    [rgb,ls]=repo_mnist_style(methods{k},k);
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
    'NumColumns',min(legend_columns,K),'FontSize',cfg.legend_size,'Box','off','Location','none');
leg.ItemTokenSize=[16 8];
leg.Units='normalized';leg.Position=cfg.legend_position;
ax.Position=p;

% White-backed inset is drawn above the main axes, inside its plotting box.
% It uses the exact same median histories and method styles.
az=axes('Parent',fig,'Units','normalized','Position',q,'Color','white');
hold(az,'on');
for k=1:K
    T=curves{k};x=T.time_seconds;y=T.median_f_data;
    y(~isfinite(y))=NaN;y(y==0)=display_floor;
    [rgb,ls]=repo_mnist_style(methods{k},k);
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

pf_save(fig,paper_cfg,'mnist_median_fit_inset_100s_5s_wide');
end

function [rgb,ls]=repo_mnist_style(method,k)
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

function draw_mnist_classification(acc,methods,cfg)
% Per-start held-out accuracies in the same method order as the inset.
assert(exist('boxplot','file')==2,'Statistics and Machine Learning Toolbox is needed for boxplot.');
ns=size(acc,1);nm=numel(methods);palette=lines(nm);
shortnames=regexprep(methods,'^AHALS-(H.*)$','$1');
vis='off'; if cfg.show_figures,vis='on';end
fig=figure('Color','w','Visible',vis,'Renderer','painters','Units','inches', ...
    'Position',[1 1 7.00 1.57]);
ax=axes('Parent',fig,'Units','normalized','Position',[0.087 0.190 0.897 0.764]);
nonempty=any(isfinite(acc),1);
if any(nonempty)
    positions=find(nonempty);
    boxplot(ax,acc(:,nonempty),'Positions',positions,'Labels',shortnames(nonempty), ...
        'Colors',palette(nonempty,:),'Symbol','','Orientation','vertical');
    hold(ax,'on');
    for k=1:nm
        good=isfinite(acc(:,k));jj=find(good);
        plot(ax,k+0.06*sin(1.9*jj),acc(good,k),'o','MarkerSize',3, ...
            'MarkerEdgeColor',palette(k,:),'LineStyle','none');
    end
else
    text(ax,(nm+1)/2,50,'No valid accuracy values','HorizontalAlignment','center');
end
ticktext=cell(1,nm);
for k=1:nm
    ticktext{k}=sprintf('%s (%d/%d)',shortnames{k},nnz(isfinite(acc(:,k))),ns);
end
xlim(ax,[0.5 nm+0.5]);xticks(ax,1:nm);ylabel(ax,'Held-out accuracy (%)');
if all(isfinite(acc(:))), xticklabels(ax,shortnames);
else, xticklabels(ax,ticktext); end
xtickangle(ax,0);
vals=acc(isfinite(acc));
if ~isempty(vals)
    ylim(ax,[min(30,floor(min(vals))),max(94,ceil(max(vals)))]);
    yticks(ax,40:10:90);
end
set(ax,'FontSize',7.8,'FontName','Arial','TickLabelInterpreter','none','Box','on', ...
    'XGrid','off','YGrid','on','GridAlpha',.20,'LineWidth',.65);
ax.Position=[0.087 0.190 0.897 0.764];
pf_save(fig,cfg,'mnist_classification_wide');
end

function x=to_numeric(v)
if isnumeric(v)||islogical(v), x=double(v(:));
else, x=str2double(string(v(:))); end
end
