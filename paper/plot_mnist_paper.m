function output_dir=plot_mnist_paper(result_dir,output_dir)
%PLOT_MNIST_PAPER Redraw both wide panels of Fig. 8 from saved MNIST runs.
% No raw images, factorization, or classifier training are needed.
if nargin<1 || isempty(result_dir)
    repo=fileparts(mfilename('fullpath'));
    result_dir=fullfile(repo,'allatonce','results','real_data', ...
        'mnist_inductive_train1000_R20_s10_seed1_kkt1e4_d03_off','mnist','rank_20');
end
assert(isfile(fullfile(result_dir,'manifest.mat')) && isfolder(fullfile(result_dir,'runs')), ...
    'Select the completed MNIST directory containing manifest.mat and runs/.');
M=load(fullfile(result_dir,'manifest.mat'),'cfg','metadata');
assert(strcmpi(char(M.metadata.dataset_name),'mnist') && ...
    M.cfg.cases.rank==20 && M.cfg.starts==10, ...
    'The paper panels require ten shared starts at rank 20 on MNIST.');
assert(~isempty(which('boxplot')),'The accuracy panel requires the Statistics and Machine Learning Toolbox.');
[A,labels]=repo_load_mnist_accuracy(result_dir);
methods=reshape(cellstr(string(M.cfg.methods)),1,[]);
[found,order]=ismember(methods,labels);
assert(all(found) && numel(labels)==numel(methods), ...
    'The saved classification and fitting records must cover the same methods.');
class_file=fullfile(result_dir,'mnist_classification.mat');
if isfile(class_file)
    C=load(class_file,'train_metadata','cfg');
    assert(isequaln(C.train_metadata.split_id,M.metadata.split_id) && ...
        strcmp(C.cfg.input_sha256,M.cfg.input_sha256) && C.cfg.seed==M.cfg.seed, ...
        'The classification records do not match the fitted training input or seed.');
end
if nargin<2 || isempty(output_dir), output_dir=fullfile(result_dir,'paper_figures'); end
cfg=struct('output_dir',output_dir,'mnist_class_figsize',[7.00 1.57], ...
    'show_figures',true,'save_fig',true,'save_png',false);
plot_mnist_median_inset(result_dir,output_dir);
repo_mnist_classification(A(:,order),methods,cfg,true);
end

function value=pf_get(cfg,field,default)
if isfield(cfg,field), value=cfg.(field);else,value=default;end
end

function pf_save(f,cfg,name)
if ~isfolder(cfg.output_dir),mkdir(cfg.output_dir);end
drawnow;
output=fullfile(cfg.output_dir,[name,'.pdf']);
exportgraphics(f,output,'ContentType','vector','BackgroundColor','white');
if pf_get(cfg,'save_fig',true),savefig(f,fullfile(cfg.output_dir,[name,'.fig']));end
if pf_get(cfg,'save_png',false),exportgraphics(f,fullfile(cfg.output_dir,[name,'.png']),'Resolution',300);end
if ~pf_get(cfg,'show_figures',true),close(f);end
fprintf('Saved %s\n',output);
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
    st=double(T.start); names=string(T.method);
    assert(all(isfinite(st)&st>=1&st==fix(st)), 'Invalid trial identifiers.');
    methods=reshape(cellstr(unique(names,'stable')),1,[]);
    N=max(st);acc=NaN(N,numel(methods));
    for m=1:numel(methods)
        take=names==string(methods{m});
        assert(nnz(take)==N&&numel(unique(st(take)))==N,'Missing or duplicate classifier trials.');
        valid=T.classification_valid(take);
        if ~islogical(valid)&&~isnumeric(valid)
            valid=ismember(lower(string(valid)),["true","1"]);
        else,valid=logical(valid);end
        vals=double(T.accuracy(take)); vals(~valid)=NaN;
        acc(st(take),m)=100*vals; % by-trial CSV stores fractions; MAT stores percentages
    end
end
assert(size(acc,1)==10 && all(isnan(acc(:))| ...
    (isfinite(acc(:))&acc(:)>=0&acc(:)<=100)), ...
    'Expected ten saved classification trials with percentages in [0,100].');
assert(numel(unique(methods))==numel(methods),'Duplicate classification method IDs.');
fprintf('Loaded actual MNIST classification: %d starts x %d methods.\n',size(acc));
end

function repo_mnist_classification(acc,methods,cfg,wide)
% Actual accuracy observations and original method colors in both variants.
% The paper-wide version is a shallow vertical box plot in Fig. 8.
assert(exist('boxplot','file')==2,'Statistics and Machine Learning Toolbox is needed for boxplot.');
ns=size(acc,1);nm=numel(methods);palette=lines(nm);
shortnames=regexprep(methods,'^AHALS-(H.*)$','$1');
vis='off'; if cfg.show_figures,vis='on';end
if wide
    fig=figure('Color','w','Visible',vis,'Renderer','painters','Units','inches', ...
        'Position',[1 1 cfg.mnist_class_figsize]);
    ax=axes('Parent',fig,'Units','normalized','Position',[0.087 0.190 0.897 0.764]);
else
    fig=figure('Color','w','Visible',vis,'Renderer','painters','Units','centimeters', ...
        'Position',[2 2 max(19,nm*1.25) 10]);
    ax=axes(fig);
end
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
if wide
    if all(isfinite(acc(:))),xticklabels(ax,shortnames);
    else,xticklabels(ax,ticktext);end
    xtickangle(ax,0);
    vals=acc(isfinite(acc));
    if ~isempty(vals)
        ylim(ax,[min(30,floor(min(vals))),max(94,ceil(max(vals)))]);
        yticks(ax,40:10:90);
    end
    set(ax,'FontSize',7.8,'FontName','Arial','TickLabelInterpreter','none','Box','on', ...
        'XGrid','off','YGrid','on','GridAlpha',.20,'LineWidth',.65);
    ax.Position=[0.087 0.190 0.897 0.764];
    stem='mnist_classification_wide';
else
    xticklabels(ax,ticktext);xtickangle(ax,25);
    grid(ax,'on');set(ax,'FontSize',9,'TickLabelInterpreter','none');
    stem='mnist_classification';
end
pf_save(fig,cfg,stem);
end
