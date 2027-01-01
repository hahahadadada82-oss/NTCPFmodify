function plot_paper_figures(panel,root,out)
%PLOT_PAPER_FIGURES Read saved results. No optimization or classification.
% plot_paper_figures('profiles', 'D:/archive/study')
% plot_paper_figures('enron', 'D:/archive/real_data')
% Supply a single study folder if the archive has multiple matching studies.
if nargin<1 || isempty(panel), panel='all'; end
if nargin<2 || isempty(root)
    root=fullfile(fileparts(mfilename('fullpath')),'allatonce','results');
end
if nargin<3 || isempty(out), out=fullfile(pwd,'results_figures'); end
panel=validatestring(panel,{'all','profiles','endpoints','enron','mnist'});
assert(isfolder(root),'Choose the directory of extracted results: %s',char(root));
if ~isfolder(out), mkdir(out); end
if ismember(panel,{'all','profiles','endpoints'})
    tags={'C01_dense_low_clean_R5','C02_dense_low_noisy_R5', ...
          'C05_sparse_clean_R5','C06_sparse_noisy_R5'};
    matches=dir(fullfile(root,'**',tags{1}));
    parents=unique(string({matches([matches.isdir]).folder}));
    good=false(size(parents));
    for k=1:numel(parents)
        good(k)=all(isfolder(fullfile(parents(k),string(tags))));
    end
    folder=one(parents(good),'C01/C02/C05/C06 screen');
    if ~strcmp(panel,'endpoints'), plot_kkt_profiles_1x4(folder,out); end
    if ~strcmp(panel,'profiles'), plot_paper_endpoint_quality(folder,out,true,true); end
end
if ismember(panel,{'all','enron'})
    folders=rank_folders(root,'enron',5);
    if isempty(folders)
        files=dir(fullfile(root,'**','enron_fit_curves.mat'));
        if ~isempty(files), folders=fullfile(string({files.folder}),string({files.name})); end
    end
    plot_enron_best_fit_inset(one(folders,'Enron rank_05 or enron_fit_curves.mat'),out);
end
if ismember(panel,{'all','mnist'})
    plot_mnist_paper(one(rank_folders(root,'mnist',20),'MNIST rank_20'),out);
end
end

function folders=rank_folders(root,dataset,rank)
files=dir(fullfile(root,'**','manifest.mat'));
folders=strings(0,1);
for k=1:numel(files)
    folder=files(k).folder;
    if ~isfolder(fullfile(folder,'runs')), continue; end
    [~,leaf]=fileparts(folder);
    if ~strcmpi(leaf,sprintf('rank_%02d',rank)), continue; end
    M=load(fullfile(folder,'manifest.mat'),'metadata','cfg');
    if isfield(M,'metadata') && isfield(M.metadata,'dataset_name') && ...
            ismember(lower(string(M.metadata.dataset_name)),[string(dataset),string(dataset)+"_rebuilt"]) && ...
            isfield(M,'cfg') && M.cfg.cases.rank==rank && M.cfg.starts==10
        folders(end+1)=string(folder); %#ok<AGROW>
    end
end
end

function folder=one(folders,label)
if numel(folders)~=1
    disp(folders);
    error('Expected one %s under the supplied root. Found %d. Select a single study.',label,numel(folders));
end
folder=char(folders(1));
fprintf('%s: %s\n',label,folder);
end
