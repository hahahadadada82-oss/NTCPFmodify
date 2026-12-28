%% Paper real-data workflow, 10 shared initializations, all 23 methods.
% Run from this folder. Prepare the input before starting a new solve.
% Edit ONLY the following configuration. Execute one stage at a time.
settings=struct();

%% 1. Stage and dataset selection
% prepare -> collinearity -> plan -> new -> median -> classify (COIL only)
% Use resume to continue a particular interrupted rank, analyze to redraw
% the standard offline profiles; neither median nor classify solves again.
settings.action='plan';
settings.dataset_names={'enron'};   % Optional additional examples: coil20, neuronal
settings.study_name='enron_r5';

%% 2. Input preparation and directories
settings.data_root='';       % Default: repository/dataset
settings.prepared_root='';   % Default: repository/allatonce/results/real_data/prepared
settings.results_root='';    % Default: repository/allatonce/results/real_data
% Set a shorter results_root if Windows limits the output path length.
settings.reuse_prepared=true; % Use the explicitly selected prepared tensor, if it exists
settings.auto_download=false;  % Restore missing original Git LFS objects only
settings.download_ref='main';

settings.neuron_variable=''; % Actual variable in data_root/high_dim_image.mat
% Optional Kaggle alternative: select a folder of the 283 original image
% files (no segmentation masks). Constructs a NEW, documented gray tensor.
settings.neuronal_image_dir='';

% Choose Enron protocol explicitly. The original 200x200x196 construction
% was not recovered from the old code backup. Default: documented NEW
% CSV reconstruction. If the original MAT exists, set rebuild=false and
% enron_prepared_file to its path (or reuse existing prepared/enron.mat).
settings.enron_rebuild_from_csv=true;
settings.enron_prepared_file='';
settings.enron_variable='';
settings.python_executable='python';
settings.enron_window_start=''; % Deterministic busiest 196-week window

% Full neuronal tensor, no Tucker preprocessing. Only enable solve if
% sufficient RAM is available (raw double alone is about 4.05 GiB).
settings.allow_large_dense=false;

%% CP ranks
settings.ranks.neuronal=20;
settings.ranks.enron=5;
settings.ranks.coil20=20;

%% 3. CP ranks and ALL 23 method configurations
settings.methods={'AHALS','HER','GN','L-BFGS-B'};
for step={'HA','HFA','HFB'}
    for modif={'N','E','R'}
        for projection={'BF','AF'}
            settings.methods{end+1}=strjoin( ...
                {'AHALS',step{1},modif{1},projection{1}},'-');
        end
    end
end
settings.methods{end+1}='AHALS-HC-N-BF';
settings.starts=10;           % A SINGLE observed tensor, 10 shared U0
settings.seed=1;

%% 4. Common solver parameters
settings.max_time=600;
settings.max_iters=1000;
settings.kkt_tolerance=1e-6;
settings.xi=1e-30;
settings.inner_iters=500;
settings.inner_tolerance=0.1;
settings.halpern_safeguard=false;
settings.check_interval=5;
settings.safeguard_decrease_fraction=0.1;

%% 5. Offline collinearity, median curves, and downstream classification
settings.fiber_samples=1000;
settings.pair_samples=10000;
settings.block_slices=4;      % Set to 1 if memory is tight
settings.collinearity_seed=1;
settings.median_methods = { ...
    'AHALS', ...
    'HER', ...
    'GN', ...
    'L-BFGS-B', ...
    'AHALS-HFA-E-BF', ...
    'AHALS-HFB-E-BF', ...
    'AHALS-HFB-R-AF', ...
    'AHALS-HA-R-AF'};
settings.classification_methods={}; % Empty: all 23
settings.training_fractions=[0.7 0.3];

%% 6. Environment
settings.auto_setup=true;
settings.mingw_root=getenv('MW_MINGW64_LOC');
settings.tensorlab_root='';
settings.lbfgsb_root='';

%% ================= END USER CONFIGURATION =================
repo=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(repo,'requirements.m')) && isfolder(fullfile(repo,'allatonce')), ...
    'Place this launcher and the helpers at the existing repository root.');
addpath(repo,'-begin');
addpath(fullfile(repo,'revision'),'-begin');
addpath(fullfile(repo,'allatonce'),'-begin');
r4a_setup();
action=lower(char(settings.action));
assert(ismember(action,{'prepare','collinearity','plan','new','resume','analyze','median','classify'}), ...
    'Unknown action: %s.',action);
names=cellstr(string(settings.dataset_names(:))).';
assert(~isempty(names) && all(ismember(names,{'enron','coil20','neuronal'})) && ...
    numel(unique(names))==numel(names),'Select unique real dataset names.');
assert(ischar(settings.study_name)&&~isempty(regexp(settings.study_name,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'Use a short study_name containing letters, numbers, underscores or hyphens.');
if strcmp(action,'classify')
    assert(isequal(names,{'coil20'})&&isequal(settings.ranks.coil20,20), ...
        'Classification applies only to COIL-20 at rank 20.');
end
root=fullfile(repo,'allatonce','results','real_data');
if isempty(settings.data_root)
    settings.data_root=fullfile(repo,'dataset');
    if isequal(names,{'enron'}) && ~settings.auto_download && ...
            ~isfile(fullfile(settings.data_root,'emails.csv')) && ...
            isfile(fullfile(fileparts(repo),'emails.csv'))
        settings.data_root=fileparts(repo);
    end
end
if isempty(settings.prepared_root), settings.prepared_root=fullfile(root,'prepared'); end
if isempty(settings.results_root), settings.results_root=root; end
study_root=fullfile(settings.results_root,settings.study_name);
dims=struct('enron',[200 200 196],'coil20',[128 128 1440],'neuronal',[1200 1600 283]);
tags=struct('enron','enron','coil20','coil20','neuronal','neuronal');
if settings.enron_rebuild_from_csv
    assert(isempty(settings.enron_prepared_file),'Choose original Enron MAT OR the new CSV reconstruction.');
    tags.enron='enron_rebuilt';
end
if ~isempty(settings.neuronal_image_dir), tags.neuronal='neuronal_kaggle'; end
files=struct();
jobs=struct('name',{},'rank',{},'input',{},'outdir',{});
for i=1:numel(names)
    name=names{i}; files.(name)=fullfile(settings.prepared_root,[tags.(name),'.mat']);
    rank_list=settings.ranks.(name);
    validateattributes(rank_list,{'numeric'},{'vector','finite','positive','integer'});
    assert(numel(unique(rank_list))==numel(rank_list),'Repeated CP rank.');
    for r=rank_list(:).'
        jobs(end+1)=struct('name',name,'rank',r,'input',files.(name), ...
            'outdir',fullfile(study_root,name,sprintf('rank_%02d',r))); %#ok<SAGROW>
    end
end
fprintf('\nStudy %s | %s | %d rank jobs | %d methods | %d starts\n', ...
    settings.study_name,action,numel(jobs),numel(settings.methods),settings.starts);
for i=1:numel(jobs)
    fprintf('  %s R=%d | %s\n',jobs(i).name,jobs(i).rank,jobs(i).outdir);
end

%% Prepare once; preparation is never part of solver wall-clock timing.
if strcmp(action,'prepare')
    if ~isfolder(settings.prepared_root), mkdir(settings.prepared_root); end
    for i=1:numel(names)
        name=names{i}; file=files.(name);
        if settings.reuse_prepared && isfile(file)
            validate_prepared(file,name,dims.(name));
            fprintf('Using already prepared tensor: %s\n',file);
            continue;
        end
        if strcmp(name,'neuronal') && ~isempty(settings.neuronal_image_dir)
            r4u_prepare_neuronal_images(settings.neuronal_image_dir,file);
        elseif strcmp(name,'enron') && settings.enron_rebuild_from_csv
            if settings.auto_download
                r4u_download_real_data(settings.data_root,{'enron'},struct('ref',settings.download_ref));
            end
            r4u_rebuild_enron(fullfile(settings.data_root,'emails.csv'),file, ...
                struct('python_executable',settings.python_executable, ...
                       'window_start',settings.enron_window_start));
        else
            use_original_enron=strcmp(name,'enron')&&~isempty(settings.enron_prepared_file);
            if settings.auto_download && ~use_original_enron
                r4u_download_real_data(settings.data_root,{name},struct('ref',settings.download_ref));
            end
            r4u_prepare_real_data(settings.data_root,name,file, ...
                struct('neuron_variable',settings.neuron_variable, ...
                       'enron_prepared_file',settings.enron_prepared_file, ...
                       'enron_variable',settings.enron_variable, ...
                       'allow_large_dense',settings.allow_large_dense));
        end
        validate_prepared(file,name,dims.(name));
    end
    fprintf('Prepared tensors ready in %s. Next action: collinearity.\n',settings.prepared_root);
    return;
end

%% Preview the job list before preparing a potentially large tensor.
if strcmp(action,'plan') && ~all(arrayfun(@(job)isfile(job.input),jobs))
    for i=1:numel(names)
        fprintf('  Prepared input %s (present=%d)\n',files.(names{i}),isfile(files.(names{i})));
    end
    count=numel(jobs)*numel(settings.methods)*settings.starts;
    fprintf('%d planned solves, cap sum %.2f hours. No solver started.\n',count,count*settings.max_time/3600);
    return;
end
%% Before any solve, require the exact prepared tensors. No data generation.
if ismember(action,{'collinearity','plan','new','resume'})
    for i=1:numel(names)
        name=names{i}; validate_prepared(files.(name),name,dims.(name));
    end
end
if strcmp(action,'collinearity')
    out=fullfile(study_root,'collinearity');
    if ~isfolder(out), mkdir(out); end
    all_summary=table(); all_spectrum=table();
    for i=1:numel(names)
        name=names{i};
        opt=struct('seed',settings.collinearity_seed,'fiber_samples',settings.fiber_samples, ...
            'pair_samples',settings.pair_samples,'block_slices',settings.block_slices, ...
            'ranks',settings.ranks.(name),'max_rank',max(settings.ranks.(name)));
        report=r4u_real_tensor_collinearity(files.(name),fullfile(out,name),opt);
        if isempty(all_summary), all_summary=report.summary; else, all_summary=[all_summary;report.summary]; end %#ok<AGROW>
        if isempty(all_spectrum), all_spectrum=report.rank_metrics; else, all_spectrum=[all_spectrum;report.rank_metrics]; end %#ok<AGROW>
        clear report
    end
    writetable(all_summary,fullfile(out,'all_datasets_fiber_summary.csv'));
    writetable(all_spectrum,fullfile(out,'all_datasets_sampled_rank_metrics.csv'));
    fprintf('Pre-factorization collinearity reports: %s\n',out);
    return;
end

%% Set up AHALS/HER/GN/L-BFGS-B only when solving.
options=struct('action',action,'output_dir','','methods',{settings.methods}, ...
    'starts',settings.starts,'seed',settings.seed,'max_time',settings.max_time, ...
    'max_iters',settings.max_iters,'kkt_tolerance',settings.kkt_tolerance, ...
    'xi',settings.xi,'inner_iters',settings.inner_iters,'inner_tolerance',settings.inner_tolerance, ...
    'halpern_safeguard',settings.halpern_safeguard,'check_interval',settings.check_interval, ...
    'safeguard_decrease_fraction',settings.safeguard_decrease_fraction, ...
    'allow_large_dense',settings.allow_large_dense);
if strcmp(action,'plan')
    for i=1:numel(jobs)
        options.output_dir=jobs(i).outdir;
        r4u_run_real(jobs(i).input,jobs(i).rank,options);
    end
    count=numel(jobs)*numel(settings.methods)*settings.starts;
    fprintf('%d nominal new solves, cap sum %.2f hours. No solvers started.\n',count,count*settings.max_time/3600);
    return;
end
for i=1:numel(jobs)
    exists=isfile(fullfile(jobs(i).outdir,'manifest.mat'));
    if strcmp(action,'new')
        assert(~exists,'Study already exists: %s. Use resume or select unstarted rank(s).',jobs(i).outdir);
    else
        assert(exists,'Missing run manifest: %s. Select only previously started ranks.',jobs(i).outdir);
    end
end
if ismember(action,{'new','resume'}) && settings.auto_setup
    requirements_selected_bases={};
    for i=1:numel(settings.methods)
        m=r4a_method_spec(settings.methods{i});
        requirements_selected_bases{end+1}=m.base_method; %#ok<SAGROW>
    end
    requirements_selected_bases=unique(requirements_selected_bases,'stable');
    mingw_root=settings.mingw_root; tensorlab_root=settings.tensorlab_root; lbfgsb_root=settings.lbfgsb_root;
    requirements;
end
for i=1:numel(jobs)
    job=jobs(i); options.output_dir=job.outdir;
    switch action
        case {'new','resume','analyze'}
            r4u_run_real(job.input,job.rank,options);
        case 'median'
            r4u_plot_real_median(job.outdir,fullfile(job.outdir,'median10'), ...
                struct('methods',{settings.median_methods}));
        case 'classify'
            r4u_classify_real_coil20(job.outdir, ...
                struct('methods',{settings.classification_methods}, ...
                       'train_fractions',settings.training_fractions));
    end
end
fprintf('\nFinished %s. Study output: %s\n',action,study_root);

function validate_prepared(file,name,expected_dims)
assert(isfile(file),'Missing prepared %s tensor: %s. Run prepare first.',name,file);
w=whos('-file',file,'Y');
assert(isscalar(w)&&isequal(w.size,expected_dims)&&strcmp(w.class,'double'), ...
    'Prepared Y must be dense double of size %s: %s.',mat2str(expected_dims),file);
m=load(file,'metadata');
assert(isfield(m,'metadata')&&isfield(m.metadata,'dataset_name')&& ...
    strcmp(char(string(m.metadata.dataset_name)),name), ...
    'Prepared metadata dataset_name differs: %s.',file);
if strcmp(name,'coil20')
    labelhdr=whos('-file',file,'labels');
    assert(isscalar(labelhdr)&&prod(labelhdr.size)==expected_dims(3), ...
        'Prepared COIL-20 file lacks the 1440 image labels.');
end
end
