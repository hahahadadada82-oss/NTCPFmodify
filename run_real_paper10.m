%% Paper Enron experiment: rank-5 nonnegative CP with ten shared starts.
% Edit the configuration below, then run this script from the repository.
% Use plot_paper_figures('enron') to render the final Enron fitting histories.
settings=struct();

%% 1. Action and input/output locations
settings.action='plan'; % prepare / collinearity / plan / new / resume / analyze
settings.study_name='real_s10_d03_off_tol4';
settings.data_root='';       % Default: repository/dataset
settings.results_root='';    % Default: repository/allatonce/results/real_data
settings.csv_file='';        % Default: data_root/emails.csv
settings.prepared_file='';   % Default: results_root/prepared/enron_rebuilt.mat
settings.auto_download=true; % Only for a missing/default CSV or an LFS pointer
settings.download_ref='reviewer4-cleanup-20261207'; % Archived LFS object; not this branch
settings.python_executable='python'; % Python >= 3.9; may be a full executable path
settings.enron_window_start='';      % Empty uses deterministic busiest 196-week window

%% 2. Reproduce the original observed-data solver protocol
settings.starts=10;
settings.seed=1;
settings.max_time=600;
settings.max_iters=1000;
settings.kkt_tolerance=1e-4;
settings.inner_iters=500;
settings.inner_tolerance=0.3;
settings.xi=1e-30;

%% 3. Optional input diagnostics and native dependencies
settings.fiber_samples=1000;
settings.pair_samples=10000;
settings.block_slices=4;
settings.auto_setup=true;
settings.mingw_root='';      % Optional Windows compiler path
settings.tensorlab_root='';  % Optional external-package paths
settings.lbfgsb_root='';

%% ================= END USER CONFIGURATION =================
repo=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(repo,'requirements.m')) && isfolder(fullfile(repo,'allatonce')), ...
    'Keep run_real_paper10.m at the repository root.');
addpath(repo,'-begin');
addpath(fullfile(repo,'revision'),'-begin');
addpath(fullfile(repo,'allatonce'),'-begin');
r4a_setup();
action=lower(char(settings.action));
assert(ismember(action,{'prepare','collinearity','plan','new','resume','analyze'}), ...
    'Unknown Enron action: %s.',action);
assert(ischar(settings.study_name) && ...
    ~isempty(regexp(settings.study_name,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'Use a short study_name of letters, digits, underscores and hyphens.');
if isempty(settings.data_root), settings.data_root=fullfile(repo,'dataset'); end
if isempty(settings.results_root), settings.results_root=fullfile(repo,'allatonce','results','real_data'); end
if isempty(settings.csv_file), settings.csv_file=fullfile(settings.data_root,'emails.csv'); end
if isempty(settings.prepared_file)
    settings.prepared_file=fullfile(settings.results_root,'prepared','enron_rebuilt.mat');
end
study_root=fullfile(settings.results_root,settings.study_name);
outdir=fullfile(study_root,'enron','rank_05');
file=char(settings.prepared_file);
rank_value=5;
methods={'AHALS','HER','GN','L-BFGS-B'};
for step={'HA','HFA','HFB'}
    for modif={'N','E','R'}
        for projection={'BF','AF'}
            methods{end+1}=strjoin({'AHALS',step{1},modif{1},projection{1}},'-'); %#ok<SAGROW>
        end
    end
end
methods{end+1}='AHALS-HC-N-BF';
fprintf('\nEnron study %s | %s | R=%d | %d starts x %d methods\n', ...
    settings.study_name,action,rank_value,settings.starts,numel(methods));
fprintf('Output: %s\n',outdir);

if strcmp(action,'prepare')
    if isfile(file)
        validate_enron_prepared(file,settings.enron_window_start);
        fprintf('Reusing existing prepared Enron tensor: %s\n',file);
        fprintf('Use a different prepared_file to rebuild or change the CSV/window.\n');
    else
        csv=char(settings.csv_file);
        if settings.auto_download && needs_payload(csv)
            [folder,base,ext]=fileparts(csv);
            assert(strcmp([base ext],'emails.csv'), ...
                'Automatic restore requires the standard filename emails.csv; supply the selected CSV locally.');
            if isempty(folder), folder=pwd; end
            r4u_download_enron(folder,settings.download_ref);
        end
        r4u_rebuild_enron(csv,file,struct('python_executable',settings.python_executable, ...
            'window_start',settings.enron_window_start));
        validate_enron_prepared(file,settings.enron_window_start);
    end
    fprintf('Prepared Enron tensor. Next: plan (or collinearity).\n');
    return;
end

if ~strcmp(action,'analyze')
    validate_enron_prepared(file,settings.enron_window_start);
end
if strcmp(action,'collinearity')
    options=struct('seed',settings.seed,'fiber_samples',settings.fiber_samples, ...
        'pair_samples',settings.pair_samples,'block_slices',settings.block_slices, ...
        'ranks',rank_value,'max_rank',rank_value);
    r4u_real_tensor_collinearity(file,fullfile(study_root,'collinearity','enron'),options);
    fprintf('Enron diagnostics completed without solving.\n');
    return;
end

manifest=fullfile(outdir,'manifest.mat');
if strcmp(action,'new')
    assert(~isfolder(outdir) && ~isfile(outdir), ...
        'Output already exists: %s. Use resume or select a different study_name.',outdir);
elseif ismember(action,{'resume','analyze'})
    assert(isfile(manifest),'Missing run manifest: %s.',manifest);
end
if ismember(action,{'new','resume'}) && settings.auto_setup
    requirements_selected_bases={'AHALS','HER','GN','L-BFGS-B'}; %#ok<NASGU>
    mingw_root=settings.mingw_root; %#ok<NASGU>
    tensorlab_root=settings.tensorlab_root; %#ok<NASGU>
    lbfgsb_root=settings.lbfgsb_root; %#ok<NASGU>
    requirements;
end
options=struct('action',action,'output_dir',outdir,'methods',{methods}, ...
    'starts',settings.starts,'seed',settings.seed,'max_time',settings.max_time, ...
    'max_iters',settings.max_iters,'kkt_tolerance',settings.kkt_tolerance, ...
    'xi',settings.xi,'inner_iters',settings.inner_iters,'inner_tolerance',settings.inner_tolerance, ...
    'halpern_safeguard',false,'check_interval',5,'safeguard_decrease_fraction',1, ...
    'normalize_data',false,'lbfgs_memory',10,'cg_max_iters',15,'cg_tol',1e-6, ...
    'allow_large_dense',true);
if strcmp(action,'plan')
    count=numel(methods)*settings.starts;
    fprintf('%d nominal solves; %.2f cap-hours (not a runtime prediction).\n', ...
        count,count*settings.max_time/3600);
end
r4u_run_real(file,rank_value,options);

function validate_enron_prepared(file,requested_window)
assert(isfile(file),'Missing prepared Enron tensor: %s. Run prepare first.',file);
w=whos('-file',file,'Y');
assert(isscalar(w) && strcmp(w.class,'double') && isequal(w.size,[200 200 196]), ...
    'Prepared Enron Y must be a 200 x 200 x 196 double tensor: %s.',file);
m=load(file,'metadata');
assert(isfield(m,'metadata') && isstruct(m.metadata) && ...
    all(isfield(m.metadata,{'dataset_name','preprocessing','objective_space'})) && ...
    strcmp(char(string(m.metadata.dataset_name)),'enron'), ...
    'Prepared file lacks Enron provenance: %s.',file);
if ~isempty(requested_window)
    assert(isfield(m.metadata,'window_requested_start') && ...
        strcmp(char(string(m.metadata.window_requested_start)),char(string(requested_window))), ...
        'Prepared Enron window differs. Use another prepared_file.');
end
end

function value=needs_payload(file)
if ~isfile(file), value=true; return; end
fid=fopen(file,'rb');
assert(fid>=0,'Cannot read CSV: %s.',file);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
head=char(fread(fid,128,'*uint8').');
value=startsWith(head,'version https://git-lfs.github.com/spec/v1');
end
