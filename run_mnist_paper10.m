%% MNIST: train-only nonnegative CP decomposition and held-out classification.
% Edit the configuration below and run this script from the repository.
% The solver uses official training images only. Use the final paper figure
% exporter for plots; this launcher writes run records and outcome tables.

%% ================= USER CONFIGURATION =================
settings=struct();
settings.action='plan'; % prepare / collinearity / plan / new / resume / analyze / classify
settings.study_name='mnist_inductive_train1000_R20_s10_seed1_kkt1e4_d03_off';
settings.data_root='';       % default: repository/dataset/mnist (IDX or IDX.gz)
settings.results_root='';    % default: repository/allatonce/results/real_data
settings.train_per_class=1000; % fixed balanced subset of official 60,000 training images
settings.test_per_class=[];   % []: ALL official 10,000 test images
settings.split_seed=1;        % data-subset sampling seed, independent of solver starts
settings.auto_download=true;  % download missing ORIGINAL MNIST files once

settings.rank=20;
settings.starts=10;
settings.seed=1;
% The eleven methods in the paper's fitting and classification panels.
settings.methods={'AHALS','HER','GN','L-BFGS-B', ...
    'AHALS-HFA-E-BF','AHALS-HFB-E-BF','AHALS-HFB-R-AF','AHALS-HA-R-AF', ...
    'AHALS-HFB-E-AF','AHALS-HFA-R-AF','AHALS-HFB-N-AF'};
settings.max_time=600;
settings.max_iters=1000;
settings.kkt_tolerance=1e-4;
settings.inner_iters=500;
settings.inner_tolerance=0.3;
settings.xi=1e-30;
settings.halpern_safeguard=false;
settings.check_interval=5;
settings.safeguard_decrease_fraction=1; % unused when safeguard is off
settings.allow_large_dense=false;
settings.lbfgs_memory=10;
settings.cg_max_iters=15;
settings.cg_tol=1e-6;

settings.classification_methods={}; % {}: all methods saved in this study
settings.encoding_tol=1e-7;        % independent held-out NNLS KKT tolerance
settings.encoding_max_iters=400;   % batched NNLS cap before checked fallback
settings.encoding_batch_size=256;
settings.svm_box_constraint=1;     % fixed, same linear SVM for all methods
settings.fiber_samples=1000;
settings.pair_samples=10000;
settings.block_slices=64; % optional input structural diagnostics only

settings.auto_setup=true;
settings.mingw_root='';
settings.tensorlab_root='';
settings.lbfgsb_root='';
%% ================= END USER CONFIGURATION =================

repo=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(repo,'requirements.m'))&&isfolder(fullfile(repo,'allatonce')) ...
    &&isfolder(fullfile(repo,'revision')), ...
    'Keep run_mnist_paper10.m at the repository root.');
addpath(repo,'-begin'); addpath(fullfile(repo,'revision'),'-begin');
addpath(fullfile(repo,'allatonce'),'-begin');
% Setup only establishes project paths; no compiled/native solver is built here.
r4a_setup();

action=lower(char(settings.action));
assert(ismember(action,{'prepare','collinearity','plan','new','resume','analyze','classify'}), ...
    'Unknown action: %s.',action);
assert(ischar(settings.study_name)&&~isempty(regexp(settings.study_name,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'Use a short study_name of letters, digits, underscores and hyphens.');
validateattributes(settings.rank,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(settings.starts,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(settings.split_seed,{'numeric'},{'scalar','integer','nonnegative','finite','<=',2^32-1});
validateattributes(settings.train_per_class,{'numeric'},{'scalar','integer','positive','finite'});
if ~isempty(settings.test_per_class)
    validateattributes(settings.test_per_class,{'numeric'},{'scalar','integer','positive','finite'});
end
if isempty(settings.data_root), settings.data_root=fullfile(repo,'dataset','mnist'); end
if isempty(settings.results_root), settings.results_root=fullfile(repo,'allatonce','results','real_data'); end
study_root=fullfile(settings.results_root,settings.study_name);
prepared_root=fullfile(study_root,'prepared');
outdir=fullfile(study_root,'mnist',sprintf('rank_%02d',settings.rank));
trainfile=fullfile(prepared_root,'mnist_train.mat');
testfile=fullfile(prepared_root,'mnist_test.mat');

methods=reshape(cellstr(string(settings.methods)),1,[]);
assert(~isempty(methods)&&numel(unique(methods))==numel(methods),'Methods must be nonempty and distinct.');
assert(~any(startsWith(methods,'AHALS-'))||any(strcmp(methods,'AHALS')), ...
    'Include AHALS when comparing AHALS-Halpern variants.');
fprintf('\nMNIST inductive study %s | %s | R=%d | %d starts x %d methods\n', ...
    settings.study_name,action,settings.rank,settings.starts,numel(methods));
fprintf('Output: %s\n',outdir);

if strcmp(action,'prepare')
    opts=struct('train_per_class',settings.train_per_class,'test_per_class',settings.test_per_class, ...
        'split_seed',settings.split_seed,'auto_download',settings.auto_download);
    [trainfile,testfile]=r4u_prepare_mnist(settings.data_root,prepared_root,opts);
    validate_pair(trainfile,testfile,settings);
    fprintf('Prepared TRAIN-only tensor and separate TEST file. Next: plan (or collinearity).\n');
    return;
end

% Offline analysis needs only the manifest and saved decomposition records.
manifest=fullfile(outdir,'manifest.mat');
if strcmp(action,'analyze')
    assert(isfile(manifest),'Missing run manifest: %s.',manifest);
    r4u_run_real(trainfile,settings.rank,struct('action','analyze','output_dir',outdir));
    return;
end

% All remaining stages consume existing files ONLY; no automatic re-sampling
% or re-download. Preparation settings must still match the saved split.
[trainmeta,~,dims]=validate_pair(trainfile,testfile,settings);

if strcmp(action,'collinearity')
    opts=struct('seed',settings.split_seed,'fiber_samples',settings.fiber_samples, ...
        'pair_samples',settings.pair_samples,'block_slices',settings.block_slices, ...
        'max_rank',settings.rank,'ranks',settings.rank);
    r4u_real_tensor_collinearity(trainfile,fullfile(study_root,'collinearity_mnist_train'),opts);
    fprintf('Training-tensor-only diagnostics completed; no solver called.\n');
    return;
end

if strcmp(action,'new')
    assert(~isfolder(outdir)&&~isfile(outdir), ...
        'Output already exists: %s. Resume the same completed/partial manifest or choose a NEW study_name.',outdir);
elseif ismember(action,{'resume','classify'})
    assert(isfile(manifest),'Missing run manifest: %s. Run new or select the exact completed study.',manifest);
    verify_manifest(manifest,trainfile,trainmeta,dims,settings,methods);
end

solver_opts=struct('action',action,'output_dir',outdir,'methods',{methods}, ...
    'starts',settings.starts,'seed',settings.seed,'max_time',settings.max_time, ...
    'max_iters',settings.max_iters,'kkt_tolerance',settings.kkt_tolerance, ...
    'xi',settings.xi,'inner_iters',settings.inner_iters,'inner_tolerance',settings.inner_tolerance, ...
    'halpern_safeguard',settings.halpern_safeguard,'check_interval',settings.check_interval, ...
    'safeguard_decrease_fraction',settings.safeguard_decrease_fraction, ...
    'allow_large_dense',settings.allow_large_dense,'normalize_data',false, ...
    'lbfgs_memory',settings.lbfgs_memory,'cg_max_iters',settings.cg_max_iters,'cg_tol',settings.cg_tol);
if strcmp(action,'plan')
    r4u_run_real(trainfile,settings.rank,solver_opts);
    fprintf('Nominal time caps: %d solves x %.1f s = %.2f cap-hours (not a prediction).\n', ...
        numel(methods)*settings.starts,settings.max_time,numel(methods)*settings.starts*settings.max_time/3600);
    return;
end

if ismember(action,{'new','resume'})
    if settings.auto_setup
        requirements_selected_bases={}; %#ok<NASGU>
        for k=1:numel(methods)
            spec=r4a_method_spec(methods{k});
            requirements_selected_bases{end+1}=spec.base_method; %#ok<SAGROW>
        end
        requirements_selected_bases=unique(requirements_selected_bases,'stable');
        mingw_root=settings.mingw_root; %#ok<NASGU>
        tensorlab_root=settings.tensorlab_root; %#ok<NASGU>
        lbfgsb_root=settings.lbfgsb_root; %#ok<NASGU>
        requirements;
    end
end
switch action
    case {'new','resume'}
        % The standard runner sees the training tensor Y only. Test data and
        % test labels are not passed to training or native solvers.
        r4u_run_real(trainfile,settings.rank,solver_opts);
    case 'classify'
        class_opts=struct('methods',{settings.classification_methods}, ...
            'encoding_tol',settings.encoding_tol,'encoding_max_iters',settings.encoding_max_iters, ...
            'encoding_batch_size',settings.encoding_batch_size, ...
            'svm_box_constraint',settings.svm_box_constraint);
        r4u_classify_mnist(outdir,testfile,class_opts);
end
fprintf('Finished %s.\n',action);

function [md,mt,dims]=validate_pair(trainfile,testfile,settings)
assert(isfile(trainfile)&&isfile(testfile), ...
    'Missing prepared files. Run settings.action=''prepare'' for this study first.');
A=load(trainfile,'metadata','labels'); B=load(testfile,'metadata','test_labels');
assert(all(isfield(A,{'metadata','labels'}))&&all(isfield(B,{'metadata','test_labels'})), ...
    'Missing prepared labels/metadata.');
md=A.metadata; mt=B.metadata;
required={'dataset_name','role','split_id','split_seed','train_per_class','test_per_class', ...
    'train_indices','test_indices','n_train','n_test'};
assert(all(isfield(md,required))&&all(isfield(mt,required)), ...
    'Prepared data lack split identity metadata. Reprepare in a NEW study.');
assert(strcmp(char(string(md.dataset_name)),'mnist')&&strcmp(char(string(mt.dataset_name)),'mnist') ...
    &&strcmp(char(string(md.role)),'train')&&strcmp(char(string(mt.role)),'test'), ...
    'Expected official MNIST TRAIN and TEST roles.');
for f=setdiff(required,{'role'})
    key=f{1}; assert(isequaln(md.(key),mt.(key)),'Train/test metadata differ: %s.',key);
end
assert(isequaln(double(md.split_seed),double(settings.split_seed))&& ...
    isequaln(double(md.train_per_class),double(settings.train_per_class))&& ...
    isequaln(double(md.test_per_class),double(settings.test_per_class)), ...
    'Prepared split differs from settings. Keep the same configuration or choose a NEW study_name.');
% Original train and test indices are independent official partitions, not
% a common index universe; their numeric values may coincide legitimately.
labels=double(A.labels(:)); testlabels=double(B.test_labels(:));
assert(isequal(unique(labels),(0:9).')&&isequal(unique(testlabels),(0:9).'), ...
    'Prepared training/test labels must cover digits 0--9.');
assert(numel(labels)==md.n_train&&numel(testlabels)==md.n_test ...
    &&numel(md.train_indices)==md.n_train&&numel(md.test_indices)==md.n_test, ...
    'Prepared counts/indices differ.');
assert(all(accumarray(labels+1,1,[10 1])==settings.train_per_class),'Unbalanced training subset.');
if ~isempty(settings.test_per_class)
    assert(all(accumarray(testlabels+1,1,[10 1])==settings.test_per_class),'Unbalanced test subset.');
else
    assert(md.n_test==10000,'Expected the entire official test partition.');
end
assert(numel(unique(md.train_indices))==md.n_train&& ...
    all(md.train_indices(:)>=1&md.train_indices(:)<=60000)&& ...
    numel(unique(md.test_indices))==md.n_test&&all(md.test_indices(:)>=1&md.test_indices(:)<=10000), ...
    'Invalid official partition indices.');
a=whos('-file',trainfile,'Y'); b=whos('-file',testfile,'Y_test');
dims=[28,28,double(md.n_train)];
assert(isscalar(a)&&isequal(a.size,dims)&&strcmp(a.class,'double')&& ...
    isscalar(b)&&isequal(b.size,[28,28,double(md.n_test)])&& ...
    ismember(b.class,{'double','single'}), ...
    'Prepared images must be 28x28xn numeric tensors with matching counts.');
% Test pixels cannot be a variable in the train file.
names=whos('-file',trainfile);
assert(~any(ismember({names.name},{'Y_test','test_labels'})), ...
    'The train MAT must not contain test images or test labels.');
end

function verify_manifest(file,trainfile,metadata,dims,settings,methods)
S=load(file,'cfg','metadata');
assert(all(isfield(S,{'cfg','metadata'}))&&isfield(S.metadata,'split_id')&& ...
    isequaln(S.metadata.split_id,metadata.split_id),'Saved study references a different data split.');
c=S.cfg;
assert(isequal(double(c.cases.dims(:).'),dims)&&c.cases.rank==settings.rank&& ...
    isequal(c.methods(:),methods(:))&&c.starts==settings.starts&&c.seed==settings.seed, ...
    'Saved rank, methods, starts or seeds differ; restore old settings or use a new study.');
assert(c.max_time==settings.max_time&&c.max_iters==settings.max_iters&& ...
    c.kkt_target==settings.kkt_tolerance&&c.inner_tolerance==settings.inner_tolerance&& ...
    c.inner_iters==settings.inner_iters&&c.xi==settings.xi&& ...
    logical(c.halpern_safeguard)==logical(settings.halpern_safeguard) && ...
    c.lbfgs_memory==settings.lbfgs_memory && c.cg_max_iters==settings.cg_max_iters && ...
    c.cg_tol==settings.cg_tol, ...
    'Saved solver budget/tolerance/settings differ; restore old settings.');
assert(isfield(c,'input_sha256')&&exist('rr2_file_sha256','file')==2&& ...
    strcmp(char(c.input_sha256),rr2_file_sha256(trainfile)), ...
    'The prepared training MAT differs from the solver input; do not mix results.');
end
