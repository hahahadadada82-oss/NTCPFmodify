function [trainfile,testfile] = r4u_prepare_mnist(data_root,prepared_root,settings)
%R4U_PREPARE_MNIST Fixed, inductive MNIST train/test preparation.
%   [trainfile,testfile] = r4u_prepare_mnist(data_root,prepared_root,settings)
%   Required input files: the four standard MNIST IDX files (gzip or raw).
%   settings.train_per_class = 1000;  % ten balanced training classes
%   settings.test_per_class  = [];    % []: all 10,000 official test images
%   settings.split_seed      = 1;
%   settings.auto_download   = true; % download absent gzip files only
%   Uses the official train/test boundary. No test pixels enter the
%   training tensor. All images are converted to double in [0,1], without
%   centering, resizing, shuffling between splits or learned preprocessing.
%   Writes immutable mnist_train.mat (Y, labels, metadata) and
%   mnist_test.mat (Y_test, test_labels, metadata). A changed protocol
%   requires a new prepared_root. No solver or classifier is run here.
if nargin<3 || isempty(settings), settings=struct(); end
assert(isstruct(settings) && isscalar(settings),'Settings must be a scalar struct.');
defaults=struct('train_per_class',1000,'test_per_class',[], ...
    'split_seed',1,'auto_download',true);
for k=fieldnames(defaults).'
    if ~isfield(settings,k{1}), settings.(k{1})=defaults.(k{1}); end
end
validateattributes(settings.train_per_class,{'numeric'}, ...
    {'scalar','real','finite','integer','positive','<=',5421});
if ~isempty(settings.test_per_class)
    validateattributes(settings.test_per_class,{'numeric'}, ...
        {'scalar','real','finite','integer','positive','<=',892});
end
validateattributes(settings.split_seed,{'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative','<=',double(intmax('uint32'))});
assert((islogical(settings.auto_download)||isnumeric(settings.auto_download)) && ...
    isscalar(settings.auto_download) && isreal(settings.auto_download) && ...
    ismember(double(settings.auto_download),[0 1]),'auto_download must be true or false.');
settings.train_per_class=double(settings.train_per_class);
settings.test_per_class=double(settings.test_per_class);
settings.split_seed=double(settings.split_seed);
assert(usejava('jvm'),'MNIST file integrity checking requires a JVM-enabled MATLAB.');
data_root=char(data_root); prepared_root=char(prepared_root);
assert(~isempty(data_root)&&~isempty(prepared_root),'Specify both data_root and prepared_root.');
if ~isfolder(prepared_root), mkdir(prepared_root); end
trainfile=fullfile(prepared_root,'mnist_train.mat');
testfile=fullfile(prepared_root,'mnist_test.mat');
has_train=isfile(trainfile); has_test=isfile(testfile);
if has_train || has_test
    assert(has_train&&has_test, 'R4U:MNISTIncompletePair', ...
        'Only one prepared MNIST file exists; restore the complete pair or select a new prepared_root.');
    validate_prepared(trainfile,testfile,settings);
    fprintf('[MNIST] Reusing immutable train/test pair at %s.\n',prepared_root);
    return;
end

% Standard mirror and checksums used by torchvision MNIST.
% https://github.com/pytorch/vision/blob/main/torchvision/datasets/mnist.py
names={'train-images-idx3-ubyte','train-labels-idx1-ubyte', ...
       't10k-images-idx3-ubyte','t10k-labels-idx1-ubyte'};
md5={'f68b3c2dcbeaaa9fbdd348bbdeb94873', ...
     'd53e105ee54ea40749a09fcbcd1e9432', ...
     '9fb629c4189551a2d022fa330f9573f3', ...
     'ec29112dd5afa0611ce80d1b7f02629c'};
mirrors={'https://ossci-datasets.s3.amazonaws.com/mnist/', ...
         'https://storage.googleapis.com/cvdf-datasets/mnist/'};
% Temporary extraction and prepared files go to a separate directory.
stage=tempname(prepared_root); mkdir(stage);
stageguard=onCleanup(@()cleanup_stage(stage)); %#ok<NASGU>
sources=cell(4,1); rawfiles=cell(4,1);
source_sha256=cell(4,1); verification=cell(4,1);
for i=1:4
    [rawfiles{i},sources{i},verification{i}]=locate_idx( ...
        data_root,names{i},md5{i},mirrors,stage,settings.auto_download);
    source_sha256{i}=hash_file(rawfiles{i},'SHA-256');
end
train_counts=[5923 6742 5958 6131 5842 5421 5918 6265 5851 5949].';
test_counts=[980 1135 1032 1010 982 892 958 1028 974 1009].';
train_labels=read_idx_labels(rawfiles{2},60000,train_counts);
official_test_labels=read_idx_labels(rawfiles{4},10000,test_counts);
% Local deterministic RNG streams. Selection within classes is uniform
% without replacement. Sorting preserves original IDX order.
saved_rng=rng; rngguard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(settings.split_seed,'twister');
train_indices=stratified_indices(train_labels,settings.train_per_class);
if isempty(settings.test_per_class)
    test_indices=(1:10000).';
else
    rng(mod(settings.split_seed+104729,2^32),'twister');
    test_indices=stratified_indices(official_test_labels,settings.test_per_class);
end
labels=double(train_labels(train_indices));
test_labels=double(official_test_labels(test_indices));
% Keep the two data streams strictly separate.
raw_train=read_idx_images(rawfiles{1},60000,train_indices);
Y=double(raw_train)./255;
raw_test=read_idx_images(rawfiles{3},10000,test_indices);
Y_test=double(raw_test)./255;
assert(isequal(size(Y),[28,28,numel(labels)]),'Training axis order differs.');
assert(isequal(size(Y_test),[28,28,numel(test_labels)]),'Test axis order differs.');
metadata=struct();
metadata.dataset_name='mnist';
metadata.prepared_schema='mnist_inductive_v1';
metadata.preprocessing=['Official IDX row-major grayscale pixels reshaped as ', ...
    'height x width x sample; fixed double(pixel)/255. ', ...
    'Balanced training-only stratified subset; held-out official test split.'];
metadata.objective_space='Nonnegative MNIST training tensor, uncentered pixel intensities in [0,1]';
metadata.split_seed=settings.split_seed;
metadata.train_per_class=settings.train_per_class;
metadata.test_per_class=settings.test_per_class;
metadata.train_indices=train_indices;
metadata.test_indices=test_indices;
metadata.n_train=numel(train_indices);
metadata.n_test=numel(test_indices);
metadata.train_class_counts=accumarray(labels+1,1,[10 1]);
metadata.test_class_counts=accumarray(test_labels+1,1,[10 1]);
metadata.official_train_count=60000;
metadata.official_test_count=10000;
metadata.source_names=names(:);
metadata.source_files=sources;
metadata.source_sha256=source_sha256;
metadata.source_verification=verification;
metadata.train_images_sha256=hash_bytes(raw_train);
metadata.train_labels_sha256=hash_bytes(uint8(labels));
metadata.test_images_sha256=hash_bytes(raw_test);
metadata.test_labels_sha256=hash_bytes(uint8(test_labels));
metadata.split_id=make_split_id(metadata);
clear raw_train raw_test;
% Save both files before publishing either of them.
tmptrain=fullfile(stage,'prepared_train.mat');
tmptest=fullfile(stage,'prepared_test.mat');
metadata.role='train';
save(tmptrain,'Y','labels','metadata','-v7.3');
clear Y;
metadata.role='test';
save(tmptest,'Y_test','test_labels','metadata','-v7.3');
clear Y_test;
assert(~isfile(trainfile) && ~isfile(testfile), ...
    'Prepared output appeared during creation; select a fresh prepared_root.');
moved_train=false;
moved_test=false;
try
    [ok,msg]=movefile(tmptrain,trainfile);
    assert(ok,'Cannot publish training MAT: %s',msg);
    moved_train=true;
    [ok,msg]=movefile(tmptest,testfile);
    assert(ok,'Cannot publish test MAT: %s',msg);
    moved_test=true;
    validate_prepared(trainfile,testfile,settings);
catch ME
    if moved_train && isfile(trainfile), delete(trainfile); end
    if moved_test && isfile(testfile), delete(testfile); end
    rethrow(ME);
end
fprintf('[MNIST] Prepared training-only tensor: [28 28 %d], %s.\n',metadata.n_train,trainfile);
fprintf('[MNIST] Prepared held-out test tensor: [28 28 %d], %s.\n',metadata.n_test,testfile);
fprintf('[MNIST] Split ID: %s. No test images enter the CP training problem.\n',metadata.split_id);
end

function idx=stratified_indices(labels,n)
idx=zeros(10*n,1);
for digit=0:9
    available=find(labels==digit);
    assert(numel(available)>=n,'Not enough samples for digit %d.',digit);
    p=randperm(numel(available),n);
    idx(digit*n+(1:n))=available(p);
end
idx=sort(idx);
end

function [raw,source,verification]=locate_idx(root,name,expected_md5,mirrors,stage,auto)
dirs={root,fullfile(root,'raw'),fullfile(root,'MNIST','raw'), ...
    fullfile(root,'mnist'),fullfile(root,'mnist','raw')};
aliases={name,strrep(name,'-idx','.idx')};
source='';
% Prefer an existing, verified compressed file to an existing raw file.
for d=1:numel(dirs)
    for a=1:numel(aliases)
        file=fullfile(dirs{d},[aliases{a},'.gz']);
        if isfile(file)
            digest=hash_file(file,'MD5');
            if strcmp(digest,expected_md5)
                source=file;
                break;
            else
                warning('R4U:MNISTArchiveHash','Ignoring noncanonical gzip archive %s (MD5 mismatch). Supply standard gzip or uncompressed IDX.',file);
            end
        end
    end
    if ~isempty(source), break; end
end
if isempty(source)
    for d=1:numel(dirs)
        for a=1:numel(aliases)
            file=fullfile(dirs{d},aliases{a});
            if isfile(file)
                raw=file; source=file;
                verification='local raw IDX; header, exact length, label class counts and SHA-256 recorded';
                return;
            end
        end
    end
end
if isempty(source)
    assert(auto,'R4U:MNISTMissing','Missing %s(.gz) under %s; supply official IDX files or set auto_download=true.',name,root);
    if ~isfolder(root), mkdir(root); end
    destination=fullfile(root,[name,'.gz']);
    % Never overwrite a noncanonical existing archive.
    assert(~isfile(destination),'R4U:MNISTArchiveExists', ...
        'Noncanonical archive already exists: %s. Move or replace it manually.',destination);
    last_error='';
    for i=1:numel(mirrors)
        temp=[tempname(stage),'.gz'];
        url=[mirrors{i},name,'.gz'];
        try
            fprintf('[MNIST] Downloading %s\n',url);
            websave(temp,url,weboptions('Timeout',180));
            assert(strcmp(hash_file(temp,'MD5'),expected_md5),'Archive MD5 differs from standard MNIST.');
            assert(~isfile(destination),'Destination exists; will not overwrite it.');
            [ok,msg]=movefile(temp,destination);
            assert(ok,'Cannot save downloaded archive: %s',msg);
            source=destination;
            break;
        catch ME
            last_error=ME.message;
            if isfile(temp), delete(temp); end
            warning('R4U:MNISTDownload','Download failed for %s: %s',url,ME.message);
        end
    end
    assert(~isempty(source),'R4U:MNISTDownloadFailed', ...
        'All mirrors failed for %s. Download standard MNIST IDX files manually into %s. Last error: %s',name,root,last_error);
end
% Gzip unpacking goes to an isolated temporary directory; original files
% are never overwritten or deleted.
unzipdir=fullfile(stage,name); mkdir(unzipdir);
written=gunzip(source,unzipdir);
assert(iscell(written)&&numel(written)==1,'Expected exactly one decompressed IDX file.');
raw=written{1};
assert(isfile(raw),'Decompressed IDX file is missing: %s',raw);
verification='standard gzip MD5 verified; uncompressed IDX SHA-256 recorded';
end

function labels=read_idx_labels(file,n,expected_counts)
fid=fopen(file,'rb','ieee-be'); assert(fid>=0,'Cannot read %s.',file);
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
header=fread(fid,2,'uint32=>double');
assert(isequal(header,[2049;n]),'Invalid label IDX header: %s.',file);
labels=fread(fid,n,'*uint8');
assert(numel(labels)==n&&isempty(fread(fid,1,'*uint8')),'Invalid label IDX length: %s.',file);
assert(all(labels<=9)&&isequal(accumarray(double(labels)+1,1,[10 1]),expected_counts), ...
    'MNIST official label class counts do not match: %s.',file);
end

function X=read_idx_images(file,n,idx)
fid=fopen(file,'rb','ieee-be'); assert(fid>=0,'Cannot read %s.',file);
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
header=fread(fid,4,'uint32=>double');
assert(isequal(header,[2051;n;28;28]),'Invalid image IDX header: %s.',file);
% IDX stores consecutive rows, then successive images. MATLAB is column
% major; swap row/column indices after the reshape so orientation is exact.
bytes=fread(fid,[28*28,n],'*uint8');
assert(isequal(size(bytes),[784,n]) && isempty(fread(fid,1,'*uint8')), ...
    'Invalid image IDX length: %s.',file);
X=permute(reshape(bytes(:,idx),[28,28,numel(idx)]),[2,1,3]);
end

function sid=make_split_id(m)
% Computed only from stable source identities, exact selected indices,
% unmodified protocol values, and a named schema, not mutable paths/time.
basis=struct();
basis.schema=m.prepared_schema;
basis.source_sha256=m.source_sha256;
basis.train_per_class=m.train_per_class;
basis.test_per_class=m.test_per_class;
basis.split_seed=m.split_seed;
basis.train_indices=m.train_indices;
basis.test_indices=m.test_indices;
sid=hash_bytes(unicode2native(jsonencode(basis),'UTF-8'));
end

function validate_prepared(trainfile,testfile,settings)
T=load(trainfile,'metadata','Y','labels');
V=load(testfile,'metadata','Y_test','test_labels');
required={'dataset_name','prepared_schema','preprocessing','objective_space','role', ...
    'split_seed','train_per_class','test_per_class','train_indices','test_indices', ...
    'n_train','n_test','train_class_counts','test_class_counts','official_train_count', ...
    'official_test_count','source_names','source_sha256','train_images_sha256', ...
    'train_labels_sha256','test_images_sha256','test_labels_sha256','split_id'};
assert(all(isfield(T,{'metadata','Y','labels'})) && all(isfield(V,{'metadata','Y_test','test_labels'})), ...
    'MNIST prepared file schemas differ; choose a new prepared_root.');
a=T.metadata; b=V.metadata;
assert(isstruct(a)&&isscalar(a)&&isstruct(b)&&isscalar(b)&& ...
    all(isfield(a,required))&&all(isfield(b,required)),'Missing prepared MNIST metadata.');
assert(strcmp(a.role,'train')&&strcmp(b.role,'test')&& ...
    isequaln(rmfield(a,'role'),rmfield(b,'role')), ...
    'MNIST train/test metadata are not from the same immutable split.');
assert(strcmp(a.dataset_name,'mnist')&&strcmp(a.prepared_schema,'mnist_inductive_v1')&& ...
    strcmp(a.split_id,make_split_id(a)), 'Prepared MNIST source/split identity is invalid.');
assert(isequal(a.split_seed,settings.split_seed)&& ...
    isequal(a.train_per_class,settings.train_per_class)&& ...
    isequal(a.test_per_class,settings.test_per_class), ...
    'R4U:MNISTProtocolChanged','Existing prepared MNIST split differs. Use a new prepared_root.');
assert(a.n_train==10*settings.train_per_class,'Invalid prepared training sample count.');
assert(a.official_train_count==60000&&a.official_test_count==10000,'Invalid official MNIST bank counts.');
if isempty(settings.test_per_class)
    assert(a.n_test==10000&&isequal(a.test_indices,(1:10000).'), ...
        'Prepared full-test split is incomplete.');
else
    assert(a.n_test==10*settings.test_per_class,'Invalid prepared test sample count.');
end
validate_indices(a.train_indices,a.n_train,60000);
validate_indices(a.test_indices,a.n_test,10000);
validate_payload(T.Y,T.labels,a.n_train,a.train_class_counts,a.train_images_sha256,a.train_labels_sha256);
validate_payload(V.Y_test,V.test_labels,a.n_test,a.test_class_counts,a.test_images_sha256,a.test_labels_sha256);
assert(all(a.train_class_counts==settings.train_per_class), ...
    'Prepared training classes are not balanced.');
if isempty(settings.test_per_class)
    assert(isequal(a.test_class_counts,[980 1135 1032 1010 982 892 958 1028 974 1009].'), ...
        'Prepared test data do not retain official test class counts.');
else
    assert(all(a.test_class_counts==settings.test_per_class),'Prepared test classes are not balanced.');
end
end

function validate_indices(idx,n,upper)
assert(isa(idx,'double')&&isequal(size(idx),[n,1])&& ...
    all(isfinite(idx))&&all(idx==floor(idx))&&all(idx>=1&idx<=upper)&& ...
    all(diff(idx)>0),'Invalid or duplicate prepared IDX sample indices.');
end

function validate_payload(X,y,n,counts,image_sha,label_sha)
assert(isa(X,'double')&&isreal(X)&&~issparse(X)&& ...
    isequal(size(X),[28,28,n])&&all(isfinite(X(:)))&& ...
    all(X(:)>=0&X(:)<=1),'Invalid dense nonnegative prepared MNIST tensor.');
assert(isa(y,'double')&&isequal(size(y),[n,1])&& ...
    all(isfinite(y))&&all(y==floor(y))&&all(y>=0&y<=9)&& ...
    isequal(accumarray(y+1,1,[10 1]),counts),'Invalid prepared digit labels.');
raw=uint8(round(255.*X));
assert(all(X(:)==double(raw(:))./255)&&strcmp(hash_bytes(raw),image_sha)&& ...
    strcmp(hash_bytes(uint8(y)),label_sha),'Prepared MNIST payload changed.');
end

function sig=hash_file(file,algorithm)
fid=fopen(file,'rb'); assert(fid>=0,'Cannot hash %s.',file);
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
digest=java.security.MessageDigest.getInstance(algorithm);
while true
    bytes=fread(fid,1024*1024,'*uint8');
    if isempty(bytes),break;end
    digest.update(typecast(bytes(:),'int8'));
end
sig=hex_digest(digest);
end

function sig=hash_bytes(bytes)
digest=java.security.MessageDigest.getInstance('SHA-256');
bytes=uint8(bytes(:));
block=1024*1024;
for a=1:block:numel(bytes)
    b=min(a+block-1,numel(bytes));
    digest.update(typecast(bytes(a:b),'int8'));
end
sig=hex_digest(digest);
end

function sig=hex_digest(digest)
raw=typecast(digest.digest(),'uint8');
sig=lower(reshape(dec2hex(raw,2).',1,[]));
end

function cleanup_stage(dir)
if isfolder(dir), rmdir(dir,'s'); end
end
