function output_file = r4u_prepare_real_data(data_root,dataset_name,output_file,options)
%R4U_PREPARE_REAL_DATA Prepare real-data inputs without changing the CP task.
% data_root: extracted dataset directory (contains coil20 and high_dim_image.mat).
% dataset_name: neuronal (or neuron), enron, coil20 (or coil-20).
% output_file: new prepared MAT path. A verified identical prepared file is reused.
% options.neuron_variable: exact variable name, or '' to select a unique
%   three-dimensional numeric/tensor variable in high_dim_image.mat.
% options.enron_prepared_file: author-provided original 200x200x196 MAT tensor.
% options.enron_variable: exact variable name, or '' for unique selection.
% options.allow_large_dense: explicit true for full-size neuronal data.
%
% Output protocol: numeric double Y, metadata, and (COIL only) labels.
% No Tucker compression, resizing, clipping, invented Enron preprocessing,
% source modifications, or ground-truth factors. COIL preserves the original
% filename ordering and global maximum-pixel normalization.
if nargin<4 || isempty(options), options=struct; end
assert(isstruct(options) && isscalar(options),'options must be a scalar struct.');
data_root=char(string(data_root));
output_file=char(string(output_file));
name=lower(strtrim(char(string(dataset_name))));
if strcmp(name,'neuron'), name='neuronal'; end
if strcmp(name,'coil-20'), name='coil20'; end
assert(ismember(name,{'neuronal','enron','coil20'}), ...
    'Unknown real dataset "%s". Use neuronal, enron or coil20.',name);
assert(~isempty(output_file) && ~isfolder(output_file), ...
    'Specify a prepared MAT filename, not a directory.');
assert(~isempty(regexp(output_file,'\.mat$','once')), ...
    'The prepared-data output must have a .mat extension.');

switch name
    case 'neuronal'
        expected_dims=[1200,1600,283];
        source=fullfile(data_root,'high_dim_image.mat');
        require_source(source);
        allowed=get_option(options,'allow_large_dense',false);
        assert(islogical(allowed) && isscalar(allowed) && allowed, ...
            ['Direct neuronal CP needs substantial RAM: the original tensor alone ' ...
            'has about 4.05 GiB in double precision, before dense matricizations ' ...
            'and solver workspaces. Set options.allow_large_dense=true explicitly ' ...
            'after checking available memory. No Tucker compression will be applied.']);
        chosen=choose_variable(source,get_option(options,'neuron_variable',''));
        assert_mat_header(source,chosen,expected_dims);
        metadata=base_metadata(name,expected_dims,canonical(source), ...
                               file_sha256(source),chosen);
        metadata.preprocessing=['Original neuronal image tensor converted to ' ...
            'dense double; no Tucker compression, rescaling, or resizing.'];
        metadata.objective_space='Original 1200x1600x283 neuronal image tensor';
        assert_not_source(output_file,source);
        if verify_existing(output_file,metadata,[]), return; end
        Y=read_tensor(source,chosen,expected_dims);
        labels=[];

    case 'enron'
        expected_dims=[200,200,196];
        source=char(string(get_option(options,'enron_prepared_file','')));
        if isempty(source)
            raw=fullfile(data_root,'emails.csv');
            if isfile(raw), reject_lfs_pointer(raw); end
            error('R4U:EnronPreprocessingMissing', ...
                ['Set options.enron_prepared_file to the author-provided original ' ...
                '200x200x196 Enron tensor MAT. The original 200-address selection, ' ...
                '196 time bins, email counting/deduplication and scaling are not ' ...
                'specified by the archived code. A CSV cannot reproduce these ' ...
                'choices automatically. No guessed tensor will be generated.']);
        end
        require_source(source);
        assert(~isempty(regexp(source,'\.mat$','once')), ...
            'enron_prepared_file must be a MAT containing the original tensor.');
        chosen=choose_variable(source,get_option(options,'enron_variable',''));
        assert_mat_header(source,chosen,expected_dims);
        metadata=base_metadata(name,expected_dims,canonical(source), ...
                               file_sha256(source),chosen);
        metadata.preprocessing=['Author-provided original 200x200x196 tensor, ' ...
            'converted to dense double without rescaling. Original email/address/' ...
            'time-bin preprocessing must be documented by the author.'];
        metadata.objective_space='Author-provided 200x200x196 Enron tensor';
        % Preserve available source preprocessing metadata, but do not invent it.
        w=whos('-file',source);
        idx=find(strcmp({w.name},'metadata'),1);
        if ~isempty(idx) && w(idx).bytes<=1024*1024
            supplied=load(source,'metadata');
            if isstruct(supplied.metadata) && isscalar(supplied.metadata)
                metadata.source_metadata=supplied.metadata;
                if isfield(supplied.metadata,'preprocessing') && ...
                        (ischar(supplied.metadata.preprocessing) || ...
                         (isstring(supplied.metadata.preprocessing) && isscalar(supplied.metadata.preprocessing)))
                    metadata.preprocessing=[metadata.preprocessing ' Source record: ' ...
                        char(supplied.metadata.preprocessing)];
                end
            end
        end
        assert_not_source(output_file,source);
        if verify_existing(output_file,metadata,[]), return; end
        Y=read_tensor(source,chosen,expected_dims);
        labels=[];

    case 'coil20'
        expected_dims=[128,128,1440];
        image_dir=fullfile(data_root,'coil20');
        assert(isfolder(image_dir),'Missing COIL-20 image directory: %s',image_dir);
        files=dir(fullfile(image_dir,'*.png'));
        assert(numel(files)==1440,'Expected 1440 actual COIL-20 PNGs in %s.',image_dir);
        [~,order]=sort({files.name}); files=files(order);
        names={files.name};
        labels=zeros(numel(files),1); views=zeros(numel(files),1);
        hashes=cell(1,numel(files));
        fprintf('Verifying %d COIL-20 filenames and source files...\n',numel(files));
        for i=1:numel(files)
            token=regexp(names{i},'^obj(\d+)__?(\d+)\.png$','tokens','once');
            assert(~isempty(token),'Unexpected COIL-20 filename: %s.',names{i});
            labels(i)=str2double(token{1});
            views(i)=str2double(token{2});
            assert(labels(i)>=1 && labels(i)<=20 && views(i)>=0 && views(i)<=71, ...
                'COIL-20 object/view index outside expected range: %s.',names{i});
            fname=fullfile(files(i).folder,names{i});
            reject_lfs_pointer(fname); hashes{i}=file_sha256(fname);
        end
        assert(isequal(unique(labels),(1:20)') && ...
            all(accumarray(labels,1,[20,1])==72) && ...
            numel(unique(sub2ind([20,72],labels,views+1)))==1440, ...
            'COIL-20 requires exactly 20 object labels, each with 72 unique views.');
        hash_lines=cellfun(@(n,h)[n '=' h],names,hashes,'UniformOutput',false);
        hash_text=strjoin(hash_lines,sprintf('\n'));
        metadata=base_metadata(name,expected_dims,canonical(image_dir), ...
                               text_sha256(hash_text),'PNG image slices');
        metadata.preprocessing=['Filename-sorted PNGs, grayscale, dense double, ' ...
            'divide by global maximum pixel, as in the archived COIL-20 script.'];
        metadata.objective_space='128x128x1440 maximum-pixel-normalized image tensor';
        metadata.image_names=names; metadata.image_sha256=hashes;
        metadata.view_indices=views;
        metadata.feature_protocol=['Transductive: all unlabeled images are ' ...
            'factorized first, then mode-3 feature rows are split for classification.'];
        if verify_existing(output_file,metadata,labels), return; end
        Y=zeros(expected_dims);
        for i=1:numel(files)
            value=imread(fullfile(files(i).folder,names{i}));
            if ndims(value)==3
                assert(size(value,3)==3,'Unexpected channel count in %s.',names{i});
                value=rgb2gray(value);
            end
            assert(isequal(size(value),expected_dims(1:2)), ...
                'Unexpected image dimensions in %s.',names{i});
            value=double(value);
            assert(all(isfinite(value(:))) && all(value(:)>=0), ...
                'Nonfinite or negative pixels in %s.',names{i});
            Y(:,:,i)=value;
        end
        maximum=max(Y(:));
        assert(isfinite(maximum) && maximum>0,'COIL-20 maximum intensity must be positive.');
        Y=Y./maximum;
        metadata.pixel_divisor=maximum;
end

% Save a new prepared file via a temporary path. Never overwrite a source or
% existing destination, even on a failed/incomplete save.
[directory,~,~]=fileparts(output_file);
if isempty(directory), directory=pwd; end
if ~isfolder(directory), mkdir(directory); end
assert(~isfile(output_file) && ~isfolder(output_file), ...
    'Prepared output already exists; choose another filename.');
temporary=[tempname(directory),'.mat'];
cleanup=onCleanup(@()remove_temp(temporary)); %#ok<NASGU>
if isempty(labels)
    save(temporary,'Y','metadata','-v7.3');
else
    save(temporary,'Y','labels','metadata','-v7.3');
end
assert(~isfile(output_file) && ~isfolder(output_file), ...
    'Prepared output appeared during generation; refusing to overwrite.');
[ok,msg]=movefile(temporary,output_file);
assert(ok,'Could not finalize prepared MAT: %s',msg);
fprintf('Saved prepared %s tensor %s to %s\n',name,mat2str(size(Y)),output_file);
end

function value=get_option(options,name,default)
if isfield(options,name), value=options.(name); else, value=default; end
end

function require_source(source)
assert(isfile(source),'Missing real dataset file: %s.',source);
reject_lfs_pointer(source);
end

function reject_lfs_pointer(source)
fid=fopen(source,'rb');
assert(fid>=0,'Cannot read real dataset file: %s.',source);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
head=char(fread(fid,128,'*uint8').');
prefix='version https://git-lfs.github.com/spec/v1';
if strncmp(head,prefix,length(prefix))
    error('R4U:LFSPointer', ...
        ['%s is a Git LFS pointer, not actual dataset bytes. From the cloned ' ...
        'NTCPFmodify repository run git lfs install and git lfs pull ' ...
        '--include="emails.csv,dataset/high_dim_image.mat", or supply the ' ...
        'original data file locally. Do not try to load this pointer.'],source);
end
end

function name=choose_variable(source,requested)
requested=strtrim(char(string(requested)));
w=whos('-file',source);
numeric_classes={'double','single','int8','uint8','int16','uint16', ...
    'int32','uint32','int64','uint64','logical'};
is_candidate=false(1,numel(w));
for i=1:numel(w)
    is_candidate(i)=(ismember(w(i).class,numeric_classes) && ...
        numel(w(i).size)==3 && all(w(i).size>0)) || ...
        ismember(w(i).class,{'tensor','sptensor'});
end
if isempty(requested)
    candidates=find(is_candidate);
    if numel(candidates)~=1
        fprintf('Variables available in %s:\n',source);
        disp(w);
        error('R4U:RealVariableAmbiguous', ...
            ['Expected one three-dimensional numeric/tensor variable; found %d. ' ...
            'Set options.neuron_variable or options.enron_variable explicitly.'],numel(candidates));
    end
    name=w(candidates).name;
else
    idx=find(strcmp({w.name},requested),1);
    assert(~isempty(idx),'Requested tensor variable %s was not found in %s.',requested,source);
    assert(is_candidate(idx), ...
        'Variable %s must be three-dimensional numeric data or a Tensor Toolbox tensor.',requested);
    name=requested;
end
end

function assert_mat_header(source,name,expected_dims)
w=whos('-file',source,name);
assert(numel(w)==1,'Missing variable %s in %s.',name,source);
% Tensor Toolbox objects may report only object dimensions in a MAT header;
% their actual mode sizes are checked after loading and before conversion.
if ~ismember(w.class,{'tensor','sptensor'})
    assert(isequal(w.size,expected_dims), ...
        'Variable %s has dimensions %s; expected %s. No reshaping is performed.', ...
        name,mat2str(w.size),mat2str(expected_dims));
end
end

function Y=read_tensor(source,name,expected_dims)
fprintf('Loading actual real tensor %s from %s ...\n',name,source);
loaded=load(source,name);
value=loaded.(name); clear loaded
assert(isequal(size(value),expected_dims), ...
    'Variable %s has dimensions %s; expected %s. No reshaping is performed.', ...
    name,mat2str(size(value)),mat2str(expected_dims));
if isa(value,'sptensor')
    value=full(value);
end
if isa(value,'tensor')
    value=double(value);
end
assert((isnumeric(value) || islogical(value)) && isreal(value) && ~issparse(value), ...
    'The selected tensor must yield a real dense numeric array.');
% Chunk validation limits temporary masks on the very large original images.
chunk=1048576;
for first=1:chunk:numel(value)
    part=value(first:min(first+chunk-1,numel(value)));
    assert(all(isfinite(part)) && all(part>=0), ...
        'The selected tensor contains nonfinite or negative values.');
end
clear part
Y=double(value);
assert(isequal(size(Y),expected_dims),'Unexpected dimensions after dense conversion.');
end

function metadata=base_metadata(name,dims,source,sha,variable)
metadata=struct('schema','r4u_real_prepared_v1','dataset_name',name, ...
    'dims',dims,'source_path',source,'source_sha256',sha, ...
    'source_variable',variable,'preprocessing','','objective_space','');
end

function reused=verify_existing(output_file,expected,labels)
reused=false;
if ~isfile(output_file), return; end
reject_lfs_pointer(output_file);
w=whos('-file',output_file);
idx=find(strcmp({w.name},'Y'),1);
assert(~isempty(idx) && strcmp(w(idx).class,'double') && ...
    isequal(w(idx).size,expected.dims), ...
    'Existing prepared file has wrong tensor header: %s. Use a new filename.',output_file);
S=load(output_file,'metadata');
assert(isfield(S,'metadata') && isstruct(S.metadata) && isscalar(S.metadata), ...
    'Existing prepared MAT lacks preparation metadata: %s.',output_file);
fields={'schema','dataset_name','dims','source_sha256','source_variable', ...
    'preprocessing','objective_space'};
for i=1:numel(fields)
    field=fields{i};
    assert(isfield(S.metadata,field) && isequal(S.metadata.(field),expected.(field)), ...
        'Existing prepared file differs in %s; choose a new output filename.',field);
end
if ~isempty(labels)
    T=load(output_file,'labels');
    assert(isfield(T,'labels') && isequal(T.labels(:),labels(:)), ...
        'Existing prepared file has inconsistent COIL-20 labels; choose a new filename.');
    assert(isfield(S.metadata,'pixel_divisor') && isfinite(S.metadata.pixel_divisor) && ...
        S.metadata.pixel_divisor>0,'Existing prepared COIL-20 metadata lacks pixel divisor.');
end
fprintf('Reusing compatible prepared file: %s\n',output_file);
reused=true;
end

function absolute=canonical(path)
[ok,details]=fileattrib(path);
assert(ok,'Cannot resolve real-data path: %s.',path);
absolute=details.Name;
end

function assert_not_source(output_file,source)
if isfile(output_file)
    assert(~strcmpi(canonical(output_file),canonical(source)), ...
        'Prepared output cannot replace its original source file.');
end
end

function sha=file_sha256(filename)
assert(usejava('jvm'),'MATLAB JVM is required for reproducible source fingerprints.');
fid=fopen(filename,'rb'); assert(fid>=0,'Cannot hash %s.',filename);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
digest=java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes=fread(fid,1024*1024,'*uint8');
    if isempty(bytes), break; end
    digest.update(typecast(bytes(:),'int8'));
end
raw=typecast(digest.digest(),'uint8');
sha=lower(reshape(dec2hex(raw,2).',1,[]));
end

function sha=text_sha256(value)
digest=java.security.MessageDigest.getInstance('SHA-256');
bytes=unicode2native(value,'UTF-8');
digest.update(typecast(bytes(:),'int8'));
sha=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2).',1,[]));
end

function remove_temp(filename)
if isfile(filename)
    delete(filename);
end
end
