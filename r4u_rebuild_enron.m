function output_file = r4u_rebuild_enron(csvfile,output_file,options)
%R4U_REBUILD_ENRON Explicit NEW reconstruction of a directed email count CP tensor.
%   r4u_rebuild_enron('emails.csv','enron_weekly_new.mat')
%   options.python_executable = 'python';   % installed Python >= 3.9 (stdlib only)
%   options.window_start = '';              % '' auto, or ISO UTC Monday date
%
% This is NOT a faithful reproduction of the undocumented original 200x200x196
% Enron preprocessing. Prefer the author's saved original tensor, if available.
% The raw CSV must contain exactly file,message columns (Kaggle-style RFC mail).
% The Python helper streams messages and outputs only anonymous integer counts
% and hashed-address metadata; no raw text or plaintext address is delivered.
% Output Y is a dense nonnegative double 200x200x196 tensor (weekly raw counts).
if nargin<3 || isempty(options), options=struct; end
assert(isstruct(options) && isscalar(options), 'Supply an options struct.');
assert(all(ismember(fieldnames(options),{'python_executable','window_start'})), ...
    'Unknown option; use python_executable and/or window_start.');
py='python'; explicit='';
if isfield(options,'python_executable') && ~isempty(options.python_executable)
    py=char(string(options.python_executable));
end
if isfield(options,'window_start') && ~isempty(options.window_start)
    explicit=char(string(options.window_start));
    assert(~isempty(regexp(explicit,'^\d{4}-\d{2}-\d{2}$','once')), ...
        'window_start must be an ISO Monday date YYYY-MM-DD (UTC).');
end
csvfile=char(string(csvfile)); output_file=char(string(output_file));
assert(isfile(csvfile),'Missing actual raw CSV: %s',csvfile);
assert(~isempty(regexp(output_file,'\.mat$','once')) && ~isfolder(output_file), ...
    'Supply an output MAT path.');
reject_pointer(csvfile);
schema='r4u_enron_weekly_v1'; expected_dims=[200 200 196];
[directory,~,~]=fileparts(output_file);
if isempty(directory), directory=pwd; end
if ~isfolder(directory), mkdir(directory); end

% On subsequent calls, require the same source and exact reconstruction
% options. Never silently repurpose an existing historical/other MAT file.
if isfile(output_file)
    vars=whos('-file',output_file);
    idx=find(strcmp({vars.name},'Y'),1);
    assert(~isempty(idx) && isequal(vars(idx).size,expected_dims) && ...
        strcmp(vars(idx).class,'double'),'Existing prepared Enron file has wrong tensor shape/type.');
    loaded=load(output_file,'metadata');
    assert(isfield(loaded,'metadata'),'Existing Enron output lacks provenance.');
    m=loaded.metadata;
    assert(isfield(m,'schema') && strcmp(m.schema,schema) && ...
        isfield(m,'source_csv_sha256') && isfield(m,'window_requested_start') && ...
        strcmp(m.window_requested_start,explicit) && ...
        strcmp(m.source_csv_sha256,sha256_file(csvfile)), ...
        'Existing prepared Enron file has different source/options; use another output MAT filename.');
    fprintf('Reusing verified NEW reconstructed Enron tensor: %s\n',output_file);
    return;
end

helper=fullfile(fileparts(mfilename('fullpath')),'r4u_enron_rebuild.py');
assert(isfile(helper),'Missing bundled Python helper: %s',helper);
scratch=tempname(directory);
mkdir(scratch);
cleanup=onCleanup(@()remove_dir(scratch)); %#ok<NASGU>
tripfile=fullfile(scratch,'triplets.csv');
metafile=fullfile(scratch,'metadata.json');
command=[shellarg(py) ' ' shellarg(helper) ' --csv ' shellarg(csvfile) ...
    ' --triplets ' shellarg(tripfile) ' --metadata ' shellarg(metafile)];
if ~isempty(explicit), command=[command ' --window-start ' shellarg(explicit)]; end %#ok<AGROW>
fprintf(['Preparing NEW Enron tensor (not the archived preprocessing). ' ...
    'The 1.4 GB CSV can take some time; no raw corpus text is included in outputs.\n']);
[status,log]=system(command,'-echo');
assert(status==0, ...
    ['Enron preprocessing failed (status %d). Check settings.python_executable and the ', ...
     'file,message CSV schema.\n%s'],status,log);
assert(isfile(tripfile) && isfile(metafile),'Python preprocessing outputs are missing.');
metadata=jsondecode(fileread(metafile));
assert(strcmp(metadata.schema,schema) && ...
    isequal(double(metadata.dims(:).'),expected_dims) && ...
    isfield(metadata,'source_csv_sha256') && ...
    numel(metadata.selection_hashes_sha256_in_index_order)==200 && ...
    metadata.triplets_nonzero_count>0 && ...
    ~metadata.is_historical_tensor_replication, ...
    'Python output metadata does not match the planned new tensor.');
T=readmatrix(tripfile,'NumHeaderLines',1);
assert(size(T,2)==4 && size(T,1)==metadata.triplets_nonzero_count && ...
    all(isfinite(T(:))) && all(T(:)==fix(T(:))) && ...
    all(T(:,1)>=1 & T(:,1)<=200) && all(T(:,2)>=1 & T(:,2)<=200) && ...
    all(T(:,3)>=1 & T(:,3)<=196) && all(T(:,4)>0), ...
    'Python triplets have invalid coordinates/counts.');
idx=sub2ind(expected_dims,T(:,1),T(:,2),T(:,3));
assert(numel(unique(idx))==numel(idx),'Aggregated triplets should be unique.');
assert(sum(T(:,4))==metadata.retained_directed_interactions, ...
    'Triplet sum does not match the recorded edge count.');
Y=zeros(expected_dims);
Y(idx)=T(:,4);
labels=[];
% Retain source digest and actual preprocessing in runner-readable metadata.
metadata.raw_csv_path=char(csvfile);
metadata.not_original_paper_preprocessing=true;
metadata.matlab_conversion='Dense double raw weekly directed counts; no normalization.';
temporary=fullfile(scratch,'prepared.mat');
save(temporary,'Y','labels','metadata','-v7.3');
assert(~isfile(output_file) && ~isfolder(output_file), ...
    'Prepared output already exists; refusing to overwrite.');
[ok,msg]=movefile(temporary,output_file);
assert(ok,'Could not finalize prepared MAT: %s',msg);
fprintf('Saved NEW Enron tensor %s; UTC window starts %s, ends before %s.\n', ...
    output_file,metadata.window_start_utc,metadata.window_end_exclusive_utc);
end

function reject_pointer(path)
fid=fopen(path,'rb');
assert(fid>=0,'Cannot open source file: %s',path);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
head=char(fread(fid,128,'*uint8').');
prefix='version https://git-lfs.github.com/spec/v1';
assert(~strncmp(head,prefix,length(prefix)),['Source is a Git LFS pointer, not actual data. ' ...
    'Retrieve the complete emails.csv from Git LFS or your original local data.']);
end

function digest=sha256_file(path)
fid=fopen(path,'rb');
assert(fid>=0,'Cannot hash CSV: %s',path);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while true
    block=fread(fid,8*1024^2,'*uint8');
    if isempty(block), break; end
    md.update(typecast(block,'int8'));
end
raw=typecast(md.digest(),'uint8');
digest=lower(reshape(dec2hex(raw,2).',1,[]));
end

function q=shellarg(s)
% Local shell quoting, including space-containing Windows paths.
s=char(s);
assert(isrow(s) && ~isempty(s) && ~any(ismember(s,[char(0) char(10) char(13)])), ...
    'Invalid executable or filename.');
if ispc
    assert(~any(ismember(s,[char(34) '%' '!' '&' '|' '<' '>' '^'])), ...
        'Use a Windows path without shell metacharacters.');
    q=[char(34) s char(34)];
else
    sq=char(39); dq=char(34);
    q=[sq strrep(s,sq,[sq dq sq dq sq]) sq];
end
end

function remove_dir(path)
if isfolder(path), rmdir(path,'s'); end
end
