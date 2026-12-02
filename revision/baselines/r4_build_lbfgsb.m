function [binary,build_info] = r4_build_lbfgsb(source_root)
%R4_BUILD_LBFGSB Compile the original kernel with initialized work storage.
% Uses a temporary wrapper copy with wa allocated by mxCalloc. The upstream
% wrapper file and all numerical C sources remain unchanged. A build record
% lets requirements distinguish this binary from older malloc-based builds.
% First run "mex -setup C" if MATLAB has no configured C compiler.
% See README.md for the exact upstream checkout and pinned commit.
if nargin ~= 1 || ~ischar(source_root) || ~exist(source_root,'dir')
    error('R4:BuildPath','Pass the root of an official L-BFGS-B-C checkout.');
end
matlab_dir = fullfile(source_root,'Matlab');
source_dir = fullfile(source_root,'src');
wrapper = fullfile(matlab_dir,'lbfgsb_wrapper.c');
source_names = {'lbfgsb.c','linesearch.c','subalgorithms.c','print.c', ...
    'linpack.c','miniCBLAS.c','timer.c'};
if ~exist(wrapper,'file') || ~exist(fullfile(source_dir,'lbfgsb.h'),'file')
    error('R4:BuildPath','Expected official Matlab/lbfgsb_wrapper.c and src/lbfgsb.h.');
end
sources=cell(size(source_names));
for j = 1:numel(source_names)
    sources{j} = fullfile(source_dir,source_names{j});
    if ~exist(sources{j},'file'), error('R4:BuildPath','Missing source: %s',sources{j}); end
end
patched=r4_patch_lbfgsb_wrapper(fileread(wrapper));
temporary=tempname;
mkdir(temporary);
temporary_guard=onCleanup(@()remove_temporary(temporary)); %#ok<NASGU>
patched_wrapper=fullfile(temporary,'r4_lbfgsb_wrapper_zero_workspace.c');
write_text(patched_wrapper,patched);
compile_args = {patched_wrapper,'-largeArrayDims','-UDEBUG',['-I',source_dir]};
if ~ispc, compile_args{end+1} = '-lm'; end
% Match the hook's initialized workspace without changing numerical updates.
clear lbfgsb_wrapper
mex(compile_args{:},sources{:},'-outdir',matlab_dir,'-output','lbfgsb_wrapper');
addpath(matlab_dir,'-begin');
rehash;
binary = fullfile(matlab_dir,['lbfgsb_wrapper.',mexext]);
if exist(binary,'file') ~= 3 || exist('lbfgsb_wrapper','file') ~= 3
    error('R4:BuildFailed','MATLAB does not resolve the newly built MEX.');
end
source_files=[cellfun(@(x)['src/',x],source_names,'UniformOutput',false),{'src/lbfgsb.h'}];
source_hashes=cell(size(source_files));
for j=1:numel(source_files)
    source_hashes{j}=file_hash(fullfile(source_root,strrep(source_files{j},'/',filesep)));
end
here=fileparts(mfilename('fullpath'));
selected=mex.getCompilerConfigurations('C','Selected');
compiler_name=''; compiler_version='';
if ~isempty(selected)
    compiler_name=selected(1).Name;
    if isprop(selected(1),'Version'), compiler_version=selected(1).Version; end
end
build_info=struct('schema','r4_lbfgsb_zero_workspace_v1', ...
    'workspace_policy','zero_initialized_wa', ...
    'source_root',char(java.io.File(source_root).getCanonicalPath()), ...
    'upstream_wrapper_sha256',file_hash(wrapper), ...
    'patched_wrapper_sha256',text_hash(patched), ...
    'source_files',{source_files},'source_sha256',{source_hashes}, ...
    'builder_sha256',file_hash(fullfile(here,'r4_build_lbfgsb.m')), ...
    'patcher_sha256',file_hash(fullfile(here,'r4_patch_lbfgsb_wrapper.m')), ...
    'binary_sha256',file_hash(binary), ...
    'matlab_release',version('-release'),'mex_extension',mexext, ...
    'compiler_name',compiler_name,'compiler_version',compiler_version, ...
    'wrapper_policy','Temporary copy only; installed upstream sources unchanged.');
save(fullfile(matlab_dir,'r4_lbfgsb_build.mat'),'build_info');
fprintf('Built original L-BFGS-B-C MEX with initialized workspace: %s\n',binary);
end

function write_text(path,text)
fid=fopen(path,'w');
if fid<0, error('R4:BuildWrite','Cannot write temporary wrapper: %s',path); end
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',text);
end

function remove_temporary(path)
if isfolder(path), rmdir(path,'s'); end
end

function value=file_hash(path)
fid=fopen(path,'rb');
if fid<0, error('R4:BuildRead','Cannot read build input: %s',path); end
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
bytes=fread(fid,Inf,'*uint8');
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(bytes(:),'int8'));
raw=typecast(digest.digest(),'uint8');
value=lower(reshape(dec2hex(raw,2).',1,[]));
end

function value=text_hash(text)
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(uint8(unicode2native(text,'UTF-8')),'int8'));
raw=typecast(digest.digest(),'uint8');
value=lower(reshape(dec2hex(raw,2).',1,[]));
end
