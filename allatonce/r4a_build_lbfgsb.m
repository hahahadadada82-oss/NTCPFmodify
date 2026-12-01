function [binary,build_info] = r4a_build_lbfgsb(source_root)
%R4A_BUILD_LBFGSB Compile separate state-preserving Halpern L-BFGS-B gateway.
% source_root is the SAME official L-BFGS-B-C root used for r4_build_lbfgsb.
% Keeps the official lbfgsb_wrapper and all external sources unchanged.
% Generated source and binary live in allatonce/generated, outside the old
% reviewer4 source-fingerprint directories.
if nargin~=1 || ~(ischar(source_root) || isstring(source_root))
    error('R4A:LBFGSBPath','Pass the installed L-BFGS-B-C source root.');
end
source_root=char(source_root);
here=fileparts(mfilename('fullpath'));
source_dir=fullfile(source_root,'src');
kernel_path=fullfile(source_dir,'lbfgsb.c');
if ~isfile(kernel_path) || ~isfile(fullfile(source_dir,'lbfgsb.h'))
    error('R4A:LBFGSBPath','Expected src/lbfgsb.c and src/lbfgsb.h beneath source_root.');
end
source=fileread(kernel_path);
normalized=strrep(source,sprintf('\r\n'),sprintf('\n'));
normalized=strrep(normalized,sprintf('\r'),sprintf('\n'));
normalized=[regexprep(normalized,'\s+$',''),sprintf('\n')];
source_sha=sha256_text(normalized);
% Markers verify the exact update locations, while the source digest is
% saved for reproduction. The shipped MATLAB/C checks verify identity and
% actual secant consistency on the user's installed/compiler combination.
patched=r4a_patch_lbfgsb(normalized);
generated=fullfile(here,'generated');
if ~isfolder(generated),mkdir(generated);end
patched_path=fullfile(generated,'r4a_lbfgsb_kernel.c');
write_text(patched_path,patched);
sources={'linesearch.c','subalgorithms.c','print.c','linpack.c','miniCBLAS.c','timer.c'};
source_files=cell(size(sources));
source_hashes=cell(size(sources));
for j=1:numel(sources)
    source_files{j}=fullfile(source_dir,sources{j});
    if ~isfile(source_files{j})
        error('R4A:LBFGSBPath','Missing upstream source: %s',source_files{j});
    end
    source_hashes{j}=sha256_text(fileread(source_files{j}));
end
clear r4a_lbfgsb_mex
compile_args={fullfile(here,'r4a_lbfgsb_mex.c'),patched_path, ...
    '-largeArrayDims','-UDEBUG',['-I',source_dir]};
if ~ispc,compile_args{end+1}='-lm';end
mex(compile_args{:},source_files{:},'-outdir',generated,'-output','r4a_lbfgsb_mex');
addpath(generated,'-begin');
binary=fullfile(generated,['r4a_lbfgsb_mex.',mexext]);
if exist('r4a_lbfgsb_mex','file')~=3
    error('R4A:LBFGSBBuild','MATLAB cannot resolve the generated MEX.');
end
build_info=struct('schema','r4a_lbfgsb_hook_v1', ...
    'upstream_reference_commit','164463486a20a5185dd087c2636b6b278a297e4b', ...
    'source_root',source_root,'kernel_source_sha256',source_sha, ...
    'patched_source_sha256',sha256_text(patched), ...
    'auxiliary_files',{sources},'auxiliary_sha256',{source_hashes}, ...
    'gateway_sha256',sha256_text(fileread(fullfile(here,'r4a_lbfgsb_mex.c'))), ...
    'matlab_release',version('-release'),'mex_extension',mexext, ...
    'native_new_x_policy','Unchanged branch; no restart.', ...
    'modified_new_x_policy',['Retain history; secants use actual accepted x/g; ' ...
    'skip nonpositive/numerically negligible curvature; disable native f-drop ' ...
    'stop for that transformed event; refresh projected gradient.']);
save(fullfile(generated,'r4a_lbfgsb_build.mat'),'build_info');
fprintf('Built continuous all-at-once L-BFGS-B hook: %s\n',binary);
fprintf('Upstream normalized kernel SHA256: %s\n',source_sha);
end

function write_text(path,text)
fid=fopen(path,'w');
if fid<0,error('R4A:Write','Cannot write %s.',path);end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',text);
end

function value=sha256_text(text)
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(uint8(unicode2native(text,'UTF-8')),'int8'));
bytes=typecast(digest.digest(),'uint8');
value=lower(reshape(dec2hex(bytes,2).',1,[]));
end
