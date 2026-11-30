function binary = r4_build_lbfgsb(source_root)
%R4_BUILD_LBFGSB Compile an existing official L-BFGS-B-C source checkout.
% Does not download dependencies, modify their source, or run large demos.
% First run "mex -setup C" if MATLAB has no configured C compiler.
% See README.md for the exact upstream checkout and pinned commit.
if nargin ~= 1 || ~ischar(source_root) || ~exist(source_root,'dir')
    error('R4:BuildPath','Pass the root of an official L-BFGS-B-C checkout.');
end
matlab_dir = fullfile(source_root,'Matlab');
source_dir = fullfile(source_root,'src');
wrapper = fullfile(matlab_dir,'lbfgsb_wrapper.c');
sources = {'lbfgsb.c','linesearch.c','subalgorithms.c','print.c', ...
    'linpack.c','miniCBLAS.c','timer.c'};
if ~exist(wrapper,'file') || ~exist(fullfile(source_dir,'lbfgsb.h'),'file')
    error('R4:BuildPath','Expected official Matlab/lbfgsb_wrapper.c and src/lbfgsb.h.');
end
for j = 1:numel(sources)
    sources{j} = fullfile(source_dir,sources{j});
    if ~exist(sources{j},'file'), error('R4:BuildPath','Missing source: %s',sources{j}); end
end
compile_args = {wrapper,'-largeArrayDims','-UDEBUG',['-I',source_dir]};
if ~ispc, compile_args{end+1} = '-lm'; end
% This is the upstream compile_mex.m command with absolute paths and an
% explicit output location. The numerical C implementation is unchanged.
mex(compile_args{:},sources{:},'-outdir',matlab_dir,'-output','lbfgsb_wrapper');
addpath(matlab_dir);
binary = fullfile(matlab_dir,['lbfgsb_wrapper.',mexext]);
if exist('lbfgsb_wrapper','file') ~= 3
    error('R4:BuildFailed','MATLAB does not resolve the newly built MEX.');
end
fprintf('Built official L-BFGS-B-C MEX: %s\n',binary);
end
