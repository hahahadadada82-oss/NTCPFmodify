function [outdir,cfg] = run_allatonce_c020(previous_run,new_dir)
%RUN_ALLATONCE_C020 Compare the same methods at target cosine 0.2.
% Preferred: preserve the completed experiment's settings from its manifest:
%   [outdir02,cfg02] = run_allatonce_c020(previous_output_directory);
% A scalar configuration struct is also accepted:
%   [outdir02,cfg02] = run_allatonce_c020(cfg);
% With no input, use the default 200^3, rank-5 pilot: 1 tensor x 3 starts,
% 38 methods, 60 seconds/1000 iterations per run, common KKT target 1e-6.
% The no-input default uses pairwise cosine; supplied configurations retain
% their own definition. An old configuration without a mode means mean cosine.
% An optional second input specifies a new, nonexistent output directory.
%
% The old instance files are NOT reused: their collinearity is different.
% All other computational settings are preserved. Within each new paired
% instance/start, all methods still receive exactly the same initial point.
% This root launcher is outside the computational source-signature folders.

root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'revision'),'-begin');
addpath(fullfile(root,'allatonce'),'-begin');
r4a_setup();

if nargin<1 || isempty(previous_run)
    cfg=r4a_class1_config('pilot');
    origin='default pilot';
elseif isstruct(previous_run) && isscalar(previous_run)
    cfg=previous_run;
    origin='supplied configuration';
else
    previous_run=directory_argument(previous_run,'previous_run');
    manifest=fullfile(previous_run,'manifest.mat');
    assert(isfile(manifest),'R4A:C020Manifest', ...
        'The previous experiment directory must contain manifest.mat: %s',previous_run);
    saved=load(manifest,'cfg');
    assert(isfield(saved,'cfg') && isstruct(saved.cfg) && isscalar(saved.cfg), ...
        'R4A:C020Manifest','The manifest must contain one cfg struct.');
    cfg=saved.cfg;
    origin=previous_run;
end

assert(isfield(cfg,'cases') && isstruct(cfg.cases) && isscalar(cfg.cases) && ...
    all(isfield(cfg.cases,{'id','kind','dims','rank'})) && ...
    isequal(cfg.cases.id,1) && strcmpi(cfg.cases.kind,'dense'), ...
    'R4A:C020Case','Supply a configuration for one dense Class 1 case.');
assert(numel(cfg.cases.dims)==3 && ...
    all(isfield(cfg,{'datasets','starts','methods','max_time','max_iters', ...
    'stop_tolerance','kkt_target'})), ...
    'R4A:C020Configuration','Use a complete r4a_class1_config or saved Class 1 configuration.');
assert(cfg.stop_tolerance>0 && cfg.kkt_target==cfg.stop_tolerance, ...
    'R4A:C020KKT','The shared online and profile KKT targets must agree.');
assert(cfg.cases.rank>1,'R4A:C020Case','A collinearity experiment requires rank greater than one.');

mode=r4_collinearity_mode(cfg.cases);
cfg.cases.collinearity_mode=mode;
cfg.cases.collinearity=0.2;
cfg.cases.name=['class_01_',mode,'_c020'];
cfg.experiment=['whole_variable_halpern_class1_',mode,'_c020_v1'];
cfg.suite=sprintf('allatonce_class1_%s_c020_%dx%d',mode,cfg.datasets,cfg.starts);
cfg.source_class_dir='';

if nargin<2 || isempty(new_dir)
    prefix=fullfile(root,'allatonce','results', ...
        [cfg.suite,'_',datestr(now,'yyyymmdd_HHMMSS')]);
    new_dir=prefix;
    collision=0;
    while exist(new_dir,'file')~=0
        collision=collision+1;
        new_dir=sprintf('%s_%02d',prefix,collision);
    end
else
    new_dir=directory_argument(new_dir,'new_dir');
end
assert(exist(new_dir,'file')==0,'R4A:C020Output', ...
    'Use a new, nonexistent output directory: %s',new_dir);
cfg.output_dir=new_dir;

if ischar(cfg.methods), method_count=1; else, method_count=numel(cfg.methods); end
fprintf('Collinearity 0.2 experiment; settings inherited from %s\n',origin);
fprintf('Dimensions [%d %d %d], rank %d, target %s column cosine %.6g.\n', ...
    cfg.cases.dims,cfg.cases.rank,mode,cfg.cases.collinearity);
fprintf('%d instances x %d starts x %d methods; max_time=%g s, max_iters=%d, common KKT=%g.\n', ...
    cfg.datasets,cfg.starts,method_count,cfg.max_time,cfg.max_iters,cfg.stop_tolerance);
fprintf('New output directory: %s\n',cfg.output_dir);
outdir=r4a_run_class1(cfg);

% Load only the small metadata, rather than loading the dense tensor again.
first=load(fullfile(outdir,'instances','c01_d001.mat'),'generation');
assert(isfield(first,'generation') && isfield(first.generation,'collinearity') && ...
    isequal(size(first.generation.collinearity),[3,3]), ...
    'R4A:C020Generation','The first instance lacks its cosine diagnostics.');
cosines=first.generation.collinearity;
if strcmp(mode,'pairwise')
    error_per_mode=max(abs(cosines(:,2:3)-0.2),[],2);
    assert(all(error_per_mode<1e-10),'R4A:C020Generation', ...
        'A generated factor column pair misses the requested 0.2 cosine.');
else
    assert(all(abs(cosines(:,1)-0.2)<1e-3),'R4A:C020Generation', ...
        'Generated factor mean cosines differ from the requested 0.2 target.');
end
fprintf('First instance: each mode''s actual pairwise-column cosine statistics.\n');
disp(array2table(cosines,'VariableNames',{'MeanCosine','MinCosine','MaxCosine'}, ...
    'RowNames',{'Mode1','Mode2','Mode3'}));
end

function value=directory_argument(value,name)
valid=(ischar(value) && isrow(value)) || (isstring(value) && isscalar(value));
assert(valid,'R4A:C020Input','%s must be a directory path or an accepted configuration input.',name);
value=char(value);
assert(~isempty(value),'R4A:C020Input','%s must not be empty.',name);
end
