function [outdir,cfg] = r4a_restart_class1_after_fix(old_dir,new_dir)
%R4A_RESTART_CLASS1_AFTER_FIX Rerun with fixed code and the same saved inputs.
% [outdir,cfg] = r4a_restart_class1_after_fix(old_dir)
% [outdir,cfg] = r4a_restart_class1_after_fix(old_dir,new_dir)
%
% old_dir must contain the failed batch's manifest.mat. All experiment
% settings are loaded from its cfg; only output_dir is changed. The optional
% new_dir must not exist. By default a unique sibling directory is created.
% Saved instances/ and initials/ are copied; runs/ and manifest.mat are not.
% The original source_class_dir setting and source/engine checks remain in
% force. Every solver result is recomputed using the current implementation.
%
% Example (after replacing the fixed sources and passing r4a_check):
%   old_dir = cfg.output_dir;
%   [outdir,cfg] = r4a_restart_class1_after_fix(old_dir);
%
% The old output directory is retained unchanged. If this new run stops,
% load cfg from its new manifest.mat and call r4a_run_class1(cfg) to resume
% with the same implementation, rather than invoking this helper again.

if nargin<1
    error('R4A:RestartInput','Supply the failed batch''s output directory.');
end
old_dir=path_argument(old_dir,'old_dir');
assert(usejava('jvm'),'R4A:RestartJVM','Run MATLAB with its JVM enabled.');
old_dir=char(java.io.File(old_dir).getCanonicalPath());
assert(isfolder(old_dir),'R4A:RestartSource','Source directory does not exist: %s.',old_dir);
manifest=fullfile(old_dir,'manifest.mat');
assert(isfile(manifest),'R4A:RestartManifest','No manifest.mat in %s.',old_dir);
saved=load(manifest,'cfg');
assert(isfield(saved,'cfg') && isstruct(saved.cfg) && isscalar(saved.cfg), ...
    'R4A:RestartManifest','The source manifest must contain one cfg struct.');
cfg=saved.cfg;
assert(isfield(cfg,'cases') && numel(cfg.cases)==1 && ...
    isfield(cfg.cases,'id') && isequal(cfg.cases.id,1), ...
    'R4A:RestartManifest','The source configuration must describe Class 1.');

if nargin<2 || isempty(new_dir)
    prefix=[old_dir,'_after_fix_',datestr(now,'yyyymmdd_HHMMSS')];
    new_dir=prefix;
    collision=0;
    while exist(new_dir,'file')~=0
        collision=collision+1;
        new_dir=sprintf('%s_%02d',prefix,collision);
    end
else
    new_dir=path_argument(new_dir,'new_dir');
end
new_dir=char(java.io.File(new_dir).getCanonicalPath());
assert(exist(new_dir,'file')==0,'R4A:RestartDestination', ...
    'Use a new, nonexistent output directory: %s.',new_dir);
% Reject nested destinations before copying any source folder. In
% particular, placing new_dir inside old_dir/instances could recurse.
source_prefix=[old_dir,filesep];
if ispc
    nested=startsWith(lower(new_dir),lower(source_prefix));
else
    nested=startsWith(new_dir,source_prefix);
end
assert(~nested,'R4A:RestartDestination', ...
    'Choose a destination outside the old output directory.');
folders={'instances','initials'};
for k=1:numel(folders)
    source=fullfile(old_dir,folders{k});
    assert(exist(source,'file')==0 || isfolder(source), ...
        'R4A:RestartInput','Expected a directory at %s.',source);
end

[ok,message]=mkdir(new_dir);
assert(ok,'R4A:RestartDestination','Could not create %s: %s',new_dir,message);
cfg.output_dir=new_dir;
fprintf('Restarting fixed implementation in %s\n',new_dir);
fprintf('Original batch retained at %s\n',old_dir);
for k=1:numel(folders)
    source=fullfile(old_dir,folders{k});
    destination=fullfile(new_dir,folders{k});
    if isfolder(source)
        [ok,message]=copyfile(source,destination);
        assert(ok,'R4A:RestartCopy','Could not copy %s: %s',source,message);
        count=numel(dir(fullfile(destination,'*.mat')));
        fprintf('Reused %d saved %s files.\n',count,folders{k});
    else
        fprintf('No saved %s folder; the runner will prepare missing inputs.\n',folders{k});
    end
end
fprintf(['Missing inputs follow the original generation/import settings.\n', ...
    'All solver runs use the current code and new source/engine signatures.\n']);
outdir=r4a_run_class1(cfg);
end

function value=path_argument(value,name)
valid=(ischar(value) && isrow(value)) || (isstring(value) && isscalar(value));
assert(valid,'R4A:RestartInput','%s must be one directory path.',name);
value=char(value);
assert(~isempty(value),'R4A:RestartInput','%s must not be empty.',name);
end
