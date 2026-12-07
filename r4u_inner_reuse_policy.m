function reuse_results = r4u_inner_reuse_policy(plan,job)
%R4U_INNER_REUSE_POLICY Recompute unchecked inner runs after a source update.
% Only the default-tolerance inner OFF job may fall back from exact result
% reuse to a fresh solve on its unchanged screen inputs. This decision is
% read-only: it does not copy results, change cfg or remove provenance checks.
% The caller validates destination identity and every source input pair.
reuse_results=true;
if ~strcmp(plan.stage,'inner') || isempty(job.reuse_methods), return; end
cfg=job.cfg;
if cfg.halpern_safeguard || cfg.inner_tolerance~=plan.protocol.inner_tolerance
    return;
end
assert(~isempty(job.source_dir) && strcmp(job.reuse_dir,job.source_dir) && ...
    strcmp(cfg.source_class_dir,job.source_dir), ...
    'R4U:InnerReuseInput', ...
    'Unchecked inner recomputation must import the same saved screen inputs.');
source_file=fullfile(job.reuse_dir,'manifest.mat');
required={'cfg','source_signature','engine_signature'};
variables=whos('-file',source_file);
assert(all(ismember(required,{variables.name})), ...
    'R4A:ReuseManifest','The source manifest lacks valid implementation provenance.');
saved=load(source_file,required{:});
assert(all(isfield(saved,required)) && ...
    isstruct(saved.cfg) && isscalar(saved.cfg) && ...
    isstruct(saved.engine_signature) && isscalar(saved.engine_signature) && ...
    valid_signature(saved.source_signature), ...
    'R4A:ReuseManifest','The source manifest lacks valid implementation provenance.');
current=r4a_source_signature();
if strcmp(saved.source_signature,current), return; end

% A previous interrupted copy must never be adopted as a newly computed
% current-version run. The ordinary executor separately checks an existing
% run manifest's configuration, source signature and explicit driver.
assert(~isfile(fullfile(cfg.output_dir,'reuse_manifest.mat')), ...
    'R4U:InnerReuseMixedResults', ...
    ['This inner job already has a result-copy manifest. Keep that directory ', ...
     'separate and choose a new study_selection_name for recomputation.']);
unowned=dir(fullfile(cfg.output_dir,'runs','*.mat'));
assert(isfile(fullfile(cfg.output_dir,'manifest.mat')) || isempty(unowned), ...
    'R4A:UnownedReuse', ...
    ['Existing inner result files have no run manifest. Choose a new ', ...
     'study_selection_name; do not adopt these files as fresh solver results.']);
reuse_results=false;
end

function yes=valid_signature(value)
yes=(ischar(value) && isrow(value)) || (isstring(value) && isscalar(value));
if yes, yes=~isempty(regexp(char(value),'^[0-9a-fA-F]{64}$','once')); end
end
