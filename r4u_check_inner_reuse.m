function report = r4u_check_inner_reuse(root)
%R4U_CHECK_INNER_REUSE Check input-only fallback without running any solver.
% All fixture files are temporary. Existing studies and results are untouched.
if nargin<1 || isempty(root), root=fileparts(mfilename('fullpath')); end
r4a_setup();
folder=tempname;
mkdir(folder);
cleanup=onCleanup(@()remove_fixture(folder)); %#ok<NASGU>
source=fullfile(folder,'screen');
destination=fullfile(folder,'inner');
mkdir(source);
current_signature=r4a_source_signature(root);
old_signature=current_signature;
if old_signature(1)=='0', old_signature(1)='1'; else, old_signature(1)='0'; end
cfg=struct('inner_tolerance',.1,'halpern_safeguard',false, ...
    'source_class_dir',source,'output_dir',destination,'resume',true, ...
    'methods',{{'AHALS'}});
job=struct('cfg',cfg,'reuse_dir',source,'source_dir',source, ...
    'reuse_methods',{{'AHALS'}});
plan=struct('stage','inner','unchecked_supplement',true, ...
    'protocol',struct('inner_tolerance',.1));
saved=struct('cfg',cfg,'source_signature',current_signature, ...
    'engine_signature',struct('matlab_version',version,'platform',computer));
source_file=fullfile(source,'manifest.mat');
write_manifest(source_file,saved);
cases=0;

% Same implementation must keep the unchanged exact-result reuse API.
assert(checked_policy(plan,job,folder),'R4U:InnerReuseCheck', ...
    'Compatible numerical sources must remain eligible for exact result reuse.');
cases=cases+1;

% A valid older source is input-only: the executor runs current solvers.
saved.source_signature=old_signature; write_manifest(source_file,saved);
assert(~checked_policy(plan,job,folder),'R4U:InnerReuseCheck', ...
    'An old numerical source must fall back to current solver execution.');
assert(~isfolder(destination),'R4U:InnerReuseCheck', ...
    'The policy must not create output directories or copy saved results.');
cases=cases+1;

% The new exception is confined to the default-tolerance unchecked inner job.
guarded=job; guarded.cfg.halpern_safeguard=true;
assert(checked_policy(plan,guarded,folder),'R4U:InnerReuseCheck', ...
    'Guarded stages must retain their original reuse validation.');
cases=cases+1;
other_stage=plan; other_stage.stage='rank25';
assert(checked_policy(other_stage,job,folder),'R4U:InnerReuseCheck', ...
    'Non-inner stages must retain their original reuse validation.');
cases=cases+1;
empty=job; empty.reuse_methods={};
assert(checked_policy(plan,empty,folder),'R4U:InnerReuseCheck', ...
    'A job without planned result reuse needs no fallback.');
cases=cases+1;

% A fallback is never allowed to substitute a different input bank.
bad=job; bad.source_dir=fullfile(folder,'another_source');
expect_error(@()checked_policy(plan,bad,folder),'R4U:InnerReuseInput');
cases=cases+1;
bad=job; bad.cfg.source_class_dir=fullfile(folder,'another_source');
expect_error(@()checked_policy(plan,bad,folder),'R4U:InnerReuseInput');
cases=cases+1;

% Missing/invalid provenance is an error, not a reason to silently rerun.
required={'cfg','source_signature','engine_signature'};
for k=1:numel(required)
    malformed=rmfield(saved,required{k}); write_manifest(source_file,malformed);
    expect_error(@()checked_policy(plan,job,folder),'R4A:ReuseManifest');
    cases=cases+1;
end
malformed=saved; malformed.source_signature=''; write_manifest(source_file,malformed);
expect_error(@()checked_policy(plan,job,folder),'R4A:ReuseManifest');
cases=cases+1;
malformed=saved; malformed.source_signature=17; write_manifest(source_file,malformed);
expect_error(@()checked_policy(plan,job,folder),'R4A:ReuseManifest');
cases=cases+1;
write_manifest(source_file,saved);

% An interrupted old copy cannot be adopted under a new current manifest.
mkdir(destination); mkdir(fullfile(destination,'runs'));
result=struct('method','AHALS','problem_id','c01_d001_i001');
result_file=fullfile(destination,'runs','c01_d001_i001_AHALS.mat');
save(result_file,'result','-v7');
expect_error(@()checked_policy(plan,job,folder),'R4A:UnownedReuse');
cases=cases+1;
delete(result_file);
intent=struct('source_signature',old_signature);
intent_file=fullfile(destination,'reuse_manifest.mat');
save(intent_file,'intent','-v7');
expect_error(@()checked_policy(plan,job,folder),'R4U:InnerReuseMixedResults');
cases=cases+1;
delete(intent_file);

% A current destination can resume fresh runs. The executor validates its
% cfg/source/driver first; the unchanged driver additionally checks engines.
destination_saved=struct('cfg',cfg, ...
    'signature',rmfield(cfg,{'output_dir','resume'}), ...
    'source_signature',current_signature,'engine_signature',saved.engine_signature, ...
    'driver_signature',struct('schema','explicit_method_driver_v1', ...
        'source_file','r4u_run_class1.m', ...
        'source_sha256',rr2_file_sha256(fullfile(root,'r4u_run_class1.m'))));
write_manifest(fullfile(destination,'manifest.mat'),destination_saved);
save(result_file,'result','-v7');
assert(~checked_policy(plan,job,folder),'R4U:InnerReuseCheck', ...
    'A validated current destination must be able to resume fresh solver runs.');
cases=cases+1;
save(intent_file,'intent','-v7');
expect_error(@()checked_policy(plan,job,folder),'R4U:InnerReuseMixedResults');
cases=cases+1;

report=struct('passed',true,'cases',cases,'native_solver_ran',false, ...
    'real_study_modified',false);
fprintf('Inner result-reuse fallback checks passed: %d temporary cases; no native solver was run.\n',cases);
end

function reuse_results=checked_policy(plan,job,folder)
before=tree_state(folder);
try
    reuse_results=r4u_inner_reuse_policy(plan,job);
catch exception
    assert(isequaln(before,tree_state(folder)),'R4U:InnerReuseWrites', ...
        'The reuse policy changed fixture files or directories on an error path.');
    rethrow(exception);
end
assert(isequaln(before,tree_state(folder)),'R4U:InnerReuseWrites', ...
    'The reuse policy must not create, copy, remove or edit any file or directory.');
end

function snapshot=tree_state(folder)
entries=dir(fullfile(folder,'**','*'));
entries=entries(~ismember({entries.name},{'.','..'}));
paths=arrayfun(@(item)fullfile(item.folder,item.name),entries,'UniformOutput',false);
[paths,order]=sort(paths); entries=entries(order);
snapshot=cell(numel(entries),3);
for k=1:numel(entries)
    snapshot{k,1}=paths{k}; snapshot{k,2}=entries(k).isdir;
    if entries(k).isdir, snapshot{k,3}=''; else, snapshot{k,3}=rr2_file_sha256(paths{k}); end
end
end

function write_manifest(filename,saved)
save(filename,'-struct','saved','-v7');
end

function expect_error(callback,identifier)
caught=false;
try
    callback();
catch exception
    caught=true;
    assert(strcmp(exception.identifier,identifier),'R4U:InnerReuseCheck', ...
        'Expected %s, received %s: %s',identifier,exception.identifier,exception.message);
end
assert(caught,'R4U:InnerReuseCheck','Expected %s but no error was raised.',identifier);
end

function remove_fixture(folder)
if isfolder(folder), rmdir(folder,'s'); end
end
