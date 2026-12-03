function reused = r4a_reuse_study_runs(source_dir,cfg,methods)
%R4A_REUSE_STUDY_RUNS Copy exact completed results, never retime a new method.
% Validates source code, native binaries and all trajectory/budget settings.
% Only independent baselines may cross the outer-Halpern guard flag.
reused=0;
if isempty(methods), return; end
saved=load(fullfile(source_dir,'manifest.mat'),'cfg','source_signature','engine_signature');
assert(all(isfield(saved,{'cfg','source_signature','engine_signature'})), ...
    'R4A:ReuseManifest','The source manifest lacks implementation provenance.');
old=saved.cfg;
assert(strcmp(saved.source_signature,r4a_source_signature()), ...
    'R4A:ReuseSource','Saved results use different MATLAB sources; use a new study and recompute.');
fields={'xi','normalize_data','seed','max_iters','max_time','stop_tolerance', ...
    'kkt_target','stopping_rule','inner_iters','inner_tolerance','check_interval', ...
    'lbfgs_memory','cg_max_iters','cg_tol','max_total_iters'};
for k=1:numel(fields)
    name=fields{k};
    assert(isfield(old,name) && isfield(cfg,name) && isequaln(old.(name),cfg.(name)), ...
        'R4A:ReuseProtocol','Cannot reuse timings: solver setting %s differs.',name);
end
assert(isequaln(optional(old,'gn_delta',[]),optional(cfg,'gn_delta',[])), ...
    'R4A:ReuseProtocol','Cannot reuse timings with another GN initial trust radius.');
assert(isequaln(old.cases,cfg.cases),'R4A:ReuseProblem','Saved cases differ (including rank/noise/collinearity).');
assert(old.datasets>=cfg.datasets && old.starts>=cfg.starts,'R4A:ReusePairs','The source lacks requested pairs.');
required=cell(size(methods));
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k}); required{k}=spec.base_method;
    assert(any(strcmp(old.methods,spec.id)) && any(strcmp(cfg.methods,spec.id)), ...
        'R4A:ReuseMethod','The reused method must occur in both manifests: %s',spec.id);
    if spec.is_halpern
        assert(old.halpern_safeguard==cfg.halpern_safeguard && ...
            strcmp(old.window_reference,cfg.window_reference), ...
            'R4A:ReusePolicy','An accelerated timing cannot cross guard/reference policies.');
    end
end
deps=r4a_dependencies(methods,true);
assert(strcmp(saved.engine_signature.matlab_version,deps.matlab_version) && ...
    strcmp(saved.engine_signature.platform,deps.platform), ...
    'R4A:ReuseEnvironment','Do not reuse timings across MATLAB versions/platforms.');
if any(strcmp(required,'GN')), verify_native(saved.engine_signature.GN,deps.GN,'GN'); end
if any(strcmp(required,'L-BFGS-B')), verify_native(saved.engine_signature.LBFGSB,deps.LBFGSB,'L-BFGS-B'); end
source_manifest_hash=rr2_file_sha256(fullfile(source_dir,'manifest.mat'));
if ~isfolder(cfg.output_dir), mkdir(cfg.output_dir); end
intent=struct('schema','r4a_result_reuse_intent_v1', ...
    'cfg_signature',rmfield(cfg,{'output_dir','resume'}), ...
    'source_manifest_sha256',source_manifest_hash, ...
    'source_signature',saved.source_signature,'methods',{methods});
intent_file=fullfile(cfg.output_dir,'reuse_manifest.mat');
if isfile(intent_file)
    previous=load(intent_file,'intent');
    assert(isequaln(previous.intent,intent),'R4A:ReuseIntentChanged', ...
        'This directory already contains results copied under another configuration or source.');
else
    unowned=dir(fullfile(cfg.output_dir,'runs','*.mat'));
    assert(isfile(fullfile(cfg.output_dir,'manifest.mat')) || isempty(unowned), ...
        'R4A:UnownedReuse','Existing result files have no run/reuse manifest; choose a new study_name.');
    temporary=[intent_file,'.partial.mat']; save(temporary,'intent','-v7'); movefile(temporary,intent_file,'f');
end
directory=fullfile(cfg.output_dir,'runs'); if ~isfolder(directory), mkdir(directory); end
for d=1:cfg.datasets
    for j=1:cfg.starts
        id=sprintf('c01_d%03d_i%03d',d,j);
        for k=1:numel(methods)
            method=methods{k}; name=[id,'_',regexprep(method,'[^a-zA-Z0-9]','_'),'.mat'];
            source=fullfile(source_dir,'runs',name); destination=fullfile(directory,name);
            assert(isfile(source),'R4A:ReuseIncomplete','Finish the preceding stage; missing %s',source);
            if isfile(destination), continue; end
            loaded=load(source,'result'); result=loaded.result;
            assert(strcmp(result.method,method) && strcmp(result.problem_id,id) && ...
                result.dataset==d && result.start==j && result.xi==cfg.xi, ...
                'R4A:ReuseIdentity','Saved result identity does not match %s.',name);
            result.reuse_provenance=struct('schema','r4a_exact_result_reuse_v1', ...
                'source_result',source,'source_result_sha256',rr2_file_sha256(source), ...
                'source_manifest_sha256',source_manifest_hash,'timing_reused',true, ...
                'policy','Exact same method, inputs, budget and settings; no new solver execution.');
            temporary=[destination,'.partial.mat']; r4_save_result(temporary,result);
            movefile(temporary,destination,'f'); reused=reused+1;
        end
    end
end
fprintf('[study reuse] Preserved %d exact completed solver results from %s.\n',reused,source_dir);
end

function value=optional(s,name,fallback)
value=fallback; if isfield(s,name), value=s.(name); end
end

function verify_native(old,current,name)
if strcmp(name,'GN')
    fields={'source_sha256','generated_sha256','kernel_files','kernel_sha256'};
else
    fields={'binary_sha256','kernel_source_sha256','patched_source_sha256', ...
        'gateway_sha256','auxiliary_files','auxiliary_sha256'};
end
for k=1:numel(fields)
    key=fields{k};
    assert(isfield(old,key) && isfield(current,key) && isequaln(old.(key),current.(key)), ...
        'R4A:ReuseEngine','%s native identity changed (%s); recompute instead of reusing timings.',name,key);
end
end
