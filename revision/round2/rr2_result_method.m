function [spec,source,protocol] = rr2_result_method(result,cfg)
%RR2_RESULT_METHOD Validate saved family/history against its manifest ID.
% Legacy result files without explicit metadata are interpreted only through
% their saved cfg.history; they are not silently relabelled as a new variant.
if isfield(cfg,'history'), history=cfg.history; else, history='BF'; end
spec=r4_method_spec(result.method,history);
assert(any(strcmp(cfg.methods,spec.id)),'Saved method is absent from its manifest.');
source='legacy ID and saved manifest history';
fields={'method_family','method_history','method_canonical_id'};
expected={spec.family,spec.history,spec.canonical_id};
for k=1:numel(fields)
    if isfield(result,fields{k})
        assert(strcmp(char(result.(fields{k})),expected{k}), ...
            'Saved %s disagrees with resolved method %s.',fields{k},spec.id);
        source='validated saved method metadata';
    end
end
if isfield(result,'method_spec')
    names={'id','canonical_id','family','history'};
    for k=1:numel(names)
        field=names{k};
        assert(isfield(result.method_spec,field) && ...
            strcmp(char(result.method_spec.(field)),spec.(field)), ...
            'Saved method_spec.%s disagrees with resolved method %s.',field,spec.id);
    end
    source='validated saved method_spec';
end
% The acceptance protocol is independent of the family/history ID. In
% particular an unchecked HC-BF result is not a safeguarded HC-BF result.
flag=false;
if spec.is_halpern
    flag=true; % Historical manifests without this field used the safeguard.
    if isfield(cfg,'halpern_safeguard')
        flag=read_flag(cfg.halpern_safeguard,'cfg.halpern_safeguard');
    end
    if flag, mode='halpern_periodic_safeguard'; else, mode='halpern_unchecked'; end
else
    switch spec.family
        case 'AHALS', mode='ahals_native';
        case 'HER', mode='her_native_restart';
        case 'L-BFGS-B', mode='lbfgsb_native';
        case 'GN', mode='gn_native_trust_region';
    end
end
verified=false;
containers={result};
if isfield(result,'details'), containers{end+1}=result.details; end
for j=1:numel(containers)
    saved=containers{j};
    if isfield(saved,'halpern_safeguard')
        actual=read_flag(saved.halpern_safeguard,'saved halpern_safeguard');
        assert(actual==flag,'Saved safeguard flag disagrees with its manifest for %s.',spec.id);
        verified=true;
    end
    if isfield(saved,'acceptance_mode')
        assert(strcmp(char(saved.acceptance_mode),mode), ...
            'Saved acceptance mode disagrees with its manifest for %s.',spec.id);
        verified=true;
    end
end
assert(~spec.is_halpern || flag || verified, ...
    'Unchecked Halpern results require saved safeguard/acceptance metadata; old checked runs cannot be relabelled.');
protocol=struct('halpern_safeguard',flag,'acceptance_mode',mode, ...
    'verified_from_saved_metadata',verified);
end

function flag=read_flag(value,name)
assert((islogical(value) || isnumeric(value)) && isreal(value) && isscalar(value) && ...
    isfinite(value) && any(value==[0,1]),'%s must be scalar true or false.',name);
flag=logical(value);
end
