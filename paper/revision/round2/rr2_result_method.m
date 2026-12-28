function [spec,source,protocol] = rr2_result_method(result,cfg)
%RR2_RESULT_METHOD Validate saved family/modification/history and gamma rule.
% Legacy result files without explicit metadata are interpreted only through
% their saved cfg.history; they are not silently relabelled as a new variant.
if isfield(cfg,'history'), history=cfg.history; else, history='BF'; end
spec=r4_method_spec(result.method,history);
assert(any(strcmp(cfg.methods,spec.id)),'Saved method is absent from its manifest.');
source='legacy ID and saved manifest history';
verified_modification=false; verified_gamma=false;
fields={'method_family','method_history','method_canonical_id', ...
    'method_modification','gamma_rule','method_trajectory_id'};
expected={spec.family,spec.history,spec.canonical_id, ...
    spec.modification,spec.gamma_rule,spec.trajectory_id};
for k=1:numel(fields)
    if isfield(result,fields{k})
        assert(strcmp(char(result.(fields{k})),expected{k}), ...
            'Saved %s disagrees with resolved method %s.',fields{k},spec.id);
        source='validated saved method metadata';
        if strcmp(fields{k},'method_modification'), verified_modification=true; end
        if strcmp(fields{k},'gamma_rule'), verified_gamma=true; end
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
    names={'modification','gamma_rule','trajectory_id'};
    for k=1:numel(names)
        field=names{k};
        if isfield(result.method_spec,field)
            assert(strcmp(char(result.method_spec.(field)),spec.(field)), ...
                'Saved method_spec.%s disagrees with resolved method %s.',field,spec.id);
            if strcmp(field,'modification'), verified_modification=true; end
            if strcmp(field,'gamma_rule'), verified_gamma=true; end
        end
    end
    source='validated saved method_spec';
end
% The acceptance protocol is independent of the family/history ID. In
% particular an unchecked HC-N-BF result is not a safeguarded HC-N-BF result.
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
    if isfield(saved,'method_modification')
        assert(strcmp(char(saved.method_modification),spec.modification), ...
            'Saved reference modification disagrees with its method ID.');
        verified_modification=true;
    end
    if isfield(saved,'gamma_rule')
        assert(strcmp(char(saved.gamma_rule),spec.gamma_rule), ...
            'Saved gamma rule disagrees with its method specification.');
        verified_gamma=true;
    end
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
assert(~spec.is_halpern || strcmp(spec.modification,'N') || ...
    (verified_modification && verified_gamma), ...
    ['E/R results require saved modification and gamma-rule metadata; ', ...
     'old projection-defect variants cannot be relabelled as the new rule.']);
assert(~spec.is_halpern || flag || verified, ...
    'Unchecked Halpern results require saved safeguard/acceptance metadata; old checked runs cannot be relabelled.');
protocol=struct('halpern_safeguard',flag,'acceptance_mode',mode, ...
    'verified_from_saved_metadata',verified, ...
    'modification',spec.modification,'gamma_rule',spec.gamma_rule, ...
    'modification_verified_from_saved_metadata',verified_modification && verified_gamma);
end

function flag=read_flag(value,name)
assert((islogical(value) || isnumeric(value)) && isreal(value) && isscalar(value) && ...
    isfinite(value) && any(value==[0,1]),'%s must be scalar true or false.',name);
flag=logical(value);
end
