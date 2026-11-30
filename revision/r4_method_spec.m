function spec = r4_method_spec(method,legacy_history)
%R4_METHOD_SPEC Resolve a method ID into its actual solver/history settings.
% Explicit HC/HA/HFA/HFB-BF/-AF IDs override legacy_history. Bare family
% names remain supported and use legacy_history (BF when omitted).
% id preserves the normalized requested ID for old result/manifest schemas;
% canonical_id always identifies the effective family and history.
if nargin<2 || isempty(legacy_history), legacy_history='BF'; end
if isstring(method)
    assert(isscalar(method),'R4:MethodType','Method must be a scalar string.');
    method=char(method);
end
if ~ischar(method) || ~isrow(method) || isempty(strtrim(method))
    error('R4:MethodType','Method must be a nonempty character row or scalar string.');
end
id=upper(strtrim(method));
spec=struct('id',id,'canonical_id',id,'display_id',id,'family','', ...
    'history','','is_halpern',false,'is_external',false,'legacy_alias',false);
if any(strcmp(id,{'AHALS','HER','L-BFGS-B','GN'}))
    spec.family=id;
    spec.is_external=any(strcmp(id,{'L-BFGS-B','GN'}));
    return;
end
parts=regexp(id,'^(HC|HA|HFA|HFB)-(BF|AF)$','tokens','once');
if ~isempty(parts)
    spec.family=parts{1}; spec.history=parts{2}; spec.is_halpern=true;
    return;
end
if any(strcmp(id,{'HC','HA','HFA','HFB'}))
    spec.family=id; spec.history=normalize_history(legacy_history);
    spec.canonical_id=[id,'-',spec.history];
    spec.is_halpern=true; spec.legacy_alias=true;
    return;
end
error('R4:UnknownMethod', ...
    'Unknown method "%s". Use r4_method_ids() for the formal twelve-method list.',id);
end

function history=normalize_history(value)
if isstring(value)
    assert(isscalar(value),'R4:HistoryType','Legacy history must be scalar.');
    value=char(value);
end
if ~ischar(value) || ~isrow(value)
    error('R4:HistoryType','Legacy history must be a character row or scalar string.');
end
value=upper(strtrim(value));
if any(strcmp(value,{'BF','BEFORE','OPERATOR','OPERATOR_OUTPUT'}))
    history='BF';
elseif any(strcmp(value,{'AF','AFTER','ITERATE','ACCEPTED_ITERATE'}))
    history='AF';
else
    error('R4:History','Use BF/operator or AF/iterate for a legacy bare method.');
end
end
