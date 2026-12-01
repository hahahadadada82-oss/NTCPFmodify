function spec = r4_method_spec(method,legacy_history)
%R4_METHOD_SPEC Resolve solver, N/E/R reference modification, and history.
% Current IDs explicitly include FAMILY-N/E/R-BF/AF. Historical FAMILY-BF/AF
% names remain N aliases; bare families use legacy_history (BF by default).
% id preserves the normalized requested ID for old result/manifest schemas;
% canonical_id keeps the historical internal matching key for saved metadata
% (N is implicit in this key only). Never use that key as a display label.
% display_id always writes N/E/R explicitly for every Halpern method.
% trajectory_id collapses the six history/modification-independent HC labels.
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
    'history','','modification','N','gamma_rule','not_applicable', ...
    'trajectory_id',id,'is_halpern',false,'is_external',false,'legacy_alias',false);
if any(strcmp(id,{'AHALS','HER','L-BFGS-B','GN'}))
    spec.family=id;
    spec.is_external=any(strcmp(id,{'L-BFGS-B','GN'}));
    return;
end
parts=regexp(id,'^(HC|HA|HFA|HFB)-(BF|AF)$','tokens','once');
if ~isempty(parts)
    spec.family=parts{1}; spec.history=parts{2}; spec.is_halpern=true;
    spec=complete_halpern(spec);
    return;
end
parts=regexp(id,'^(HC|HA|HFA|HFB)-(N|E|R)-(BF|AF)$','tokens','once');
if ~isempty(parts)
    spec.family=parts{1}; spec.modification=parts{2}; spec.history=parts{3};
    spec.is_halpern=true;
    spec=complete_halpern(spec);
    return;
end
if any(strcmp(id,{'HC','HA','HFA','HFB'}))
    spec.family=id; spec.history=normalize_history(legacy_history);
    spec.is_halpern=true; spec.legacy_alias=true;
    spec=complete_halpern(spec);
    return;
end
error('R4:UnknownMethod', ...
    'Unknown method "%s". Use r4_method_ids() for the 23 default configuration IDs.',id);
end

function spec=complete_halpern(spec)
spec.gamma_rule='previous_correction_budget_v1';
spec.display_id=[spec.family,'-',spec.modification,'-',spec.history];
if strcmp(spec.modification,'N')
    spec.canonical_id=[spec.family,'-',spec.history];
else
    spec.canonical_id=[spec.family,'-',spec.modification,'-',spec.history];
end
spec.trajectory_id=spec.canonical_id;
if strcmp(spec.family,'HC'), spec.trajectory_id='HC'; end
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
