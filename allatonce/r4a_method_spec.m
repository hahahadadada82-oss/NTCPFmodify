function spec = r4a_method_spec(method)
%R4A_METHOD_SPEC Unified solver and anchored Halpern configuration.
% Examples: AHALS, HER, AHALS-HFA-N-BF, GN-HFA-N-BF, L-BFGS-B-HFB-R-AF.
% Bare historical Halpern IDs are AHALS aliases. HC is represented once,
% with the explicit label ENGINE-HC-N-BF; all HC aliases collapse to it.
if isstring(method) && isscalar(method), method=char(method); end
if ~ischar(method) || ~isrow(method) || isempty(strtrim(method))
    error('R4A:Method','Supply one method ID as a character row or scalar string.');
end
id=upper(strtrim(method));
spec=struct('id',id,'display_id',id,'base_method','', ...
    'halpern_method','BASE','stepmethod','BASE','modification','N', ...
    'history','BF','is_halpern',false, ...
    'gamma_rule','not_applicable','trajectory_id',id);
if any(strcmp(id,{'AHALS','HER','GN','L-BFGS-B'}))
    spec.base_method=id;
    return;
end
parts=regexp(id,'^(AHALS|GN|L-BFGS-B)-(HC|HA|HFA|HFB)-(N|E|R)-(BF|AF)$','tokens','once');
if isempty(parts)
    hc=regexp(id,'^(AHALS|GN|L-BFGS-B)-HC$','tokens','once');
    if ~isempty(hc), parts={hc{1},'HC','N','BF'}; end
end
if isempty(parts) && ~isempty(regexp(id,'^(HC|HA|HFA|HFB)(-|$)','once'))
    legacy=r4_method_spec(id);
    parts={'AHALS',legacy.family,legacy.modification,legacy.history};
end
if isempty(parts)
    error('R4A:Method', ...
        'Unknown ID %s. Use AHALS/HER/GN/L-BFGS-B or ENGINE-HFA-N-BF style identifiers.',id);
end
spec.base_method=parts{1}; spec.stepmethod=parts{2};
spec.modification=parts{3}; spec.history=parts{4};
if strcmp(spec.stepmethod,'HC')
    spec.modification='N'; spec.history='BF';
end
spec.halpern_method=strjoin({spec.stepmethod,spec.modification,spec.history},'-');
spec.id=[spec.base_method,'-',spec.halpern_method];
spec.display_id=spec.id; spec.trajectory_id=spec.id;
spec.is_halpern=true;
spec.gamma_rule='previous_correction_budget_v1';
end
