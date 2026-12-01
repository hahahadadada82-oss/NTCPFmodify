function ids = r4a_method_ids(base_methods)
%R4A_METHOD_IDS Two native baselines and 18 dynamic Halpern variants each.
% HA/HFA/HFB x N/E/R x BF/AF. HC is deliberately not in this experiment.
% r4a_method_ids('GN') returns only that engine's 19 configurations.
if nargin==0 || isempty(base_methods), base_methods={'GN','L-BFGS-B'}; end
if ischar(base_methods) || isstring(base_methods), base_methods=cellstr(base_methods); end
if ~iscell(base_methods) || isempty(base_methods)
    error('R4A:Methods','Select GN and/or L-BFGS-B.');
end
variants={};
for family={'HA','HFA','HFB'}
    for modification={'N','E','R'}
        for history={'BF','AF'}
            variants{end+1}=strjoin({family{1},modification{1},history{1}},'-'); %#ok<AGROW>
        end
    end
end
ids={};
for k=1:numel(base_methods)
    base=r4a_method_spec(base_methods{k});
    if base.is_halpern, error('R4A:Methods','Supply engine names, not Halpern variants.'); end
    ids{end+1}=base.id; %#ok<AGROW>
    for j=1:numel(variants)
        ids{end+1}=[base.id,'-',variants{j}]; %#ok<AGROW>
    end
end
if numel(unique(ids))~=numel(ids)
    error('R4A:Methods','An engine was requested more than once.');
end
end
