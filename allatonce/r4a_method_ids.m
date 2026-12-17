function ids = r4a_method_ids(base_methods)
%R4A_METHOD_IDS AHALS and its 18 dynamical Halpern variants.
% The screen adds the other three controls and one HC representative.
if nargin==0 || isempty(base_methods), base_methods={'AHALS'}; end
if ischar(base_methods) || isstring(base_methods), base_methods=cellstr(base_methods); end
assert(iscell(base_methods) && numel(base_methods)==1 && strcmpi(base_methods{1},'AHALS'), ...
    'R4A:Methods','Halpern variants are implemented for the AHALS paper benchmark only.');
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
