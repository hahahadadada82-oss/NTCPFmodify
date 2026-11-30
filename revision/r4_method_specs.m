function specs = r4_method_specs(methods,legacy_history)
%R4_METHOD_SPECS Resolve a list and reject duplicate effective configurations.
% HC-BF/HC-AF remain separately declared even though the prescribed HC sequence
% does not depend on history. Bare HFB plus HFB-BF is a duplicate.
if nargin<2, legacy_history='BF'; end
if ischar(methods) || isstring(methods), methods=cellstr(methods); end
if ~iscell(methods) || isempty(methods)
    error('R4:Methods','Supply a nonempty list of method IDs.');
end
specs=repmat(r4_method_spec(methods{1},legacy_history),1,numel(methods));
for k=1:numel(methods), specs(k)=r4_method_spec(methods{k},legacy_history); end
if numel(unique({specs.canonical_id}))~=numel(specs)
    error('R4:DuplicateMethod','The list contains duplicate effective family/history configurations.');
end
end
