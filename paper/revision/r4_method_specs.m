function specs = r4_method_specs(methods,legacy_history)
%R4_METHOD_SPECS Resolve a list and reject repeated declared configurations.
% The default list contains only HC-N-BF. Explicit historical HC settings
% remain accepted for old metadata and small compatibility checks, although
% they are not repeated in the formal comparison. Bare HFB, historical
% HFB-BF, and current HFB-N-BF share an internal matching key and may not
% appear together. Display labels always include N/E/R explicitly.
if nargin<2, legacy_history='BF'; end
if ischar(methods) || isstring(methods), methods=cellstr(methods); end
if ~iscell(methods) || isempty(methods)
    error('R4:Methods','Supply a nonempty list of method IDs.');
end
specs=repmat(r4_method_spec(methods{1},legacy_history),1,numel(methods));
for k=1:numel(methods), specs(k)=r4_method_spec(methods{k},legacy_history); end
if numel(unique({specs.canonical_id}))~=numel(specs)
    error('R4:DuplicateMethod', ...
        'The list repeats a family/modification/history configuration through duplicate IDs or aliases.');
end
end
