function [data,resolved] = r4a_load_instance(filename)
%R4A_LOAD_INSTANCE Resolve a compact reference to one authoritative tensor.
% Reference paths are relative to their containing MAT file where possible.
% Moving an entire study folder therefore keeps its data links intact.
filename=char(filename); visited={};
while true
    resolved=char(java.io.File(filename).getCanonicalPath());
    assert(isfile(resolved),'R4A:InstanceMissing','Missing saved instance: %s',resolved);
    assert(~any(strcmp(visited,resolved)),'R4A:InstanceCycle','Cyclic instance reference.');
    visited{end+1}=resolved; %#ok<AGROW>
    assert(numel(visited)<=32,'R4A:InstanceDepth','Instance reference chain is too deep.');
    names=who('-file',resolved);
    if ~ismember('instance_reference',names)
        data=load(resolved,'Y','Utrue','generation','provenance');
        assert(all(isfield(data,{'Y','Utrue','generation'})), ...
            'R4A:InstanceSchema','Saved instance lacks Y, Utrue or generation: %s',resolved);
        return;
    end
    saved=load(resolved,'instance_reference'); ref=saved.instance_reference;
    assert(isstruct(ref) && isscalar(ref) && ...
        all(isfield(ref,{'schema','source_path','source_sha256'})) && ...
        strcmp(ref.schema,'r4a_instance_reference_v1'), ...
        'R4A:InstanceReference','Unrecognized instance reference: %s',resolved);
    target=char(ref.source_path);
    if ~java.io.File(target).isAbsolute(), target=fullfile(fileparts(resolved),target); end
    assert(isfile(target),'R4A:InstanceMissing', ...
        'Referenced instance is missing. Move the whole study folder, not a derived stage alone: %s',target);
    assert(strcmp(rr2_file_sha256(target),ref.source_sha256), ...
        'R4A:InstanceChanged','Referenced tensor file changed: %s',target);
    filename=target;
end
end
