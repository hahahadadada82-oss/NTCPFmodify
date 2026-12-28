function r4a_save_instance_reference(destination,source,generation,provenance)
%R4A_SAVE_INSTANCE_REFERENCE Preserve one tensor copy across paired stages.
% Metadata stays directly readable without expanding the source tensor.
destination=char(destination); source=char(java.io.File(source).getCanonicalPath());
assert(isfile(source),'R4A:InstanceMissing','Missing source instance: %s',source);
target=char(java.io.File(destination).getCanonicalPath());
assert(~strcmpi(target,source),'R4A:InstanceSelfReference','Do not overwrite a source tensor with its own reference.');
parent=char(java.io.File(fileparts(destination)).getCanonicalPath());
assert(isfolder(parent),'R4A:InstanceDirectory','Create the instance directory first.');
try
    parent_file=java.io.File(parent); source_file=java.io.File(source);
    relative=parent_file.toPath().relativize(source_file.toPath());
    source_path=char(relative.toString());
catch
    % Different Windows drives cannot be represented by one relative path.
    source_path=source;
end
instance_reference=struct('schema','r4a_instance_reference_v1', ...
    'source_path',source_path,'source_sha256',rr2_file_sha256(source), ...
    'policy','Read the exact saved tensor and truth factors; do not regenerate.');
save(destination,'instance_reference','generation','provenance','-v7');
end
