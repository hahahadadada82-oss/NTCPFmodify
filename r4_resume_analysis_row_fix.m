function report = r4_resume_analysis_row_fix(outroot)
%R4_RESUME_ANALYSIS_ROW_FIX Audit a narrowly defined analysis-only migration.
% Run after applying ONLY the documented structure-array fixes to
% revision/r4_analyze.m and revision/round2/rr2_export_absolute.m.
% The previous full source hash is reconstructed in memory by reversing
% those exact edits, allowing LF/CRLF changes only in those two files.
% All other hashed files retain their actual bytes.
% Every manifest is checked before any write. Unknown hashes stop migration.
% Each migrated manifest gets a non-overwritten backup and provenance record.
% Raw run and instance files are never modified. Repeated calls are safe.
%
%   r4_resume_analysis_row_fix(outroot)
%
% This helper lives at the repository root, outside the hashed subfolders.
if nargin~=1 || ~(ischar(outroot) || (isstring(outroot) && isscalar(outroot)))
    error('r4_row_fix:Input','Supply one existing batch output directory.');
end
outroot=char(outroot);
assert(isfolder(outroot),'r4_row_fix:Directory','Output directory does not exist: %s',outroot);
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'revision'),'-begin');
assert(strcmpi(which('r4_source_signature'),fullfile(root,'revision','r4_source_signature.m')), ...
    'r4_row_fix:Path','r4_source_signature resolves to another checkout.');
assert(usejava('jvm'),'r4_row_fix:JVM','Run MATLAB with its JVM enabled.');

patches(1).file='revision/r4_analyze.m';
patches(2).file='revision/round2/rr2_export_absolute.m';
for j=1:numel(patches)
    patches(j).new_bytes=read_bytes(fullfile(root,strrep(patches(j).file,'/',filesep)));
    patches(j).old_bytes=reverse_exact_patch(patches(j).new_bytes,patches(j).file);
    patches(j).new_sha256=bytes_sha256(patches(j).new_bytes);
    patches(j).old_sha256=bytes_sha256(patches(j).old_bytes);
end
new_hash=r4_source_signature(root);
assert(strcmp(new_hash,source_hash(root,patches,false)), ...
    'r4_row_fix:HashRules','The source-hash implementation differs from the audited rules.');
old_variants=cell(4,1); old_hashes=cell(4,1);
for combination=0:3
    candidate=patches;
    for j=1:numel(candidate)
        candidate(j).old_bytes=old_line_endings(patches(j).old_bytes,bitget(combination,j)~=0);
        candidate(j).old_sha256=bytes_sha256(candidate(j).old_bytes);
    end
    old_variants{combination+1}=candidate;
    old_hashes{combination+1}=source_hash(root,candidate,true);
end
assert(~any(strcmp(old_hashes,new_hash)), ...
    'r4_row_fix:Patch','The documented fixes were not detected.');

entries=dir(fullfile(outroot,'**','manifest.mat'));
direct=dir(fullfile(outroot,'manifest.mat'));
entries=[entries(:);direct(:)];
paths=cell(numel(entries),1);
for j=1:numel(entries)
    paths{j}=fullfile(entries(j).folder,entries(j).name);
end
paths=sort(unique(paths));
assert(~isempty(paths),'r4_row_fix:Manifest','No manifest.mat files found under %s.',outroot);
states=cell(size(paths)); originals=cell(size(paths)); backups=cell(size(paths));
needs_update=false(size(paths)); matched_variant=zeros(size(paths));

% Preflight every manifest and backup before changing any manifest.
for j=1:numel(paths)
    originals{j}=read_bytes(paths{j});
    states{j}=load(paths{j});
    assert(isequal(originals{j},read_bytes(paths{j})), ...
        'r4_row_fix:ConcurrentWrite','Manifest changed during preflight: %s',paths{j});
    state=states{j};
    assert(all(isfield(state,{'cfg','signature','source_signature'})), ...
        'r4_row_fix:Manifest','Required manifest metadata is missing: %s',paths{j});
    saved=state.source_signature;
    if isstring(saved) && isscalar(saved), saved=char(saved); end
    assert(ischar(saved) && isrow(saved), ...
        'r4_row_fix:Manifest','Invalid source signature in %s.',paths{j});
    if strcmp(saved,new_hash)
        continue; % Fresh/current batches get no invented legacy provenance.
    end
    matched=find(strcmp(saved,old_hashes),1);
    assert(~isempty(matched), ...
        'r4_row_fix:UnverifiedSources', ...
        ['No manifests were changed. The saved source signature in %s does not ', ...
         'match either the current source or the source obtained by reversing ', ...
         'only the two documented analysis fixes and their LF/CRLF line endings. Other source differences ', ...
         'must be resolved before migration.'],paths{j});
    assert(~isfield(state,'analysis_row_fix'), ...
        'r4_row_fix:AuditConflict','An old-signature manifest already has a migration record: %s',paths{j});
    needs_update(j)=true;
    matched_variant(j)=matched;
    backups{j}=fullfile(fileparts(paths{j}),'manifest.before_analysis_row_fix.mat');
    if isfile(backups{j})
        assert(isequal(originals{j},read_bytes(backups{j})), ...
            'r4_row_fix:BackupConflict','Existing backup differs; it will not be overwritten: %s',backups{j});
    end
end
assert(strcmp(new_hash,r4_source_signature(root)), ...
    'r4_row_fix:ConcurrentSources','Sources changed during preflight; no manifests were changed.');
fprintf('Verified the two analysis-only fixes against %d manifests.\n',numel(paths));
fprintf('Current  full source SHA-256: %s\n',new_hash);

for j=1:numel(paths)
    if ~needs_update(j)
        fprintf('Already current; unchanged: %s\n',paths{j});
        continue;
    end
    old_hash=old_hashes{matched_variant(j)};
    audit_files=rmfield(old_variants{matched_variant(j)},{'old_bytes','new_bytes'});
    assert(isequal(originals{j},read_bytes(paths{j})), ...
        'r4_row_fix:ConcurrentWrite','Manifest changed after preflight: %s',paths{j});
    if ~isfile(backups{j})
        % Java NIO copy without REPLACE_EXISTING cannot overwrite a backup.
        source_file=java.io.File(paths{j});
        backup_file=java.io.File(backups{j});
        java.nio.file.Files.copy(source_file.toPath(),backup_file.toPath(), ...
            javaArray('java.nio.file.CopyOption',0));
    end
    assert(isequal(originals{j},read_bytes(backups{j})), ...
        'r4_row_fix:Backup','Backup verification failed: %s',backups{j});
    updated=states{j};
    audit.id='analysis_structure_array_initialization_v1';
    audit.old_source_signature=old_hash;
    audit.new_source_signature=new_hash;
    audit.files=audit_files;
    audit.timestamp_utc=char(datetime('now','TimeZone','UTC', ...
        'Format','yyyy-MM-dd HH:mm:ss XXX'));
    audit.reason=['Only the two verified analysis structure-array initialization fixes ', ...
        'and possible LF/CRLF changes confined to those two analysis files were applied. ', ...
        'Solver, generator, stopping, and all other hashed source bytes ', ...
        'match the original full source signature. Raw runs and instances are unchanged.'];
    audit.backup=backups{j};
    updated.analysis_row_fix=audit;
    updated.source_signature=new_hash;
    temporary=[tempname(fileparts(paths{j})),'.mat'];
    cleanup=onCleanup(@()remove_temporary(temporary));
    save(temporary,'-struct','updated');
    saved=load(temporary);
    assert(isequaln(saved,updated),'r4_row_fix:Save','Temporary manifest validation failed.');
    assert(isequal(originals{j},read_bytes(paths{j})), ...
        'r4_row_fix:ConcurrentWrite','Manifest changed before replacement: %s',paths{j});
    [ok,message]=movefile(temporary,paths{j},'f');
    assert(ok,'r4_row_fix:Replace','Manifest replacement failed: %s',message);
    clear cleanup;
    fprintf('Migrated analysis provenance: %s\nBackup retained: %s\n',paths{j},backups{j});
end
report=struct('candidate_old_source_signatures',{old_hashes},'new_source_signature',new_hash, ...
    'manifests',{paths},'matched_old_variant',matched_variant, ...
    'migrated',nnz(needs_update),'already_current',nnz(~needs_update));
fprintf('Finished: %d migrated, %d already current. Saved runs/instances were not modified.\n', ...
    report.migrated,report.already_current);
end

function bytes=old_line_endings(bytes,crlf)
text=native2unicode(bytes(:).','UTF-8');
text=strrep(text,sprintf('\r\n'),sprintf('\n'));
if crlf, text=strrep(text,sprintf('\n'),sprintf('\r\n')); end
bytes=uint8(unicode2native(text,'UTF-8')).';
end

function old_bytes=reverse_exact_patch(new_bytes,relative)
text=native2unicode(new_bytes(:).','UTF-8');
assert(isequal(uint8(unicode2native(text,'UTF-8')).',new_bytes(:)), ...
    'r4_row_fix:Encoding','Cannot round-trip UTF-8 bytes for %s.',relative);
if contains(text,sprintf('\r\n')), nl=sprintf('\r\n'); else, nl=sprintf('\n'); end
switch relative
    case 'revision/r4_analyze.m'
        before=['for k=1:numel(files)',nl];
        after=[before,'    row=struct();',nl];
        text=replace_once(text,after,before,relative);
        before=['    rows(k)=row; %#ok<AGROW>',nl];
        after=['    if k==1',nl, ...
            '        rows=repmat(row,numel(files),1);',nl, ...
            '    else',nl,'        rows(k,1)=row;',nl,'    end',nl];
        text=replace_once(text,after,before,relative);
    case 'revision/round2/rr2_export_absolute.m'
        before=['        rows(count)=row; %#ok<AGROW>',nl];
        after=['        if count==1',nl,'            rows=row;',nl, ...
            '        else',nl,'            rows(count)=row; %#ok<AGROW>',nl, ...
            '        end',nl];
        text=replace_once(text,after,before,relative);
    otherwise
        error('r4_row_fix:Patch','Unexpected patch path.');
end
old_bytes=uint8(unicode2native(text,'UTF-8')).';
end

function text=replace_once(text,after,before,relative)
positions=strfind(text,after);
assert(numel(positions)==1,'r4_row_fix:Patch', ...
    'The exact documented fixed block must occur once in %s. Preserve existing line endings.',relative);
p=positions(1);
text=[text(1:p-1),before,text(p+numel(after):end)];
end

function signature=source_hash(root,patches,use_previous)
% Keep identical traversal, sorting, separators and byte hashing to
% revision/r4_source_signature.m; only the two explicit overrides differ.
folders={'ncpd_algos','utils','utils_result','revision'};
editable_launchers={'revision/round2/rr2_stage1_tau.m', ...
    'revision/round2/rr2_stage2_median.m'};
names={};
for k=1:numel(folders)
    entries=dir(fullfile(root,folders{k},'**','*.m'));
    for j=1:numel(entries)
        filename=fullfile(entries(j).folder,entries(j).name);
        relative=filename(numel(root)+2:end);
        portable_relative=strrep(relative,'\','/');
        if contains(portable_relative,'revision/results/'), continue; end
        if ismember(portable_relative,editable_launchers), continue; end
        names{end+1}=relative; %#ok<AGROW>
    end
end
names=sort(names);
digest=java.security.MessageDigest.getInstance('SHA-256');
hits=zeros(1,numel(patches));
for k=1:numel(names)
    portable_relative=strrep(names{k},'\','/');
    namebytes=unicode2native(portable_relative,'UTF-8');
    digest.update(typecast(uint8([namebytes,0]),'int8'));
    j=find(strcmp(portable_relative,{patches.file}),1);
    if isempty(j)
        bytes=read_bytes(fullfile(root,names{k}));
    else
        hits(j)=hits(j)+1;
        if use_previous, bytes=patches(j).old_bytes;
        else, bytes=patches(j).new_bytes; end
    end
    digest.update(typecast(bytes(:),'int8'));
    digest.update(int8(0));
end
assert(all(hits==1),'r4_row_fix:HashRules','Each patched analysis file must be hashed exactly once.');
raw=typecast(digest.digest(),'uint8');
signature=lower(reshape(dec2hex(raw,2).',1,[]));
end

function bytes=read_bytes(filename)
fid=fopen(filename,'rb');
assert(fid>=0,'r4_row_fix:Read','Cannot read %s.',filename);
cleanup=onCleanup(@()fclose(fid));
bytes=fread(fid,Inf,'*uint8');
end

function hash=bytes_sha256(bytes)
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(bytes(:),'int8'));
raw=typecast(digest.digest(),'uint8');
hash=lower(reshape(dec2hex(raw,2).',1,[]));
end

function remove_temporary(filename)
if isfile(filename), delete(filename); end
end
