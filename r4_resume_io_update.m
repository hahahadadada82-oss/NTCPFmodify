function report = r4_resume_io_update(outroot)
%R4_RESUME_IO_UPDATE Verify an analysis/storage-only Stage 1 source update.
% Place this file and r4_io_update_audit.json at the repository root.
% After replacing the documented source files, call this function once with
% the existing Stage 1 batch directory, then rerun the same Stage 1 launcher.
% All manifests are preflighted before writing. Only the exact bundled
% changes may differ from the recorded source hash. Raw runs/instances and
% experiment configurations are unchanged. Previous manifests are retained.
%
%   r4_resume_io_update(outroot)
%
% This migration is for Stage 1. Existing median experiments have additional
% parent-manifest checksums and require their own provenance migration.
if nargin~=1 || ~(ischar(outroot) || (isstring(outroot) && isscalar(outroot)))
    error('r4_io_update:Input','Supply the existing Stage 1 batch directory.');
end
outroot=char(outroot);
assert(isfolder(outroot),'r4_io_update:Directory','Directory does not exist: %s',outroot);
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'revision'),'-begin');
assert(strcmpi(which('r4_source_signature'),fullfile(root,'revision','r4_source_signature.m')), ...
    'r4_io_update:Path','r4_source_signature resolves to a different checkout.');
assert(usejava('jvm'),'r4_io_update:JVM','Run MATLAB with its JVM enabled.');
audit_file=fullfile(root,'r4_io_update_audit.json');
audit_bytes=read_bytes(audit_file);
bundle=jsondecode(native2unicode(audit_bytes(:).','UTF-8'));
assert(isfield(bundle,'format') && strcmp(bundle.format,'ntcpf_io_update_v1') && ...
    isfield(bundle,'files') && isstruct(bundle.files) && ~isempty(bundle.files), ...
    'r4_io_update:Audit','Unsupported or incomplete I/O update audit bundle.');
patches=bundle.files(:);
required={'path','added','before_base64','before_pre_rowfix_base64','after_lf_sha256'};
assert(all(isfield(patches,required)),'r4_io_update:Audit','Audit file entries are incomplete.');
assert(numel(unique({patches.path}))==numel(patches), ...
    'r4_io_update:Audit','The audit bundle contains duplicate paths.');

for j=1:numel(patches)
    p=patches(j);
    assert(ischar(p.path) && startsWith(p.path,'revision/') && endsWith(p.path,'.m') && ...
        ~contains(p.path,'..') && ~contains(p.path,'\'), ...
        'r4_io_update:Audit','Invalid audited source path.');
    assert(isscalar(p.added) && any(p.added==[false,true]), ...
        'r4_io_update:Audit','Invalid added-file flag for %s.',p.path);
    patches(j).new_bytes=read_bytes(fullfile(root,strrep(p.path,'/',filesep)));
    assert(strcmp(bytes_sha256(line_endings(patches(j).new_bytes,'lf')),p.after_lf_sha256), ...
        'r4_io_update:NewSource', ...
        'Current %s does not match the supplied I/O update. No manifests were changed.',p.path);
    patches(j).old_bytes=decode_before(p.before_base64);
    patches(j).pre_rowfix_bytes=decode_before(p.before_pre_rowfix_base64);
    assert((p.added && isempty(patches(j).old_bytes) && isempty(patches(j).pre_rowfix_bytes)) || ...
        (~p.added && ~isempty(patches(j).old_bytes)), ...
        'r4_io_update:Audit','Invalid previous-file payload for %s.',p.path);
end

fprintf('Verifying source snapshot for the analysis/storage update...\n');
[names,current_bytes]=source_snapshot(root);
portable=strrep(names,'\','/');
indices=zeros(numel(patches),1);
for j=1:numel(patches)
    match=find(strcmp(portable,patches(j).path));
    assert(numel(match)==1,'r4_io_update:Audit','Audited path must be hashed exactly once: %s',patches(j).path);
    indices(j)=match;
end
new_hash=hash_snapshot(names,current_bytes,false(size(names)));
assert(strcmp(new_hash,r4_source_signature(root)), ...
    'r4_io_update:HashRules','Source rules changed or sources changed while being read.');

% Try the exact prior bytes, global LF/CRLF forms, and independent LF/CRLF
% for the two files distributed by the previous row-initialization fix.
% Unrelated files always retain their exact current bytes. Other arbitrary
% mixtures of prior line endings fail verification rather than being assumed.
styles={'raw','lf','crlf'};
special={'revision/r4_analyze.m','revision/round2/rr2_export_absolute.m'};
old_hashes={}; old_payloads={}; descriptions={};
skip=false(size(names));
skip(indices(logical([patches.added])))=true;
has_pre=any(arrayfun(@(p)~isempty(p.pre_rowfix_bytes),patches));
for baseline=1:(1+has_pre)
    for style=1:numel(styles)
        for special_style=0:4
            bytes=current_bytes; previous=cell(numel(patches),1);
            for j=1:numel(patches)
                if patches(j).added, continue; end
                previous{j}=patches(j).old_bytes;
                if baseline==2 && ~isempty(patches(j).pre_rowfix_bytes)
                    previous{j}=patches(j).pre_rowfix_bytes;
                end
                previous{j}=line_endings(previous{j},styles{style});
                s=find(strcmp(patches(j).path,special),1);
                if special_style>0 && ~isempty(s)
                    mode='lf';
                    if bitget(special_style-1,s), mode='crlf'; end
                    previous{j}=line_endings(previous{j},mode);
                end
                bytes{indices(j)}=previous{j};
            end
            candidate=hash_snapshot(names,bytes,skip);
            if ~any(strcmp(candidate,old_hashes))
                old_hashes{end+1,1}=candidate; %#ok<AGROW>
                old_payloads{end+1,1}=previous; %#ok<AGROW>
                descriptions{end+1,1}=sprintf('baseline=%d; global=%s; row-files=%d', ...
                    baseline,styles{style},special_style); %#ok<AGROW>
            end
        end
    end
end
assert(~any(strcmp(new_hash,old_hashes)), ...
    'r4_io_update:Audit','The audit does not describe a source change.');
fprintf('Prepared %d exact previous-source candidates.\n',numel(old_hashes));

entries=dir(fullfile(outroot,'**','manifest.mat'));
direct=dir(fullfile(outroot,'manifest.mat'));
entries=[entries(:);direct(:)];
paths=arrayfun(@(e)fullfile(e.folder,e.name),entries,'UniformOutput',false);
paths=sort(unique(paths));
assert(~isempty(paths),'r4_io_update:Manifest','No manifest.mat files found under %s.',outroot);
states=cell(size(paths)); originals=cell(size(paths)); backups=cell(size(paths));
matched=zeros(size(paths)); needs_update=false(size(paths));
for j=1:numel(paths)
    originals{j}=read_bytes(paths{j});
    states{j}=load(paths{j});
    assert(isequal(originals{j},read_bytes(paths{j})), ...
        'r4_io_update:ConcurrentWrite','Manifest changed during preflight: %s',paths{j});
    state=states{j};
    assert(all(isfield(state,{'cfg','signature','source_signature'})), ...
        'r4_io_update:Manifest','Required manifest metadata is missing: %s',paths{j});
    assert(~isfield(state.cfg,'rr2_family') || ~strcmp(state.cfg.rr2_family,'median_diagnostic'), ...
        'r4_io_update:Median', ...
        ['No manifests were changed. %s is an existing median experiment. ', ...
         'Its dependent parent-manifest checksums require a separate migration. ', ...
         'Supply only the Stage 1 batch root.'],paths{j});
    saved=state.source_signature;
    if isstring(saved) && isscalar(saved), saved=char(saved); end
    assert(ischar(saved) && isrow(saved),'r4_io_update:Manifest','Invalid source signature in %s.',paths{j});
    if strcmp(saved,new_hash), continue; end
    index=find(strcmp(saved,old_hashes),1);
    assert(~isempty(index),'r4_io_update:UnverifiedSources', ...
        ['No manifests were changed. The source signature in %s does not match ', ...
         'the current code or either audited previous implementation. ', ...
         'Resolve other source or unrecognized line-ending differences before resuming.'],paths{j});
    assert(~isfield(state,'analysis_io_update'), ...
        'r4_io_update:AuditConflict','An old-signature manifest already has an I/O migration record: %s',paths{j});
    matched(j)=index; needs_update(j)=true;
    backups{j}=fullfile(fileparts(paths{j}),'manifest.before_io_update.mat');
    if isfile(backups{j})
        assert(isequal(originals{j},read_bytes(backups{j})), ...
            'r4_io_update:BackupConflict','Existing backup differs and will not be overwritten: %s',backups{j});
    end
end
assert(strcmp(new_hash,r4_source_signature(root)) && isequal(audit_bytes,read_bytes(audit_file)), ...
    'r4_io_update:ConcurrentSources','Sources or audit bundle changed; no manifests were changed.');
fprintf('Verified %d Stage 1 manifests; %d require provenance updates.\n',numel(paths),nnz(needs_update));

for j=1:numel(paths)
    if ~needs_update(j)
        fprintf('Already current; unchanged: %s\n',paths{j});
        continue;
    end
    assert(isequal(originals{j},read_bytes(paths{j})), ...
        'r4_io_update:ConcurrentWrite','Manifest changed after preflight: %s',paths{j});
    if ~isfile(backups{j})
        source_file=java.io.File(paths{j}); backup_file=java.io.File(backups{j});
        java.nio.file.Files.copy(source_file.toPath(),backup_file.toPath(), ...
            javaArray('java.nio.file.CopyOption',0));
    end
    assert(isequal(originals{j},read_bytes(backups{j})), ...
        'r4_io_update:Backup','Backup verification failed: %s',backups{j});
    previous=old_payloads{matched(j)};
    files=repmat(struct('path','','added',false,'old_sha256','','new_sha256',''),numel(patches),1);
    for k=1:numel(patches)
        files(k).path=patches(k).path; files(k).added=logical(patches(k).added);
        if ~patches(k).added, files(k).old_sha256=bytes_sha256(previous{k}); end
        files(k).new_sha256=bytes_sha256(patches(k).new_bytes);
    end
    record=struct('id','analysis_storage_io_v1', ...
        'old_source_signature',old_hashes{matched(j)},'new_source_signature',new_hash, ...
        'candidate',descriptions{matched(j)},'files',files, ...
        'audit_sha256',bytes_sha256(audit_bytes),'backup',backups{j}, ...
        'timestamp_utc',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss XXX')), ...
        'reason',['Only the bundled analysis and saved-payload changes were verified. ', ...
        'All other hashed source bytes match the recorded implementation. ', ...
        'Raw runs, instances, and configuration signatures remain unchanged.']);
    updated=states{j}; updated.analysis_io_update=record; updated.source_signature=new_hash;
    temporary=[tempname(fileparts(paths{j})),'.mat'];
    cleanup=onCleanup(@()remove_temporary(temporary));
    save(temporary,'-struct','updated');
    verified=load(temporary);
    assert(isequaln(verified,updated),'r4_io_update:Save','Temporary manifest verification failed.');
    assert(isequal(originals{j},read_bytes(paths{j})), ...
        'r4_io_update:ConcurrentWrite','Manifest changed before replacement: %s',paths{j});
    [ok,message]=movefile(temporary,paths{j},'f');
    assert(ok,'r4_io_update:Replace','Manifest replacement failed: %s',message);
    clear cleanup;
    fprintf('Updated provenance: %s\nBackup retained: %s\n',paths{j},backups{j});
end
report=struct('new_source_signature',new_hash,'candidate_old_source_signatures',{old_hashes}, ...
    'manifests',{paths},'migrated',nnz(needs_update),'already_current',nnz(~needs_update));
fprintf('Finished: %d migrated, %d already current. Saved runs/instances were not modified.\n', ...
    report.migrated,report.already_current);
end

function bytes=decode_before(value)
if isempty(value), bytes=uint8([]); return; end
bytes=uint8(matlab.net.base64decode(value)); bytes=bytes(:);
end

function bytes=line_endings(bytes,style)
if strcmp(style,'raw'), return; end
text=native2unicode(bytes(:).','UTF-8');
assert(isequal(uint8(unicode2native(text,'UTF-8')).',bytes(:)), ...
    'r4_io_update:Encoding','An audited source file is not round-trip UTF-8.');
text=strrep(text,sprintf('\r\n'),sprintf('\n'));
assert(~contains(text,sprintf('\r')),'r4_io_update:Encoding','Unsupported isolated CR line endings.');
if strcmp(style,'crlf'), text=strrep(text,sprintf('\n'),sprintf('\r\n')); end
bytes=uint8(unicode2native(text,'UTF-8')).';
end

function [names,bytes]=source_snapshot(root)
folders={'ncpd_algos','utils','utils_result','revision'};
editable_launchers={'revision/round2/rr2_stage1_tau.m','revision/round2/rr2_stage2_median.m'};
names={};
for k=1:numel(folders)
    entries=dir(fullfile(root,folders{k},'**','*.m'));
    for j=1:numel(entries)
        filename=fullfile(entries(j).folder,entries(j).name);
        relative=filename(numel(root)+2:end); portable=strrep(relative,'\','/');
        if contains(portable,'revision/results/') || ismember(portable,editable_launchers), continue; end
        names{end+1}=relative; %#ok<AGROW>
    end
end
names=sort(names); bytes=cell(size(names));
for j=1:numel(names), bytes{j}=read_bytes(fullfile(root,names{j})); end
end

function signature=hash_snapshot(names,bytes,skip)
digest=java.security.MessageDigest.getInstance('SHA-256');
for j=1:numel(names)
    if skip(j), continue; end
    namebytes=unicode2native(strrep(names{j},'\','/'),'UTF-8');
    digest.update(typecast(uint8([namebytes,0]),'int8'));
    digest.update(typecast(bytes{j}(:),'int8')); digest.update(int8(0));
end
signature=digest_text(digest);
end

function hash=bytes_sha256(bytes)
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(typecast(bytes(:),'int8')); hash=digest_text(digest);
end

function text=digest_text(digest)
raw=typecast(digest.digest(),'uint8'); text=lower(reshape(dec2hex(raw,2).',1,[]));
end

function bytes=read_bytes(filename)
fid=fopen(filename,'rb');
assert(fid>=0,'r4_io_update:Read','Cannot read %s.',filename);
cleanup=onCleanup(@()fclose(fid)); bytes=fread(fid,Inf,'*uint8');
end

function remove_temporary(filename)
if isfile(filename), delete(filename); end
end
