function signature = r4_source_signature(root)
% Hash computational MATLAB sources, including uncommitted changes, for resume.
% External engine identities/paths are recorded separately in the manifest.
% The two editable launchers contain user configuration, saved separately in
% cfg/main_index/selection. Editing a stage-two method list after screening
% must not invalidate the computational source hash. All helpers remain hashed.
if ~usejava('jvm')
    error('r4_source_signature:JVM','Run MATLAB with its JVM to record a source SHA-256.');
end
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
for k=1:numel(names)
    namebytes=unicode2native(strrep(names{k},'\','/'),'UTF-8');
    digest.update(typecast(uint8([namebytes,0]),'int8'));
    fid=fopen(fullfile(root,names{k}),'rb');
    assert(fid>=0,'Cannot read source file %s.',names{k});
    cleanup=onCleanup(@()fclose(fid));
    bytes=fread(fid,Inf,'*uint8');
    digest.update(typecast(bytes(:),'int8'));
    digest.update(int8(0));
    clear cleanup;
end
raw=typecast(digest.digest(),'uint8');
signature=lower(reshape(dec2hex(raw,2).',1,[]));
end
