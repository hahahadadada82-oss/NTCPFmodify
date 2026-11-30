function signature = r4_source_signature(root)
% Hash the actual MATLAB sources, including uncommitted changes, for resume.
% External engine identities/paths are recorded separately in the manifest.
if ~usejava('jvm')
    error('r4_source_signature:JVM','Run MATLAB with its JVM to record a source SHA-256.');
end
folders={'ncpd_algos','utils','utils_result','revision'};
names={};
for k=1:numel(folders)
    entries=dir(fullfile(root,folders{k},'**','*.m'));
    for j=1:numel(entries)
        filename=fullfile(entries(j).folder,entries(j).name);
        relative=filename(numel(root)+2:end);
        if contains(strrep(relative,'\','/'),'revision/results/'), continue; end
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
