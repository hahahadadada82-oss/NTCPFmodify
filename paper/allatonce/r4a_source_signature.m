function signature = r4a_source_signature(root)
%R4A_SOURCE_SIGNATURE Hash shared code plus this isolated extension.
% The editable demo and result directories are excluded. Adding this folder
% does not change the original r4_source_signature used by the 23-method run.
if nargin<1, root=r4a_setup(); end
assert(usejava('jvm'),'R4A:JVM','Run MATLAB with its JVM enabled.');
digest=java.security.MessageDigest.getInstance('SHA-256');
shared=r4_source_signature(root);
digest.update(int8(shared));
folder=fullfile(root,'allatonce');
entries=dir(fullfile(folder,'**','*'));
names={};
for k=1:numel(entries)
    if entries(k).isdir, continue; end
    absolute=fullfile(entries(k).folder,entries(k).name);
    relative=strrep(absolute(numel(folder)+2:end),'\','/');
    [~,~,extension]=fileparts(relative);
    if startsWith(relative,'results/') || strcmp(relative,'r4a_class1_demo.m'), continue; end
    if any(strcmp(extension,{'.m','.c','.h'})) || startsWith(extension,'.mex')
        names{end+1}=relative; %#ok<AGROW>
    end
end
names=sort(names);
for k=1:numel(names)
    bytes=unicode2native(names{k},'UTF-8');
    digest.update(typecast(uint8([bytes,0]),'int8'));
    filename=fullfile(folder,strrep(names{k},'/',filesep));
    file_hash=rr2_file_sha256(filename);
    digest.update(int8(file_hash));
    digest.update(int8(0));
end
raw=typecast(digest.digest(),'uint8');
signature=lower(reshape(dec2hex(raw,2).',1,[]));
end
