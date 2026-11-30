function signature = rr2_file_sha256(filename)
%RR2_FILE_SHA256 Stream a file without loading a large tensor into memory.
assert(usejava('jvm'),'Run MATLAB with its JVM enabled.');
fid=fopen(filename,'rb'); assert(fid>=0,'Cannot read %s.',filename);
guard=onCleanup(@()fclose(fid)); %#ok<NASGU>
digest=java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes=fread(fid,1024*1024,'*uint8');
    if isempty(bytes), break; end
    digest.update(typecast(bytes(:),'int8'));
end
raw=typecast(digest.digest(),'uint8');
signature=lower(reshape(dec2hex(raw,2).',1,[]));
end
