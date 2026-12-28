function report = r4u_download_real_data(data_root,dataset_names,options)
%R4U_DOWNLOAD_REAL_DATA Fetch missing Git LFS payloads, not pointer text.
% report = r4u_download_real_data(data_root,{'neuronal','enron'},options)
% Uses HTTPS GitHub media URLs and curl, with exact expected SHA-256 and byte
% verification. No credentials are requested or sent by this function.
% Existing full data files are verified, never replaced. Partial failed
% transfers stay at *.download.part for a subsequent resumable attempt.
% COIL-20 comes from the supplied dataset.zip (no external download).
% Raw Enron CSV does NOT define the original 200x200x196 tensor; its original
% preprocessing or an author-provided prepared MAT is still required.
if nargin<2 || isempty(dataset_names), dataset_names={'neuronal','enron','coil20'}; end
if nargin<3 || isempty(options), options=struct; end
assert(isstruct(options) && isscalar(options),'options must be a scalar struct.');
assert((ischar(data_root) && isrow(data_root)) || ...
       (isstring(data_root) && isscalar(data_root)), ...
       'data_root must be one folder path.');
data_root=char(data_root);
assert(~isempty(data_root),'Supply data_root explicitly.');
if isfolder(data_root)
    [ok,info]=fileattrib(data_root);
else
    [ok,msg]=mkdir(data_root);
    assert(ok,'Cannot create dataset directory: %s.',msg);
    [ok,info]=fileattrib(data_root);
end
assert(ok,'Cannot resolve dataset directory: %s.',data_root);
data_root=info.Name;
names=cellstr(string(dataset_names));
names=cellfun(@(v)lower(strtrim(v)),names(:).','UniformOutput',false);
for k=1:numel(names)
    if strcmp(names{k},'neuron'), names{k}='neuronal'; end
    if strcmp(names{k},'coil-20'), names{k}='coil20'; end
end
if any(strcmp(names,'all')), names={'neuronal','enron','coil20'}; end
assert(~isempty(names) && all(ismember(names,{'neuronal','enron','coil20'})), ...
    'Select neuronal, enron, coil20, or all.');
names=unique(names,'stable');

ref='main';
if isfield(options,'ref') && ~isempty(options.ref), ref=options.ref; end
if isfield(options,'download_ref') && ~isempty(options.download_ref), ref=options.download_ref; end
assert((ischar(ref) && isrow(ref)) || (isstring(ref) && isscalar(ref)), ...
    'GitHub download_ref must be one branch, tag or commit SHA.');
ref=char(ref);
% No shell command or user-controlled URL. A slash-containing ref can be
% specified using the exact commit SHA instead.
assert(~isempty(regexp(ref,'^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$','once')), ...
    'Invalid download_ref; use a simple branch/tag name or its commit SHA.');

template=struct('dataset','','target','','remote_url','','expected_bytes',NaN, ...
                'expected_sha256','','status','');
report=repmat(template,1,numel(names));
for k=1:numel(names)
    name=names{k};
    report(k).dataset=name;
    switch name
        case 'coil20'
            image_dir=fullfile(data_root,'coil20');
            files=dir(fullfile(image_dir,'*.png'));
            assert(isfolder(image_dir) && numel(files)==1440, ...
                ['COIL-20 requires the 1440 actual PNG files already supplied in ' ...
                 'dataset.zip. Extract that archive into %s; no other image ' ...
                 'download or substitute dataset is used.'],data_root);
            report(k).target=image_dir;
            report(k).status='local_png_bank';
            fprintf('COIL-20: found 1440 local PNG files in %s.\n',image_dir);
            continue
        case 'neuronal'
            remote_path='dataset/high_dim_image.mat';
            local_file='high_dim_image.mat';
            expected_bytes=26819614;
            expected_sha='4f6b8acb56a19d2ab26123632b34f03c054ff0a2484751e373779caebd91a169';
        case 'enron'
            remote_path='emails.csv';
            local_file='emails.csv';
            expected_bytes=1426122219;
            expected_sha='a605f0a2ca4a4feaa557eb0f2be825914906dca816066d7e58983e7e2e8bd274';
    end
    target=fullfile(data_root,local_file);
    url=sprintf(['https://media.githubusercontent.com/media/' ...
                 'hahahadadada82-oss/NTCPFmodify/%s/%s'],ref,remote_path);
    report(k).target=target;
    report(k).remote_url=url;
    report(k).expected_bytes=expected_bytes;
    report(k).expected_sha256=expected_sha;
    assert(usejava('jvm'), ...
        'Run MATLAB with its JVM enabled for streaming SHA-256 and safe curl invocation.');

    state=target_state(target,expected_bytes,expected_sha);
    if strcmp(state,'verified')
        report(k).status='already_verified';
        fprintf('%s: existing actual data verified (%g bytes).\n',name,expected_bytes);
        continue
    end

    partial=[target '.download.part'];
    if isfolder(partial), error('R4U:DownloadPartialPath','Partial path is a folder: %s.',partial); end
    % A complete verified partial can be installed without another request.
    % Incomplete genuine transfers are resumed; invalid complete payloads
    % or accidental pointer responses are quarantined, never trusted.
    b=file_size(partial);
    if isfile(partial)
        if b==expected_bytes
            if strcmpi(file_sha256(partial),expected_sha)
                install_verified(partial,target,expected_bytes,expected_sha);
                report(k).status='installed_verified_partial';
                fprintf('%s: installed previously completed verified transfer.\n',name);
                continue
            else
                quarantine(partial,'complete partial failed expected SHA-256');
                b=0;
            end
        elseif b>expected_bytes || is_lfs_pointer(partial)
            quarantine(partial,'partial cannot belong to the expected data object');
            b=0;
        end
    end

    fprintf('%s: downloading actual data (%0.1f MiB total, %0.1f MiB present).\n', ...
        name,expected_bytes/2^20,b/2^20);
    curl_download(url,partial,expected_bytes);
    actual_bytes=file_size(partial);
    if actual_bytes~=expected_bytes
        q=quarantine(partial,'completed transfer has incorrect size');
        error('R4U:DownloadSizeMismatch', ...
            ['Expected %g bytes from GitHub, received %g bytes. The original ' ...
             'target was not changed. Unverified payload: %s. %s'], ...
             expected_bytes,actual_bytes,q,lfs_instructions());
    end
    fprintf('%s: verifying SHA-256 before installing ...\n',name);
    actual_sha=file_sha256(partial);
    if ~strcmpi(actual_sha,expected_sha)
        q=quarantine(partial,'completed transfer has incorrect SHA-256');
        error('R4U:DownloadHashMismatch', ...
            ['GitHub returned a file with the wrong SHA-256 (%s); expected %s. ' ...
             'The original target was not changed. Unverified payload: %s. %s'], ...
             actual_sha,expected_sha,q,lfs_instructions());
    end
    install_verified(partial,target,expected_bytes,expected_sha);
    report(k).status='downloaded_verified';
    fprintf('%s: verified and installed %s\n',name,target);
end
if any(strcmp(names,'enron'))
    fprintf(['Note: emails.csv is the raw corpus. Supply the original prepared ' ...
        '200x200x196 MAT tensor or explicitly document a new construction.\n']);
end
end

function state=target_state(target,expected_bytes,expected_sha)
if isfolder(target), error('R4U:DownloadTargetPath','Target path is a folder: %s.',target); end
if ~isfile(target), state='missing'; return; end
if is_lfs_pointer(target)
    head=read_head(target,1024);
    oid=regexp(head,'(?m)^oid sha256:([0-9a-fA-F]{64})\r?$','tokens','once');
    size_token=regexp(head,'(?m)^size (\d+)\r?$','tokens','once');
    assert(~isempty(oid) && ~isempty(size_token) && ...
        strcmpi(oid{1},expected_sha) && str2double(size_token{1})==expected_bytes, ...
        ['Existing LFS pointer refers to a different or malformed object: %s. ' ...
         'This function will not overwrite it.'],target);
    state='pointer';
else
    b=file_size(target);
    assert(b==expected_bytes, ...
        ['Existing actual file at %s has %g bytes, not the expected %g. ' ...
         'It has been preserved; use an alternate dataset directory if you ' ...
         'want the exact archived version.'],target,b,expected_bytes);
    actual_sha=file_sha256(target);
    assert(strcmpi(actual_sha,expected_sha), ...
        ['Existing actual file at %s does not match the archived SHA-256. ' ...
         'It has been preserved; use an alternate dataset directory.'],target);
    state='verified';
end
end

function curl_download(url,partial,expected_bytes)
% Invoke curl with a Java argument vector, not a shell command. Thus spaces,
% quotes or command metacharacters in local folder paths are not executable.
if ispc, executable='curl.exe'; else, executable='curl'; end
args={executable,'--disable','--location','--fail','--retry','3','--retry-delay','2', ...
    '--connect-timeout','30','--silent','--show-error', ...
    '--proto','=https','--proto-redir','=https', ...
    '--continue-at','-','--output',partial,'--',url};
command=javaObject('java.util.ArrayList');
for k=1:numel(args)
    command.add(javaObject('java.lang.String',args{k}));
end
builder=javaObject('java.lang.ProcessBuilder',command);
builder.redirectErrorStream(true);
log_file=[tempname(fileparts(partial)),'.curl.log'];
builder.redirectOutput(javaObject('java.io.File',log_file));
try
    process=builder.start();
catch ex
    if isfile(log_file), delete(log_file); end
    error('R4U:CurlUnavailable', ...
        ['Cannot start %s (%s). Install a system curl executable or use Git LFS. ' ...
         'No target file was changed. %s'],executable,ex.message,lfs_instructions());
end
cleanup=onCleanup(@()stop_process(process)); %#ok<NASGU>
tick=tic;
while process.isAlive()
    pause(1);
    if toc(tick)>=5
        n=file_size(partial);
        fprintf('  Downloaded %.1f / %.1f MiB (%.1f%%)\n', ...
            n/2^20,expected_bytes/2^20,100*n/expected_bytes);
        tick=tic;
    end
end
status=process.exitValue();
if status~=0
    diagnostic='';
    if isfile(log_file), diagnostic=strtrim(read_head(log_file,4096)); end
    error('R4U:DownloadFailed', ...
        ['curl exited with code %d: %s\n' ...
         'The original target was not changed. Partial file (if present): %s. ' ...
         'Re-run to resume a genuine incomplete transfer. If the server does not ' ...
         'support byte ranges, move the partial file aside before retrying. Log: %s.\n%s'], ...
        status,diagnostic,partial,log_file,lfs_instructions());
end
if isfile(log_file), delete(log_file); end
end

function stop_process(process)
try
    if process.isAlive()
        process.destroy();
        pause(0.1);
        if process.isAlive(), process.destroyForcibly(); end
    end
catch
    % Cleanup must never destroy or replace dataset files.
end
end

function install_verified(partial,target,expected_bytes,expected_sha)
% Caller has already verified all bytes/SHA-256. Recheck the destination
% immediately before committing the replacement: only missing files or
% exact matching pointer text can be replaced.
state=target_state(target,expected_bytes,expected_sha);
if strcmp(state,'verified')
    fprintf('A matching actual data file already exists; leaving it untouched.\n');
    return
end
backup='';
if strcmp(state,'pointer')
    backup=[tempname(fileparts(target)),'.lfs-pointer-backup'];
    [ok,msg]=movefile(target,backup);
    assert(ok,'Cannot preserve original pointer before installation: %s.',msg);
end
cleanup=onCleanup(@()restore_pointer_if_missing(target,backup)); %#ok<NASGU>
assert(~isfile(target) && ~isfolder(target), ...
    'Dataset destination changed during download; refusing to overwrite.');
[ok,msg]=movefile(partial,target);
assert(ok,'Could not finalize verified data: %s.',msg);
% The exact expected pointer is no longer needed after successful install.
if ~isempty(backup) && isfile(backup), delete(backup); end
end

function restore_pointer_if_missing(target,backup)
if isempty(backup) || ~isfile(backup), return; end
if ~isfile(target) && ~isfolder(target)
    [ok,msg]=movefile(backup,target);
    if ~ok
        warning('R4U:PointerRestore','Pointer backup was preserved at %s: %s',backup,msg);
    end
else
    warning('R4U:PointerBackup','Original pointer backup preserved at %s.',backup);
end
end

function filename=quarantine(partial,reason)
filename='(no payload file)';
if ~isfile(partial), return; end
stamp=datestr(now,'yyyymmddTHHMMSS');
filename=[partial '.invalid_' stamp];
i=1;
while isfile(filename) || isfolder(filename)
    filename=sprintf('%s.invalid_%s_%d',partial,stamp,i);
    i=i+1;
end
[ok,msg]=movefile(partial,filename);
assert(ok,'Cannot isolate invalid partial payload: %s.',msg);
fprintf('Unverified partial preserved separately (%s): %s\n',reason,filename);
end

function n=file_size(filename)
n=0;
if isfile(filename)
    info=dir(filename);
    n=info(1).bytes;
end
end

function yes=is_lfs_pointer(filename)
head=read_head(filename,128);
prefix='version https://git-lfs.github.com/spec/v1';
yes=strncmp(head,prefix,length(prefix));
end

function value=read_head(filename,count)
fid=fopen(filename,'rb'); assert(fid>=0,'Cannot read %s.',filename);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
value=char(fread(fid,count,'*uint8').');
end

function sha=file_sha256(filename)
fid=fopen(filename,'rb'); assert(fid>=0,'Cannot hash %s.',filename);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
digest=java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes=fread(fid,1024*1024,'*uint8');
    if isempty(bytes), break; end
    digest.update(typecast(bytes(:),'int8'));
end
raw=typecast(digest.digest(),'uint8');
sha=lower(reshape(dec2hex(raw,2).',1,[]));
end

function message=lfs_instructions()
message=['The media URL may be unavailable for a private repository, missing LFS ' ...
    'objects, or GitHub LFS quotas. No authentication is attempted. As a ' ...
    'manual fallback, from your existing cloned NTCPFmodify repository run ' ...
    'git lfs install and git lfs pull --include="emails.csv,dataset/high_dim_image.mat". ' ...
    'The actual emails.csv is at the repository root; put it under data_root. ' ...
    'Alternatively obtain the original files from their author. Do not use LFS pointers as datasets.'];
end
