function quality = rr2_export_absolute(outdirs,filename,precomputed)
%RR2_EXPORT_ABSOLUTE Export saved absolute diagnostics, reusing scalar tables.
% Optional precomputed is the second output of r4_analyze for one directory.
% Otherwise a small cache is reused only while the manifest and the exact
% run-file names, sizes and modification times match. Older runs remain
% supported: cache misses read one full result at a time, never all factors.
if ischar(outdirs) || isstring(outdirs), outdirs=cellstr(outdirs); end
assert(~isempty(outdirs),'Supply at least one result directory.');
if nargin<2, filename=fullfile(outdirs{1},'absolute_quality_by_run.csv'); end
if nargin<3, precomputed=[]; end
assert(isempty(precomputed) || (istable(precomputed) && numel(outdirs)==1), ...
    'A precomputed absolute table must belong to one result directory.');
export_clock=tic;
parts=cell(size(outdirs));
row_source_sha256=rr2_file_sha256(fullfile(fileparts(mfilename('fullpath')),'rr2_absolute_row.m'));
for d=1:numel(outdirs)
    outdir=outdirs{d}; manifest_file=fullfile(outdir,'manifest.mat');
    manifest=load(manifest_file,'cfg'); cfg=manifest.cfg;
    files=dir(fullfile(outdir,'runs','*.mat'));
    files=files(~contains({files.name},'.partial.'));
    if isempty(files), continue; end
    run_files=struct('name',{files.name},'bytes',num2cell([files.bytes]), ...
        'datenum',num2cell([files.datenum]));
    cache_stamp=struct('version','absolute_quality_scalar_cache_v1', ...
        'source_directory',outdir,'manifest_sha256',rr2_file_sha256(manifest_file), ...
        'row_source_sha256',row_source_sha256,'run_files',run_files);
    cachefile=fullfile(outdir,'absolute_quality_cache.mat');
    quality=[]; write_cache=false;
    if ~isempty(precomputed)
        provenance=precomputed.Properties.UserData;
        assert(isstruct(provenance) && isscalar(provenance) && ...
            all(isfield(provenance,{'source_directory','manifest_sha256','run_files'})) && ...
            strcmp(provenance.source_directory,outdir) && ...
            strcmp(provenance.manifest_sha256,cache_stamp.manifest_sha256) && ...
            isequaln(provenance.run_files,run_files) && height(precomputed)==numel(files), ...
            'Saved runs or manifest changed since analysis; rebuild the absolute table.');
        quality=precomputed; write_cache=true;
        fprintf('[absolute] Reusing %d rows from the analysis pass: %s\n',height(quality),outdir);
    elseif isfile(cachefile)
        try
            cached=load(cachefile,'quality','cache_stamp');
            if isfield(cached,'quality') && istable(cached.quality) && ...
                isfield(cached,'cache_stamp') && isequaln(cached.cache_stamp,cache_stamp) && ...
                height(cached.quality)==numel(files)
                quality=cached.quality;
                fprintf('[absolute] Using %d cached rows: %s\n',height(quality),outdir);
            end
        catch exception
            fprintf('[absolute] Rebuilding unreadable cache (%s): %s\n',exception.identifier,outdir);
        end
        clear cached;
    end
    if isempty(quality)
        rows=struct([]);
        progress_clock=tic;
        fprintf('[absolute] Reading %d saved runs: %s\n',numel(files),outdir);
        for k=1:numel(files)
            saved=load(fullfile(files(k).folder,files(k).name),'result');
            row=rr2_absolute_row(saved.result,cfg,outdir);
            if k==1, rows=repmat(row,numel(files),1);
            else, rows(k,1)=row; end
            clear saved;
            if k==1 || mod(k,100)==0 || k==numel(files) || toc(progress_clock)>=5
                fprintf('[absolute] Read %d/%d runs (%.1f s).\n',k,numel(files),toc(export_clock));
                progress_clock=tic;
            end
        end
        quality=struct2table(rows); write_cache=true;
        clear rows;
    end
    quality.Properties.UserData=[];
    if write_cache
        % Verify the inputs did not change while this pass read the runs.
        current=dir(fullfile(outdir,'runs','*.mat'));
        current=current(~contains({current.name},'.partial.'));
        current_stamp=struct('name',{current.name},'bytes',num2cell([current.bytes]), ...
            'datenum',num2cell([current.datenum]));
        assert(isequaln(current_stamp,run_files) && ...
            strcmp(rr2_file_sha256(manifest_file),cache_stamp.manifest_sha256), ...
            'Saved runs or manifest changed during absolute-quality export; retry after solving finishes.');
        temporary=[tempname(outdir),'.mat'];
        cleanup=onCleanup(@()remove_temporary(temporary));
        save(temporary,'quality','cache_stamp','-v7');
        [ok,message]=movefile(temporary,cachefile,'f');
        assert(ok,'Could not replace the absolute-quality cache: %s',message);
        clear cleanup;
    end
    parts{d}=quality;
end
parts=parts(~cellfun(@isempty,parts));
assert(~isempty(parts),'No completed result MAT files found.');
quality=vertcat(parts{:});
writetable(quality,filename);
fprintf('[absolute] Wrote %d rows to %s (%.1f s).\n',height(quality),filename,toc(export_clock));
end

function remove_temporary(filename)
if isfile(filename), delete(filename); end
end
