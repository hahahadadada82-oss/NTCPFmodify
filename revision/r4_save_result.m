function r4_save_result(filename,result)
%R4_SAVE_RESULT Save compact analysis/reproducibility data after solver timing.
% Keeps the existing top-level variable named result. Scalar trajectories,
% final factors, exact U0, stopping/work data, options and checkpoint/NER
% diagnostics are preserved. Only unused duplicate histories and the raw
% native solver payload are removed. In particular, diagnostic_trace may
% otherwise retain a second copy of median-run factor snapshots.
% Explicit trace.x is retained until its owner has computed offline metrics.
% Callers continue to publish temporary files with their existing movefile.
assert((ischar(filename) && isrow(filename)) || ...
    (isstring(filename) && isscalar(filename)), ...
    'r4_save_result:Filename','Supply one output filename.');
assert(isstruct(result) && isscalar(result), ...
    'r4_save_result:Result','result must be a scalar structure.');
removed={};
if isfield(result,'storage_policy') && isstruct(result.storage_policy) && ...
        isscalar(result.storage_policy) && ...
        isfield(result.storage_policy,'discarded_fields') && ...
        iscellstr(result.storage_policy.discarded_fields)
    removed=result.storage_policy.discarded_fields(:).';
end
if isfield(result,'diagnostic_trace')
    result=rmfield(result,'diagnostic_trace');
    removed{end+1}='diagnostic_trace';
end
if isfield(result,'details') && isstruct(result.details) && isscalar(result.details)
    if isfield(result.details,'native_output')
        native=result.details.native_output;
        native_summary=struct();
        if isstruct(native) && isscalar(native)
            for name={'info','iterations'}
                key=name{1};
                if isfield(native,key) && ...
                        (isnumeric(native.(key)) || islogical(native.(key))) && ...
                        isscalar(native.(key))
                    native_summary.(key)=native.(key);
                end
            end
        end
        result.details.native_output_summary=native_summary;
        result.details=rmfield(result.details,'native_output');
        removed{end+1}='details.native_output';
    end
    % No saved-result consumer reads these duplicate core histories. The
    % uniform result.trace is the authoritative history used by the plots.
    % Keep f_hat: for HER it is a distinct restart-surrogate diagnostic.
    duplicates={'f','fregu','t','kkt_rel','rela_f'};
    for k=1:numel(duplicates)
        key=duplicates{k};
        if isfield(result.details,key)
            result.details=rmfield(result.details,key);
            removed{end+1}=['details.',key]; %#ok<AGROW>
        end
    end
end
policy=struct();
policy.schema='compact_saved_result_v1';
policy.discarded_fields=unique(removed,'stable');
policy.description=[ ...
    'Retain exact initial/final factors, scalar traces, metrics, solver settings, ', ...
    'work/stopping metadata and checkpoint/NER diagnostics. Discard unused ', ...
    'duplicate histories and raw native output after solver timing. ', ...
    'Explicit trace.x is retained if offline processing has not removed it.'];
policy.mat_format='-v7';
policy.v73_threshold_bytes=1.5*1024^3;
policy.estimated_result_bytes=0;
result.storage_policy=policy;
info=whos('result');
result.storage_policy.estimated_result_bytes=info.bytes;
if info.bytes>=policy.v73_threshold_bytes
    result.storage_policy.mat_format='-v7.3';
    save(char(filename),'result','-v7.3');
else
    save(char(filename),'result','-v7');
end
end
