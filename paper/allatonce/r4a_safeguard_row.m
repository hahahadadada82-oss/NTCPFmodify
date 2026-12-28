function row = r4a_safeguard_row(result,budget,tolerance)
%R4A_SAFEGUARD_ROW Extract actual completed-check evidence without reruns.
row=struct('problem','','dataset',NaN,'start',NaN,'method','', ...
    'guarded',false,'check_interval',NaN,'status','', ...
    'runtime',NaN,'kkt_success',false,'attempted_checks',NaN, ...
    'completed_checks',NaN,'rejected_checks',NaN,'counter_valid',false, ...
    'has_completed_check',false,'zero_rejections_after_checks',false, ...
    'rejection_fraction',NaN,'reference_failures',NaN, ...
    'coefficient_fallbacks',NaN,'safeguard_time',NaN,'reference_time',NaN, ...
    'safeguard_time_fraction',NaN);
if nargin==0, return; end
row.method=result.method;
for field={'problem_id','dataset','start','status','runtime'}
    if isfield(result,field{1})
        target=field{1}; if strcmp(target,'problem_id'), target='problem'; end
        row.(target)=result.(field{1});
    end
end
spec=r4a_method_spec(result.method);
row.guarded=spec.is_halpern && isfield(result,'halpern_safeguard') && ...
    logical(result.halpern_safeguard);
if ~row.guarded, return; end
if nargin>=3
    row.kkt_success=isfinite(r4_time_to_kkt(result,tolerance,budget));
end
if ~isfield(result,'details'), return; end
d=result.details;
row.check_interval=number(d,'check_interval');
row.attempted_checks=number(d,'num_checks');
if ~isfield(d,'num_checks') && isfield(result,'work')
    row.attempted_checks=number(result.work,'window_checks');
end
row.completed_checks=number(d,'num_completed_checks');
row.rejected_checks=number(d,'num_rollbacks');
consistent=true;
if isfield(d,'check_record')
    record=d.check_record(:);
    if all(isfinite(record) & (record==0 | record==1))
        consistent=matches(d,'num_completed_checks',numel(record)) && ...
            matches(d,'num_rollbacks',sum(record));
        row.completed_checks=numel(record); row.rejected_checks=sum(record);
    else
        consistent=false;
    end
elseif isfield(d,'window_history') && isfield(d.window_history,'kept_candidate')
    record=d.window_history.kept_candidate(:);
    if all(isfinite(record) & (record==0 | record==1))
        consistent=matches(d,'num_completed_checks',numel(record)) && ...
            matches(d,'num_rollbacks',sum(~record));
        row.completed_checks=numel(record); row.rejected_checks=sum(~record);
    else
        consistent=false;
    end
end
counts=[row.attempted_checks,row.completed_checks,row.rejected_checks];
row.counter_valid=consistent && all(isfinite(counts) & counts>=0 & counts==fix(counts)) && ...
    row.rejected_checks<=row.completed_checks && row.completed_checks<=row.attempted_checks;
if row.counter_valid && row.completed_checks>0
    row.has_completed_check=true;
    row.zero_rejections_after_checks=row.rejected_checks==0;
    row.rejection_fraction=row.rejected_checks/row.completed_checks;
end
row.reference_failures=number(d,'reference_failures');
row.coefficient_fallbacks=number(d,'coefficient_fallbacks');
if ~isfinite(row.coefficient_fallbacks) && isfield(result,'work')
    row.coefficient_fallbacks=number(result.work,'coefficient_fallbacks');
end
row.safeguard_time=number(d,'safeguard_time');
row.reference_time=number(d,'reference_time');
if isfinite(row.safeguard_time) && isfinite(row.runtime) && row.runtime>0
    row.safeguard_time_fraction=row.safeguard_time/row.runtime;
end
end

function yes=matches(container,field,expected)
yes=true;
if isfield(container,field)
    actual=number(container,field);
    yes=isfinite(actual) && actual==expected;
end
end

function value=number(container,field)
value=NaN;
if isfield(container,field)
    raw=container.(field);
    if (isnumeric(raw) || islogical(raw)) && isscalar(raw), value=double(raw); end
end
end
