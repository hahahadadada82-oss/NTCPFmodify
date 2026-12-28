function [time,index] = r4_time_to_kkt(result,tolerance,time_budget)
%R4_TIME_TO_KKT First ONLINE accepted-point KKT hit inside the time budget.
% Independent final validation in result.metrics is deliberately not used:
% it was computed after the timed solve and cannot establish an earlier hit.
assert(isscalar(tolerance) && isfinite(tolerance) && tolerance>0, ...
    'KKT target must be positive and finite.');
assert(isscalar(time_budget) && ~isnan(time_budget) && time_budget>=0, ...
    'Time budget must be nonnegative.');
assert(isfield(result,'trace') && all(isfield(result.trace,{'t','kkt_rel'})), ...
    'Online KKT histories are required.');
t=result.trace.t(:); values=result.trace.kkt_rel(:);
assert(numel(t)==numel(values),'KKT values and timestamps differ.');
accepted=true(size(t));
if isfield(result.trace,'is_accepted'), accepted=logical(result.trace.is_accepted(:)); end
assert(numel(accepted)==numel(t),'Accepted-point metadata and timestamps differ.');
index=find(accepted & isfinite(t) & t>=0 & t<=time_budget & ...
    isfinite(values) & values>=0 & values<=tolerance,1);
time=Inf;
if ~isempty(index), time=t(index); end
end
