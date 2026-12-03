function endpoint = ntcpf_budget_endpoint(previous,factors,time,iteration,index,fit,F,kkt,budget)
%NTCPF_BUDGET_ENDPOINT Retain one actual factor tuple within the time budget.
% Called only for already accepted, monitored points. It performs no tensor,
% objective, gradient, stopping or acceptance calculation. A late terminal
% point never replaces the latest in-budget state. Scalar metadata use the
% exact timestamp and index of the corresponding saved online trace record.
if nargin==0 || isempty(previous)
    endpoint=struct('valid',false,'factors',{{}},'time',NaN, ...
        'iteration',NaN,'trace_index',NaN,'fit',NaN,'F',NaN,'kkt_rel',NaN);
else
    endpoint=previous;
end
if nargin==0, return; end
if ~(isfinite(time) && time>=0 && time<=budget), return; end
valid=iscell(factors) && ~isempty(factors) && ...
    isfinite(fit) && fit>=0 && isfinite(F) && F>=0 && isfinite(kkt) && kkt>=0;
if valid
    for n=1:numel(factors)
        A=factors{n};
        valid=valid && isnumeric(A) && isreal(A) && all(isfinite(A(:))) && all(A(:)>=0);
    end
end
endpoint=struct('valid',valid,'factors',{factors},'time',time, ...
    'iteration',iteration,'trace_index',index,'fit',fit,'F',F,'kkt_rel',kkt);
end
