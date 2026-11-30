function [tau,rho,ratios] = r4_performance_profile(costs,tau)
% Dolan--More profile. costs(p,s)=time to a COMMON target; failure=Inf.
% All-failed problems remain in the denominator. No forced terminal rho=1.
if nargin<2, tau=unique([1,logspace(0,2,250)]); end
assert(all(costs(:)>=0 | isinf(costs(:))),'Costs must be nonnegative or Inf.');
costs(~isfinite(costs))=Inf;
best=min(costs,[],2);
ratios=Inf(size(costs));
for p=1:size(costs,1)
    if isfinite(best(p)) && best(p)>0
        ratios(p,:)=costs(p,:)/best(p);
    elseif best(p)==0
        ratios(p,costs(p,:)==0)=1;
    end
end
rho=zeros(numel(tau),size(costs,2));
for k=1:numel(tau), rho(k,:)=mean(ratios<=tau(k),1); end
end
