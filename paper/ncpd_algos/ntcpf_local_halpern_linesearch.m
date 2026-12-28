function [A,alpha,info] = ntcpf_local_halpern_linesearch(W,V,Q,P,xi)
%NTCPF_LOCAL_HALPERN_LINESEARCH Exact block-quadratic segment minimizer.
% With fixed current other factors, g(A)=.5*<A'*A,Q>-<A,P>+xi/2*||A||_F^2
% up to a constant, where Q=K'*K, P=M*K, and xi>0. W is the feasible
% ridge-HALS base output; V is the projected Halpern candidate.
%
%   A = W + alpha*(V-W), alpha = clip(-a/b,0,1),
%   a = <W*Q-P+xi*W,V-W>, b = <(V-W)*Q,V-W>+xi*||V-W||_F^2.
%
% The scaled coefficient calculation avoids overflow in norm squares and
% products when the candidate contains exceptionally large entries. If
% arithmetic is unusable, safely return W and record a numerical fallback.
% For a nonzero accepted step, independently check the actual rounded
% displacement against the same quadratic model (never another MTTKRP).
% The check is conservative in floating point; it is not a certified
% error bound on the full objective. In exact arithmetic the minimizer
% guarantees g(W)-g(A)>=xi/2*||A-W||_F^2.

if ~isnumeric(xi)||~isscalar(xi)||~isreal(xi)||~isfinite(xi)||xi<=0
    error('NTCPF:LocalLinesearchRidge','Local Halpern line search requires finite xi>0.');
end
if ~isequal(size(W),size(V),size(P)) || ~isequal(size(Q),[size(W,2),size(W,2)])
    error('NTCPF:LocalLinesearchDimensions','The local quadratic and factor dimensions differ.');
end
if ~isreal(W)||any(~isfinite(W(:)))||any(W(:)<0)
    % Same identifier as the current block solver's invalid base handling.
    error('halpernstep:InvalidBaseOutput','HALS base must be finite, real and nonnegative.');
end
A=W; alpha=0;
info=struct('reason','non_descent','numerical_fallback',false,'no_direction',false);
if ~isreal(V)||any(~isfinite(V(:)))||any(V(:)<0)
    info=numeric_fallback(info,'invalid_candidate'); return;
end
if ~isreal(Q)||~isreal(P)||any(~isfinite(Q(:)))||any(~isfinite(P(:)))
    info=numeric_fallback(info,'nonfinite_quadratic_data'); return;
end
D=V-W;
scale=max(abs(D(:)));
if scale==0
    info.reason='zero_direction'; info.no_direction=true; return;
elseif ~isfinite(scale)
    info=numeric_fallback(info,'nonfinite_direction'); return;
end
% Do not insert xi into Q's diagonal before multiplication. Keeping this
% term separate preserves small ridge contributions whenever representable.
G=(W*Q-P)+xi*W;
if any(~isfinite(G(:)))
    info=numeric_fallback(info,'nonfinite_gradient'); return;
end
Gscale=max(abs(G(:)));
if Gscale==0
    return;
end
Ds=D/scale;
Gn=G/Gscale;
au=sum(Gn(:).*Ds(:));
if ~isfinite(au)
    info=numeric_fallback(info,'nonfinite_linear_coefficient'); return;
end
if au>=0, return; end
[bu,Hscale,ok]=curvature_scaled(Ds,Q,xi);
if ~ok
    info=numeric_fallback(info,'nonpositive_or_nonfinite_curvature'); return;
end
% -a/b = (-au)*Gscale/(bu*Hscale*scale). Compute its product quotient
% with binary exponents, not a potentially overflowing raw denominator.
ratio=positive_ratio(-au,Gscale,bu,Hscale,scale);
if isnan(ratio)||ratio<0
    info=numeric_fallback(info,'invalid_alpha'); return;
end
alpha0=min(1,ratio);
if alpha0==0
    info=numeric_fallback(info,'step_underflow'); return;
end
if alpha0==1
    trial=V;
    % The actual displacement is D, so the already computed coefficients
    % apply without recomputation. ratio>=1 here, implying descent.
    actual_ratio=ratio;
else
    trial=W+alpha0*D;
    if any(~isfinite(trial(:)))||any(trial(:)<0)
        info=numeric_fallback(info,'invalid_rounded_trial'); return;
    end
    E=trial-W;
    es=max(abs(E(:)));
    if es==0
        info=numeric_fallback(info,'rounded_zero_step'); return;
    elseif ~isfinite(es)
        info=numeric_fallback(info,'nonfinite_rounded_direction'); return;
    end
    Es=E/es;
    aue=sum(Gn(:).*Es(:));
    if ~isfinite(aue)||aue>=0
        info=numeric_fallback(info,'rounded_non_descent'); return;
    end
    [bue,Hse,ok]=curvature_scaled(Es,Q,xi);
    if ~ok
        info=numeric_fallback(info,'rounded_nonpositive_curvature'); return;
    end
    actual_ratio=positive_ratio(-aue,Gscale,bue,Hse,es);
end
% For exact coefficients, -<G,E>/<E*(Q+xi*I),E> >= 1 at the clipped
% minimum. Check a slightly weaker, still sufficient model decrease:
% g(W)-g(W+E) >= .25*<E*(Q+xi*I),E>. A suspicious rounded step is rejected.
% This is not a tolerance that permits objective increase.
if isnan(actual_ratio)||actual_ratio<0.75
    info=numeric_fallback(info,'rounded_insufficient_decrease'); return;
end
A=trial;
alpha=alpha0;
if alpha==1, info.reason='full'; else, info.reason='partial'; end
end

function [bu,s,ok]=curvature_scaled(E,Q,xi)
H=E*Q+xi*E;
s=max(abs(H(:))); bu=NaN; ok=false;
if ~isfinite(s)||s<=0||any(~isfinite(H(:))), return; end
H=H/s;
bu=sum(H(:).*E(:));
ok=isfinite(bu)&&bu>0;
end

function z=positive_ratio(a,b,c,d,e)
% a*b/(c*d*e) for strictly positive finite inputs; intermediate mantissas
% and exponents are bounded. Overflow in the result gives Inf, which is
% safely clipped to one by the caller. Underflow gives zero (base fallback).
if any(~isfinite([a,b,c,d,e]))||any([a,b,c,d,e]<=0)
    z=NaN; return;
end
[fa,ea]=log2(a); [fb,eb]=log2(b);
[fc,ec]=log2(c); [fd,ed]=log2(d); [fe,ee]=log2(e);
z=pow2((fa*fb)/(fc*fd*fe),ea+eb-ec-ed-ee);
end

function result=numeric_fallback(info,reason)
result=info; result.reason=reason; result.numerical_fallback=true;
end
