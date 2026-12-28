function [A,alpha,info] = ntcpf_local_halpern_budget(X,W,V,Q,P,xi,theta)
%NTCPF_LOCAL_HALPERN_BUDGET Largest segment step retaining base descent.
% g(A) = .5*<A'*A,Q>-<A,P>+.5*xi*||A||_F^2, up to a constant.
% X: actual block before HALS. W: feasible HALS output. V: projected
% Halpern candidate. Q,P belong to the CURRENT fixed-other-factor block.
% In exact arithmetic and with exact nonnegative Delta=g(X)-g(W),
%
%   A=W+alpha*(V-W),   0<=alpha<=1,
%   g(A)-g(W) <= (1-theta)*Delta,   0<theta<=1.
%
% Coefficients and discriminant are held as binary mantissa/exponent
% pairs. This avoids overflowing a^2 or the quadratic for a huge V.
% Objective differences are computed from displacements, not subtraction
% of two potentially huge objective values. The actual rounded output is
% checked against a conservatively reduced budget, using the same P,Q.
% This is a numerical safeguard, not a certified floating-point theorem.
% No MTTKRP or extra reference sweep is performed.

if ~isnumeric(xi)||~isscalar(xi)||~isreal(xi)||~isfinite(xi)||xi<=0
    error('NTCPF:LocalLinesearchRidge','Local Halpern budget requires finite xi>0.');
end
if ~isnumeric(theta)||~isscalar(theta)||~isreal(theta)||~isfinite(theta)||theta<=0||theta>1
    error('NTCPF:LocalBudgetTheta','Local budget requires 0<theta<=1.');
end
if ~isequal(size(X),size(W),size(V),size(P)) || ~isequal(size(Q),[size(W,2),size(W,2)])
    error('NTCPF:LocalLinesearchDimensions','The local quadratic and factor dimensions differ.');
end
if ~feasible(W)
    error('halpernstep:InvalidBaseOutput','HALS base must be finite, real and nonnegative.');
end
A=W; alpha=0;
info=struct('reason','non_descent','numerical_fallback',false,'no_direction',false);
if ~feasible(X)||~feasible(V)
    info=fallback(info,'invalid_candidate'); return;
end
if ~isreal(Q)||~isreal(P)||any(~isfinite(Q(:)))||any(~isfinite(P(:)))
    info=fallback(info,'nonfinite_quadratic_data'); return;
end
D=V-W;
if all(D(:)==0)
    info.reason='zero_direction'; info.no_direction=true; return;
end
G=(W*Q-P)+xi*W;
if any(~isfinite(G(:)))||any(~isfinite(D(:)))
    info=fallback(info,'nonfinite_gradient_or_direction'); return;
end
gs=max(abs(G(:)));
tol=64*double(eps(class(W)));
% Common finite double factors fit comfortably inside this envelope. The
% ordinary path avoids dozens of tiny mantissa/exponent operations; the
% scaled path below is reserved for extreme data or suspicious arithmetic.
E0=X-W;
scales=[max(abs(D(:))),max(abs(E0(:))),gs,max(abs(Q(:))),double(xi)];
nonzero_scales=scales(scales>0);
if isa(W,'double')&&all(isfinite(scales))&&...
        all(nonzero_scales>=1e-40&nonzero_scales<=1e40)
    [fast_A,fast_alpha,fast_info,handled]=ordinary_budget(E0,W,V,D,G,Q,xi,theta,tol,info);
    if handled, A=fast_A; alpha=fast_alpha; info=fast_info; return; end
end
Gn=G;
if gs>0, Gn=G/gs; end
% eps guard is a conservative buffer for ordinary arithmetic, not an
% independently certified interval bound. Absolute-term accumulation
% avoids treating a tiny cancellation as a sizeable descent budget.
[ax,qx,mx,ok]=coefficients(X-W,Gn,gs,Q,xi);
if ~ok
    info=fallback(info,'invalid_base_quadratic'); return;
end
delta=pair_add(ax,qx);
delta_margin=pair_mul([tol,0],mx);
if pair_sign(pair_add(delta,delta_margin))<0
    info=fallback(info,'negative_base_descent'); return;
end
delta_lower=pair_add(delta,pair_neg(delta_margin));
if pair_sign(delta_lower)<0, delta_lower=[0,0]; end
budget=pair_mul(pair_scalar(1-double(theta)),delta_lower);
[a,q,~,ok]=coefficients(D,Gn,gs,Q,xi);
if ~ok || pair_sign(q)<=0
    info=fallback(info,'nonpositive_or_nonfinite_curvature'); return;
end

% With q=b/2, solve a*alpha+q*alpha^2 <= budget.
% First try alpha=1. If the upper bound falls inside [0,1], use a
% sign-dependent root formula to avoid catastrophic cancellation.
if pair_sign(pair_add(pair_add(a,q),pair_neg(budget)))<=0
    trial_alpha=1;
elseif pair_sign(a)>=0 && pair_sign(budget)==0
    return;
else
    disc=pair_add(pair_mul(a,a),pair_mul([.5,3],pair_mul(q,budget)));
    root=pair_sqrt(disc);
    if pair_sign(a)>=0
        num=pair_mul([.5,2],budget);
        den=pair_add(a,root);
    else
        num=pair_add(root,pair_neg(a));
        den=pair_mul([.5,2],q);
    end
    if pair_sign(num)<=0||pair_sign(den)<=0
        info=fallback(info,'invalid_alpha'); return;
    end
    trial_alpha=min(1,pow2(num(1)/den(1),num(2)-den(2)));
end
if ~isfinite(trial_alpha)||trial_alpha<=0
    info=fallback(info,'step_underflow'); return;
end

% Check the ACTUAL rounded step, rather than the ideal alpha*D. A root
% exactly on the boundary may miss by a few ulps; retry slightly inside
% the interval first, then backtrack. W is always a safe base fallback
% in exact arithmetic. Numerical failures are counted only for alpha=0.
for attempt=1:12
    if trial_alpha==1
        trial=V;
    else
        trial=W+trial_alpha*D;
    end
    if feasible(trial)
        E=trial-W;
        if all(E(:)==0)
            info=fallback(info,'rounded_zero_step'); return;
        end
        [ae,qe,me,ok]=coefficients(E,Gn,gs,Q,xi);
        if ok
            upper_change=pair_add(pair_add(ae,qe),pair_mul([tol,0],me));
            if pair_sign(pair_add(upper_change,pair_neg(budget)))<=0
                A=trial; alpha=trial_alpha;
                if alpha==1, info.reason='full'; else, info.reason='partial'; end
                return;
            end
        end
    end
    if attempt==1
        trial_alpha=trial_alpha*(1-1024*tol);
    else
        trial_alpha=trial_alpha/2;
    end
    if trial_alpha<=0 || ~isfinite(trial_alpha), break; end
end
info=fallback(info,'rounded_budget_check');
end

function [A,alpha,info,handled]=ordinary_budget(E0,W,V,D,G,Q,xi,theta,tol,info)
% Finite fast path with the very same reduced budget and verification.
A=W; alpha=0; handled=false;
[ax,qx,mx,ok]=ordinary_coefficients(E0,G,Q,xi);
if ~ok, return; end
delta=ax+qx; delta_margin=tol*mx;
if any(~isfinite([delta,delta_margin])), return; end
if delta+delta_margin<0
    handled=true; info=fallback(info,'negative_base_descent'); return;
end
budget=(1-theta)*max(0,delta-delta_margin);
[a,q,m,ok]=ordinary_coefficients(D,G,Q,xi);
if ~ok||q<=0, return; end
if a+q<=budget
    trial_alpha=1;
elseif a>=0&&budget==0
    handled=true; return;
else
    common=max([abs(a),q,budget]);
    an=a/common; qn=q/common; cn=budget/common;
    if qn==0||(budget>0&&cn==0), return; end
    disc=hypot(an,2*sqrt(qn)*sqrt(cn));
    if an>=0
        trial_alpha=min(1,2*cn/(an+disc));
    else
        trial_alpha=min(1,(disc-an)/(2*qn));
    end
end
if ~isfinite(trial_alpha)||trial_alpha<=0, return; end
for attempt=1:12
    if trial_alpha==1
        trial=V; ae=a; qe=q; me=m; valid=true;
    else
        trial=W+trial_alpha*D;
        valid=feasible(trial);
        if valid
            E=trial-W;
            if all(E(:)==0), return; end
            [ae,qe,me,valid]=ordinary_coefficients(E,G,Q,xi);
        end
    end
    if valid
        upper_change=ae+qe+tol*me;
        if isfinite(upper_change)&&upper_change<=budget
            A=trial; alpha=trial_alpha; handled=true;
            if alpha==1, info.reason='full'; else, info.reason='partial'; end
            return;
        end
    end
    if attempt==1
        trial_alpha=trial_alpha*(1-1024*tol);
    else
        trial_alpha=trial_alpha/2;
    end
    if trial_alpha<=0||~isfinite(trial_alpha), break; end
end
% Retry with independently scaled arithmetic before a final fallback.
end

function [a,q,m,ok]=ordinary_coefficients(E,G,Q,xi)
a=0; q=0; m=0; ok=false;
if any(~isfinite(E(:))), return; end
if all(E(:)==0), ok=true; return; end
H=E*Q+xi*E;
u=G(:).*E(:); v=H(:).*E(:);
a=sum(u); q=.5*sum(v); m=sum(abs(u))+.5*sum(abs(v));
ok=all(isfinite([a,q,m]))&&q>0;
end

function yes=feasible(X)
yes=isreal(X)&&all(isfinite(X(:)))&&all(X(:)>=0);
end

function [a,q,m,ok]=coefficients(E,Gn,gs,Q,xi)
% Return binary pairs for <G,E>, .5*<E*(Q+xi I),E> and a
% roundoff-scale estimate made from the sums of absolute terms.
a=[0,0]; q=a; m=a; ok=false;
es=max(abs(E(:)));
if ~isfinite(es)||any(~isfinite(E(:))), return; end
if es==0, ok=true; return; end
Es=E/es;
H=Es*Q+xi*Es;
hs=max(abs(H(:)));
if ~isfinite(hs)||hs<=0||any(~isfinite(H(:))), return; end
H=H/hs;
u=Gn(:).*Es(:);
v=H(:).*Es(:);
au=sum(u); qu=sum(v);
amu=sum(abs(u)); qmu=sum(abs(v));
if any(~isfinite([au,qu,amu,qmu]))||qu<=0, return; end
a=pair_product([double(au),double(gs),double(es)]);
q=pair_product([.5,double(qu),double(hs),double(es),double(es)]);
ma=pair_product([double(amu),double(gs),double(es)]);
mq=pair_product([.5,double(qmu),double(hs),double(es),double(es)]);
m=pair_add(ma,mq);
ok=true;
end

function y=pair_product(x)
y=[.5,1];
for j=1:numel(x), y=pair_mul(y,pair_scalar(x(j))); end
end

function y=pair_scalar(x)
if x==0, y=[0,0]; return; end
[m,e]=log2(abs(double(x)));
y=[sign(x)*m,e];
end

function y=pair_normalize(m,e)
y=pair_scalar(m);
if y(1)~=0, y(2)=y(2)+e; end
end

function y=pair_mul(x,z)
if x(1)==0||z(1)==0, y=[0,0]; return; end
y=pair_normalize(x(1)*z(1),x(2)+z(2));
end

function y=pair_add(x,z)
if x(1)==0, y=z; return; end
if z(1)==0, y=x; return; end
e=max(x(2),z(2));
y=pair_normalize(pow2(x(1),x(2)-e)+pow2(z(1),z(2)-e),e);
end

function y=pair_neg(x)
y=x; y(1)=-x(1);
end

function s=pair_sign(x)
s=sign(x(1));
end

function y=pair_sqrt(x)
if x(1)==0, y=[0,0]; return; end
% Make exponent even, then sqrt the bounded mantissa.
e=floor(x(2)/2);
y=pair_normalize(sqrt(pow2(x(1),x(2)-2*e)),e);
end

function result=fallback(info,reason)
result=info; result.reason=reason; result.numerical_fallback=true;
end
