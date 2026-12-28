function A = r4_collinear_factor(n,r,target,mode)
%R4_COLLINEAR_FACTOR Nonnegative factors with controlled column cosines.
% 'pairwise': every distinct column pair has cosine target, to roundoff.
% 'mean': archived bisection construction (mean cosine within 1e-3).
% No reseeding occurs here; the case generator owns the random stream.
if nargin<4 || isempty(mode), mode='mean'; end
validateattributes(n,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(r,{'numeric'},{'real','finite','scalar','integer','positive'});
assert(n>=r,'r4_collinear_factor:Dimensions','Require n>=rank.');
assert((ischar(mode) && isrow(mode)) || (isstring(mode) && isscalar(mode)), ...
    'r4_collinear_factor:Mode','mode must be mean or pairwise.');
mode=lower(strtrim(char(mode)));
assert(any(strcmp(mode,{'mean','pairwise'})), ...
    'r4_collinear_factor:Mode','mode must be mean or pairwise.');
if r==1
    % There are no distinct column pairs; preserve the archived rank-one draw.
    A=abs(randn(n,1)); A=A/norm(A); return;
end
valid_target=isnumeric(target) && isscalar(target) && isreal(target) && ...
    isfinite(target) && target>=0 && target<=1;
assert(valid_target,'r4_collinear_factor:Target','The cosine target must lie in [0,1].');
if strcmp(mode,'mean')
    A=mean_factor(n,r,target);
    return;
end
assert(target<1,'r4_collinear_factor:Target', ...
    'Pairwise cosine must be <1 for rank>1; c=1 makes all factor columns coincide.');

% Construct a nonnegative orthonormal Q by assigning every row to exactly
% one of r nonempty support groups. Random row placement avoids fixed blocks.
Q=zeros(n,r);
rows=randperm(n);
groups=mod(0:n-1,r)+1;
Q(sub2ind([n,r],rows(:),groups(:)))=abs(randn(n,1))+0.1;
Q=normalize_columns(Q);

% H is the nonnegative symmetric square root of G=(1-c)I+c*ones(r).
% b=c/(d+a) is algebraically (d-a)/r, without small-c cancellation.
a=sqrt(1-target);
d=sqrt(1+(r-1)*target);
b=target/(d+a);
H=a*eye(r)+b*ones(r);
A=Q*H;

% Verify the advertised condition on EVERY pair, not just on the mean.
V=normalize_columns(A); G=V'*V;
values=G(triu(true(r),1));
tol=max(1e-12,100*eps*r);
assert(all(isfinite(A(:))) && all(A(:)>=0) && ...
    max(abs(values-target))<=tol, ...
    'r4_collinear_factor:Accuracy','The nonnegative pairwise-cosine construction failed its numerical check.');
end

function A=mean_factor(n,r,target)
% Preserve the original draws and bisection for explicit/archived mean mode.
B=zeros(n,r);
for j=1:r
    lo=max(1,round((j-1)*n/r)+1);
    hi=min(n,max(lo,round(j*n/r)));
    B(lo:hi,j)=abs(randn(hi-lo+1,1))+0.1;
end
B=normalize_columns(B);
C=normalize_columns(repmat(abs(randn(n,1))+0.5,1,r)+0.1*abs(randn(n,r)));
lo=0; hi=1; A=B; best=inf;
for k=1:50
    w=(lo+hi)/2;
    trial=normalize_columns((1-w)*B+w*C);
    V=normalize_columns(trial); G=V'*V;
    c=mean(G(triu(true(size(G)),1)));
    if abs(c-target)<best, A=trial; best=abs(c-target); end
    if best<1e-3, break; end
    if c<target, lo=w; else, hi=w; end
end
if best>=1e-3
    error('r4_generate_case:Collinearity', ...
        'Target %.4g unattainable to 1e-3 (error %.3g); do not silently relabel data.',target,best);
end
end

function A=normalize_columns(A)
A=bsxfun(@rdivide,A,max(sqrt(sum(A.^2,1)),realmin));
end
