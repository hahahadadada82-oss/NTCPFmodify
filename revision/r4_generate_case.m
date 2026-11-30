function [Y,Utrue,meta] = r4_generate_case(spec,seed,normalize_data)
% Dense MATLAB implementation of the archived synthetic data construction.
% Noise distributions are explicit: half-normal in old dense classes,
% signed Gaussian in old sparse classes. Signed data are not clipped.
if nargin<3, normalize_data=true; end
rng(seed,'twister');
dims=spec.dims; r=spec.rank;
assert(numel(dims)==3 && all(dims>=r),'Require three dimensions at least as large as rank.');
Utrue=cell(1,3);
for n=1:3
    if strcmp(spec.kind,'sparse')
        A=10*rand(dims(n),r);
        A(rand(dims(n),r)<spec.zero_fraction)=0;
        % A zero column is not regenerated: this matches the archived model.
    else
        A=collinear_factor(dims(n),r,spec.collinearity);
    end
    Utrue{n}=A;
end
Z=tensorForm(dims,Utrue{1},Utrue{2},Utrue{3});
Y=Z;
stage_ratios=zeros(1,2);
for j=1:2
    ell=spec.noise_levels(j);
    if ell==0, continue; end
    assert(ell>0 && ell<100,'Noise level must lie in [0,100).');
    N=randn(dims);
    if strcmp(spec.noise_distribution,'half-normal')
        N=abs(N);
    elseif ~strcmp(spec.noise_distribution,'gaussian')
        error('r4_generate_case:Noise','Unknown noise distribution.');
    end
    if j==2, N=N.*Y; end
    a=sqrt(ell/(100-ell));
    if norm(N(:))>0
        E=a*norm(Y(:))/norm(N(:))*N;
        stage_ratios(j)=norm(E(:))/max(norm(Y(:)),realmin);
        Y=Y+E;
    end
end
meta.seed=seed; meta.spec=spec;
meta.raw_data_norm=norm(Y(:));
meta.relative_noise=norm(Y(:)-Z(:))/max(norm(Z(:)),realmin);
meta.stage_relative_noise=stage_ratios;
meta.normalized=normalize_data;
meta.collinearity=zeros(3,3); % [mean,minimum,maximum] of ALL valid pairs
meta.zero_fraction=zeros(1,3);
for n=1:3
    meta.collinearity(n,:)=cosine_summary(Utrue{n});
    meta.zero_fraction(n)=mean(Utrue{n}(:)==0);
end
if normalize_data
    scale=max(meta.raw_data_norm,realmin);
    Y=Y/scale;
    for n=1:3, Utrue{n}=Utrue{n}/scale^(1/3); end
else
    scale=1;
end
meta.data_scale=scale;
meta.min_observation=min(Y(:));
end

function A=collinear_factor(n,r,target)
if r==1, A=abs(randn(n,1)); A=A/norm(A); return; end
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
    stats=cosine_summary(trial); c=stats(1);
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

function s=cosine_summary(A)
len=sqrt(sum(A.^2,1)); good=len>0;
C=normalize_columns(A(:,good)); G=C'*C;
v=G(triu(true(size(G)),1));
if isempty(v), s=[0,0,0]; else, s=[mean(v),min(v),max(v)]; end
end
