function [Y,Utrue,meta] = r4_generate_case(spec,seed,normalize_data)
% Synthetic nonnegative CP factors: explicit pairwise or archived mean cosine.
% A missing spec.collinearity_mode retains the archived mean construction.
% Noise distributions are explicit: half-normal in old dense classes,
% signed Gaussian in old sparse classes. Signed data are not clipped.
if nargin<3, normalize_data=true; end
rng(seed,'twister');
dims=spec.dims; r=spec.rank;
assert(numel(dims)==3 && all(dims>=r),'Require three dimensions at least as large as rank.');
mode=r4_collinearity_mode(spec);
Utrue=cell(1,3);
for n=1:3
    if strcmpi(spec.kind,'sparse')
        A=10*rand(dims(n),r);
        A(rand(dims(n),r)<spec.zero_fraction)=0;
        % A zero column is not regenerated: this matches the archived model.
    else
        factor_mode=mode;
        if strcmp(factor_mode,'not_applicable'), factor_mode='mean'; end
        A=r4_collinear_factor(dims(n),r,spec.collinearity,factor_mode);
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
meta.collinearity_mode=mode;
meta.collinearity_max_abs_error=NaN(1,3); % max individual-pair deviation from target
meta.factor_condition=NaN(1,3); % condition number of each column-normalized factor
switch mode
    case 'pairwise'
        meta.collinearity_definition='Prescribed uncentered cosine for every distinct ground-truth factor-column pair.';
        meta.factor_generator='nonnegative_disjoint_support_Q_times_symmetric_gram_root_v1';
    case 'mean'
        meta.collinearity_definition='Mean uncentered cosine of all distinct ground-truth factor-column pairs.';
        meta.factor_generator='archived_mean_cosine_bisection_v1';
    otherwise
        meta.collinearity_definition='No controlled column-cosine target (sparse or rank-one case).';
        meta.factor_generator='archived_uncontrolled_v1';
end
meta.zero_fraction=zeros(1,3);
for n=1:3
    meta.collinearity(n,:)=cosine_summary(Utrue{n});
    if ~strcmp(mode,'not_applicable')
        meta.collinearity_max_abs_error(n)=max(abs(meta.collinearity(n,2:3)-spec.collinearity));
    end
    if any(sum(Utrue{n}.^2,1)==0)
        meta.factor_condition(n)=Inf;
    else
        meta.factor_condition(n)=cond(normalize_columns(Utrue{n}));
    end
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

function A=normalize_columns(A)
A=bsxfun(@rdivide,A,max(sqrt(sum(A.^2,1)),realmin));
end

function s=cosine_summary(A)
len=sqrt(sum(A.^2,1)); good=len>0;
C=normalize_columns(A(:,good)); G=C'*C;
v=G(triu(true(size(G)),1));
if isempty(v), s=[0,0,0]; else, s=[mean(v),min(v),max(v)]; end
end
