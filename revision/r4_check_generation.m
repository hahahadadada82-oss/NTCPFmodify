function report = r4_check_generation()
%R4_CHECK_GENERATION Small scientific checks for synthetic data generation.
% No solver, MEX file, Tensorlab or Tensor Toolbox is required.
% Run from the repository root: addpath('revision'); r4_check_generation();
saved_rng=rng;
rng_guard=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
r4_setup();
spec=struct('id',1,'name','generation_check','kind','dense', ...
    'dims',[5,6,7],'rank',3,'collinearity',0.95, ...
    'collinearity_mode','pairwise','zero_fraction',0.2, ...
    'noise_levels',[0,0],'noise_distribution','half-normal');
targets=[0,0.2,0.95,0.9999];
seeds=[17,31];
max_pair_error=0;
cases_checked=0;
for c=targets
    spec.collinearity=c;
    for seed=seeds
        [Y,U,meta]=r4_generate_case(spec,seed,false);
        max_pair_error=max(max_pair_error,check_pairwise(U,meta,c));
        Z=outer_sum(U);
        assert(norm(Y(:)-Z(:))<=1e-12*max(1,norm(Z(:))), ...
            'r4_check_generation:Reconstruction', ...
            'Noiseless data disagree with an independent outer-product reconstruction.');

        % Compare the public pipeline before/after its common data scaling.
        [Yn,Un,mn]=r4_generate_case(spec,seed,true);
        max_pair_error=max(max_pair_error,check_pairwise(Un,mn,c));
        scale=mn.data_scale;
        assert(abs(norm(Yn(:))-1)<1e-12 && ...
            norm(Yn(:)-Y(:)/scale)<1e-12, ...
            'r4_check_generation:Normalization','Data normalization changed the sample.');
        for n=1:3
            expected=U{n}/scale^(1/3);
            assert(norm(Un{n}-expected,'fro')<=1e-12*max(1,norm(expected,'fro')), ...
                'r4_check_generation:Normalization','Factor scaling is inconsistent with data scaling.');
        end
        Zn=outer_sum(Un);
        assert(norm(Yn(:)-Zn(:))<1e-12, ...
            'r4_check_generation:Normalization','Normalized factors do not reconstruct normalized data.');
        cases_checked=cases_checked+1;
    end
end

% The construction must not require an additional row beyond the rank.
spec.dims=[3,3,3]; spec.collinearity=0.95;
[~,U,meta]=r4_generate_case(spec,43,false);
max_pair_error=max(max_pair_error,check_pairwise(U,meta,spec.collinearity));
cases_checked=cases_checked+1;

% Reusing a data seed produces exactly the same instance.
[Y1,U1,m1]=r4_generate_case(spec,47,false);
[Y2,U2,m2]=r4_generate_case(spec,47,false);
assert(isequal(Y1,Y2) && isequal(U1,U2) && isequaln(m1,m2), ...
    'r4_check_generation:Seed','An identical data seed did not reproduce the instance.');

% Test the noise convention independently of its recorded metadata.
spec.dims=[5,6,7]; spec.noise_levels=[3,0];
[Y,U,meta]=r4_generate_case(spec,53,false);
Z=outer_sum(U);
noise_ratio=norm(Y(:)-Z(:))/norm(Z(:));
expected_ratio=sqrt(3/97);
assert(abs(noise_ratio-expected_ratio)<1e-12 && ...
    abs(meta.relative_noise-noise_ratio)<1e-12 && ...
    abs(meta.stage_relative_noise(1)-expected_ratio)<1e-12, ...
    'r4_check_generation:Noise','The existing noise-level convention changed.');
max_pair_error=max(max_pair_error,check_pairwise(U,meta,spec.collinearity));

% Old configurations with no mode field keep their mean-cosine semantics.
spec.noise_levels=[0,0]; spec.collinearity=0.2;
legacy=rmfield(spec,'collinearity_mode');
explicit=spec; explicit.collinearity_mode='mean';
[Y1,U1,m1]=r4_generate_case(legacy,59,false);
[Y2,U2,m2]=r4_generate_case(explicit,59,false);
assert(isequal(Y1,Y2) && isequal(U1,U2) && ...
    isequal(m1.collinearity,m2.collinearity) && ...
    strcmp(m1.collinearity_mode,'mean') && strcmp(m2.collinearity_mode,'mean'), ...
    'r4_check_generation:Legacy','Missing mode no longer selects the unchanged mean generator.');
assert(all(abs(m1.collinearity(:,1)-legacy.collinearity)<1e-3), ...
    'r4_check_generation:Legacy','Legacy generation missed its mean-cosine tolerance.');

% A single column and sparse factors have no prescribed pairwise target.
rank_one=spec; rank_one.rank=1; rank_one.collinearity=0.95;
[Y,U,meta]=r4_generate_case(rank_one,61,false);
assert(strcmp(meta.collinearity_mode,'not_applicable') && ...
    all(isnan(meta.collinearity_max_abs_error)) && all(isfinite(Y(:))) && ...
    all(cellfun(@(A)all(isfinite(A(:))) && all(A(:)>=0),U)), ...
    'r4_check_generation:RankOne','Rank-one data incorrectly claim a prescribed column-pair cosine.');
sparse_spec=spec; sparse_spec.kind='sparse';
[~,~,meta]=r4_generate_case(sparse_spec,67,false);
assert(strcmp(meta.collinearity_mode,'not_applicable') && ...
    all(isnan(meta.collinearity_max_abs_error)), ...
    'r4_check_generation:Sparse','Sparse generation incorrectly claims a prescribed cosine.');

% c=1 collapses all columns, so it must not masquerade as rank-R data.
expect_error(@()r4_collinear_factor(5,3,1,'pairwise'), ...
    'r4_collinear_factor:Target');

report=struct('passed',true,'pairwise_cases',cases_checked, ...
    'max_pairwise_error',max_pair_error,'noise_ratio',noise_ratio, ...
    'normalization_checked',true,'legacy_mode_checked',true, ...
    'rank_one_checked',true,'sparse_not_applicable_checked',true, ...
    'requires_external_solvers',false);
fprintf('Generation checks passed: %d pairwise cases; max pair error %.3g.\n', ...
    cases_checked,max_pair_error);
end

function worst=check_pairwise(U,meta,target)
assert(strcmp(meta.collinearity_mode,'pairwise'), ...
    'r4_check_generation:Mode','Pairwise mode was not recorded.');
worst=0;
for n=1:3
    A=U{n};
    assert(all(isfinite(A(:))) && all(A(:)>=0), ...
        'r4_check_generation:Feasibility','A generated factor is invalid.');
    lengths=sqrt(sum(A.^2,1));
    assert(all(lengths>0),'r4_check_generation:ZeroColumn','A dense factor has a zero column.');
    V=bsxfun(@rdivide,A,lengths);
    G=V'*V;
    values=G(triu(true(size(G)),1));
    err=max(abs(values-target));
    assert(err<1e-12,'r4_check_generation:Pairwise', ...
        'An individual column-pair cosine missed its prescribed target.');
    assert(max(abs(meta.collinearity(n,:)-[mean(values),min(values),max(values)]))<1e-12 && ...
        abs(meta.collinearity_max_abs_error(n)-err)<1e-12, ...
        'r4_check_generation:Metadata','Saved cosine statistics disagree with returned factors.');
    % The expected spectrum follows from the prescribed pairwise geometry.
    % It does not depend on how the nonnegative factors were constructed.
    r=size(A,2);
    expected_condition=sqrt((1+(r-1)*target)/(1-target));
    actual_condition=cond(V);
    assert(abs(actual_condition/expected_condition-1)<1e-8 && ...
        abs(meta.factor_condition(n)/actual_condition-1)<1e-10, ...
        'r4_check_generation:Condition','Factor conditioning disagrees with the prescribed Gram matrix.');
    worst=max(worst,err);
end
end

function Z=outer_sum(U)
% Independent tensor reconstruction, without tensorForm or Khatri-Rao code.
dims=cellfun(@(A)size(A,1),U);
Z=zeros(dims);
for j=1:size(U{1},2)
    term=bsxfun(@times,reshape(U{1}(:,j),[dims(1),1,1]), ...
        reshape(U{2}(:,j),[1,dims(2),1]));
    term=bsxfun(@times,term,reshape(U{3}(:,j),[1,1,dims(3)]));
    Z=Z+term;
end
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch err
    if ~strcmp(err.identifier,identifier), rethrow(err); end
    caught=true;
end
assert(caught,'r4_check_generation:ExpectedError','Expected error %s was not raised.',identifier);
end
