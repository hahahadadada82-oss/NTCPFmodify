function report = r4a_check_core()
%R4A_CHECK_CORE Whole-vector formula, history, naming and feasibility checks.
% Requires only the repository, not Tensorlab or the compiled external MEX.
r4a_setup();
ids=r4a_method_ids();
assert(numel(ids)==38 && numel(unique(ids))==38,'R4A:Check','Expected thirty-eight distinct configurations.');
assert(~any(contains(ids,'-HC')),'R4A:Check','HC must not enter the requested experiment.');
anchor=[2;1;3;4;1.5;0.1];
previous_base=[0.7;0.9;0.4;0.2;0.8;0.6];
previous=[0.8;1.3;1.1;0.4;1;0.7];
base=[1.1;0.1;0.7;2;0.2;1.4];
expected_gamma=norm(previous-previous_base)/(norm(previous-previous_base)+norm(base-previous));
variants=0; plain=0;
for j=1:numel(ids)
    spec=r4a_method_spec(ids{j});
    [actual,info]=r4a_transform(3,anchor,previous,base,previous_base,spec);
    assert(all(isfinite(actual)) && all(actual>=0),'R4A:Check','Invalid transformed point.');
    if spec.is_halpern
        variants=variants+1;
        assert(abs(info.gamma-expected_gamma)<32*eps,'R4A:Check', ...
            'Gamma must use the norms of the complete stacked variables.');
        [coefficient,projected]=halpernstep(3,anchor,previous_base,previous,base, ...
            spec.stepmethod,spec.modification,spec.history);
        expected=max(0,projected+coefficient*(anchor-projected));
        assert(norm(actual-expected)<=64*eps*max(1,norm(expected)), ...
            'R4A:Check','Whole-vector coefficient history or final projection differs.');
        if strcmp(spec.stepmethod,'HC')
            assert(info.lambda==1/5,'R4A:Check','HC indexing changed.');
        else
            [first,initial]=r4a_transform(1,anchor,anchor,base,anchor,spec);
            assert(abs(initial.lambda-0.5)<=64*eps && initial.gamma==0 && ...
                norm(first-0.5*(anchor+base))<=64*eps*max(1,norm(first)), ...
                'R4A:Check','First-step anchor and previous-base initialization changed.');
        end
    else
        plain=plain+1;
        assert(isequal(actual,base) && info.lambda==0,'R4A:Check','Plain engine hook must be the identity.');
    end
end
assert(variants==36 && plain==2,'R4A:Check','Expected eighteen H variants per engine.');
for engine={'GN','L-BFGS-B'}
    one=r4a_method_ids(engine{1}); assert(numel(one)==19);
    for modification={'N','E','R'}
        for history={'BF','AF'}
            spec=r4a_method_spec(strjoin({engine{1},'HC',modification{1},history{1}},'-'));
            assert(strcmp(spec.id,[engine{1},'-HC-N-BF']),'R4A:Check','HC aliases must collapse.');
        end
    end
end
spec=r4a_method_spec('GN-HFA-E-BF');
[~,zero]=r4a_transform(2,anchor,base,base,base,spec);
assert(zero.gamma==0,'R4A:Check','Zero displacements require zero gamma.');
[~,unit]=r4a_transform(2,anchor,previous,previous,previous_base,spec);
assert(unit.gamma==1 && unit.adjustment_norm==0,'R4A:Check', ...
    'A vanishing new base step cannot change the coefficient reference.');
% A native candidate is checked for finiteness before it is projected. Test
% both a roundoff-sized violation and a finite signed candidate. Each must
% be equivalent to using its feasible base, for every engine/NER/BF-AF label.
raw_base=base; raw_base(2)=-eps; raw_base(5)=-0.2;
raw_previous_base=previous_base; raw_previous_base(1)=-0.3;
for j=1:numel(ids)
    spec=r4a_method_spec(ids{j});
    [actual,projection]=r4a_transform(3,anchor,previous,raw_base,raw_previous_base,spec);
    [expected,canonical]=r4a_transform(3,anchor,previous, ...
        max(0,raw_base),max(0,raw_previous_base),spec);
    assert(isequal(actual,expected) && projection.beta==canonical.beta && ...
        projection.gamma==canonical.gamma && all(actual>=0), ...
        'R4A:Check','A signed native proposal must follow the existing projected-base formula.');
    assert(projection.native_base_projected && projection.native_base_negative_entries==2, ...
        'R4A:Check','Native projection diagnostics are missing.');
end
bad_base=base; bad_base(1)=NaN;
expect_error(@()r4a_transform(3,anchor,previous,bad_base,previous_base,spec), ...
    'R4A:NonfiniteTransform');
bad_base(1)=Inf;
expect_error(@()r4a_transform(3,anchor,previous,bad_base,previous_base,spec), ...
    'R4A:NonfiniteTransform');
bad_previous=previous; bad_previous(1)=-eps;
expect_error(@()r4a_transform(3,anchor,bad_previous,base,previous_base,spec), ...
    'R4A:TransformInput');
report=struct('passed',true,'configurations',numel(ids),'native_baselines',plain, ...
    'halpern_variants',variants,'projected_native_configurations',numel(ids), ...
    'nonfinite_candidates_rejected',true, ...
    'gamma_rule','whole-vector previous correction budget');
fprintf('Core whole-variable checks passed: 2 baselines + 36 Halpern variants (no HC runs).\n');
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch exception
    caught=strcmp(exception.identifier,identifier);
    if ~caught,rethrow(exception);end
end
assert(caught,'R4A:Check','Expected error %s was not raised.',identifier);
end
