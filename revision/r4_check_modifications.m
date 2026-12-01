function report = r4_check_modifications()
%R4_CHECK_MODIFICATIONS Verify the new gamma rule and coefficient-only E/R.
% Small deterministic algebra checks; no tensor/external solver is required.
r4_setup();
families={'HC','HA','HFA','HFB'};
modifications={'N','E','R'}; histories={'BF','AF'};
ids=r4_method_ids(); specs=r4_method_specs(ids);
assert(numel(ids)==23 && numel(unique({specs.canonical_id}))==23);
assert(nnz([specs.is_halpern])==19 && nnz(strcmp({specs.trajectory_id},'HC'))==1);
assert(isequal({specs.display_id},ids), ...
    'Every default execution ID must use the explicit display spelling.');
for k=1:numel(families)
    for m=1:numel(modifications)
        for q=1:numel(histories)
            id=[families{k},'-',modifications{m},'-',histories{q}];
            spec=r4_method_spec(id,histories{3-q});
            assert(strcmp(spec.family,families{k}) && ...
                strcmp(spec.modification,modifications{m}) && strcmp(spec.history,histories{q}));
            assert(strcmp(spec.gamma_rule,'previous_correction_budget_v1'));
            assert(strcmp(spec.id,id) && strcmp(spec.display_id,id));
            if strcmp(spec.family,'HC')
                % Historical HC aliases remain readable, but only HC-N-BF
                % belongs to the default formal experiment list.
                assert(strcmp(spec.trajectory_id,'HC') && any(strcmp(ids,'HC-N-BF')));
            else
                assert(any(strcmp(ids,spec.display_id)));
            end
        end
    end
end
expect_error(@()r4_method_specs({'HFA-BF','HFA-N-BF'}),'R4:DuplicateMethod');
expect_error(@()r4_method_spec('HFA-X-AF'),'R4:UnknownMethod');

anchor=[0.2,0.5]; previous_operator=[1.2,1.5];
previous_final=[1,1.3]; base=[1.6,1.4];
h=previous_final-previous_operator; s=base-previous_final;
expected_gamma=norm(h)/(norm(h)+norm(s));
coefficients=zeros(3,2,3);
for f=1:3
    family=families{f+1};
    for m=1:3
        modification=modifications{m};
        direction=0;
        if strcmp(modification,'E'), direction=1; end
        if strcmp(modification,'R'), direction=-1; end
        raw_reference=base+direction*expected_gamma*s;
        for q=1:2
            reference=previous_operator; adjusted=raw_reference;
            if q==2, reference=previous_final; adjusted=max(0,adjusted); end
            expected=independent_coefficient(family,anchor,reference,adjusted);
            [beta,returned,info]=halpernstep(4,anchor,previous_operator, ...
                previous_final,base,family,modification,histories{q});
            assert(~info.fallback && isfinite(beta));
            assert(abs(beta-expected)<1e-12);
            assert(isequal(returned,base),'Reference modification changed the actual HALS base.');
            assert(abs(info.gamma-expected_gamma)<1e-14 && info.gamma>0);
            assert(abs(info.adjustment_norm-norm(adjusted-base))<1e-14);
            assert(info.adjustment_norm<=min(norm(h),norm(s))+1e-14);
            coefficients(m,q,f)=beta;
        end
    end
end
assert(numel(unique(coefficients(:,1,3)))==3, ...
    'The nondegenerate HFB example should distinguish N, E, and R.');

% An E reference may leave the orthant: BF keeps it, AF projects it before
% coefficient evaluation. The final combination still uses the original base.
anchor2=[0.3,0.7]; previous_operator2=[1,0.4];
previous_final2=[2,0.2]; base2=[0.05,2];
h2=previous_final2-previous_operator2; s2=base2-previous_final2;
gamma2=norm(h2)/(norm(h2)+norm(s2));
raw2=base2+gamma2*s2;
assert(any(raw2<0),'The projection check requires an active negative coordinate.');
for q=1:2
    reference2=previous_operator2; adjusted2=raw2;
    if q==2, reference2=previous_final2; adjusted2=max(0,raw2); end
    expected2=independent_coefficient('HFB',anchor2,reference2,adjusted2);
    [beta2,returned2,info2]=halpernstep(5,anchor2,previous_operator2, ...
        previous_final2,base2,'HFB','E',histories{q});
    assert(~info2.fallback && abs(beta2-expected2)<1e-12 && isequal(returned2,base2));
end

% HC deliberately ignores both coefficient-reference choices.
for m=1:3
    for q=1:2
        [beta,returned,info]=halpernstep(4,anchor,previous_operator, ...
            previous_final,base,'HC',modifications{m},histories{q});
        assert(beta==1/6 && isequal(returned,base));
        assert(~info.coefficient_reference_used && info.adjustment_norm==0);
    end
end

% Zero history correction makes all three references coincide. Both zero
% differences use gamma=0; zero current step alone creates no adjustment.
[~,~,none]=halpernstep(1,anchor,anchor,anchor,base,'HFB','E','BF');
assert(none.gamma==0 && none.adjustment_norm==0);
[beta,~,zero]=halpernstep(1,anchor,anchor,anchor,anchor,'HFB','E','AF');
assert(beta==0 && zero.gamma==0 && zero.fallback);
[~,~,zero_step]=halpernstep(2,anchor,previous_operator,previous_final, ...
    previous_final,'HFB','E','BF');
assert(zero_step.gamma==1 && zero_step.adjustment_norm==0);

% Each unscaled norm is beyond double range, but gamma is a finite ratio.
huge=1e308*ones(2,2); zeros2=zeros(2,2);
[beta,returned,large]=halpernstep(2,zeros2,zeros2,huge,zeros2,'HFB','R','BF');
assert(large.gamma==0.5 && isfinite(beta) && ~large.fallback);
assert(isequal(returned,zeros2));

% E/R result labels require proof that the new rule was actually recorded.
cfg=struct('methods',{{'HFA-E-BF'}},'history','BF','halpern_safeguard',false);
saved=struct('method','HFA-E-BF','halpern_safeguard',false, ...
    'acceptance_mode','halpern_unchecked');
failed=false;
try, rr2_result_method(saved,cfg); catch, failed=true; end
assert(failed,'Unverified E/R metadata was accepted.');
saved.method_spec=r4_method_spec(saved.method);
[~,~,protocol]=rr2_result_method(saved,cfg);
assert(protocol.modification_verified_from_saved_metadata);

report=struct('passed',true,'configuration_count',numel(ids), ...
    'gamma_rule','previous_correction_budget_v1','nonzero_gamma',expected_gamma, ...
    'coefficients_N_E_R',coefficients,'HC_default_configurations',1, ...
    'HC_legacy_aliases_checked',6, ...
    'HC_distinct_trajectories',1,'overflow_ratio_passed',true);
end

function beta=independent_coefficient(family,anchor,reference,adjusted)
% Algebraically reduced expressions provide an independent check on phi.
a=adjusted-anchor; g=reference-anchor; d=a-g;
switch family
    case 'HA', beta=sum(d(:).^2)/(2*sum(a(:).*d(:)));
    case 'HFA', beta=sum(a(:).*d(:))/(2*sum(a(:).^2));
    case 'HFB'
        beta=(sum(a(:).^2)-sum(g(:).^2))/(2*sum(a(:).*(a(:)+g(:))));
end
end

function expect_error(action,identifier)
caught=false;
try, action(); catch exception
    assert(strcmp(exception.identifier,identifier),'An unexpected error was raised.');
    caught=true;
end
assert(caught,'Invalid or duplicate configuration was not rejected.');
end
