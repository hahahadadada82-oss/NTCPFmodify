function report = r4_check_methods(include_dispatch)
%R4_CHECK_METHODS Check 23 default IDs and legacy Halpern aliases in the core.
% Formal experiments run HC-N-BF once. The tiny compatibility checks below
% still compare all six historical HC labels to verify identical updates.
% Requires MATLAB, but no external solver. Not a performance benchmark.
if nargin<1, include_dispatch=true; end
r4_setup();
ids=r4_method_ids(); specs=r4_method_specs(ids,'BF');
assert(numel(ids)==23 && numel(unique({specs.canonical_id}))==23);
assert(nnz([specs.is_halpern])==19 && nnz(strcmp({specs.family},'HC'))==1);
assert(numel(unique({specs.trajectory_id}))==23 && any(strcmp(ids,'HC-N-BF')));
assert(isequal({specs.id},ids) && isequal({specs.display_id},ids), ...
    'Default execution and display IDs must both spell out N/E/R.');
normal=[specs.is_halpern] & strcmp({specs.modification},'N');
assert(all(contains(ids(normal),'-N-')),'A default N ID omitted its modification.');
families={'HC','HA','HFA','HFB'}; histories={'BF','AF'};
modifications={'N','E','R'};
for k=1:numel(families)
    for h=1:2
        id=[families{k},'-N-',histories{h}];
        legacy_id=[families{k},'-',histories{h}];
        p=r4_method_spec(id,histories{3-h});
        assert(strcmp(p.family,families{k}) && strcmp(p.history,histories{h}));
        assert(strcmp(p.id,id) && strcmp(p.display_id,id) && ...
            strcmp(p.canonical_id,legacy_id) && ~p.legacy_alias);
        implicit=r4_method_spec(legacy_id,histories{3-h});
        assert(strcmp(implicit.id,legacy_id) && strcmp(implicit.canonical_id,legacy_id) && ...
            strcmp(implicit.display_id,id),'A legacy N alias lost its explicit display label.');
        old=r4_method_spec(families{k},histories{h});
        assert(old.legacy_alias && strcmp(old.id,families{k}) && ...
            strcmp(old.canonical_id,legacy_id) && strcmp(old.display_id,id));
    end
end
expect_error(@()r4_method_spec('HFB-XX'),'R4:UnknownMethod');
expect_error(@()r4_method_spec('GN-AF'),'R4:UnknownMethod');
expect_error(@()r4_method_specs({'HFB','HFB-N-BF'},'BF'),'R4:DuplicateMethod');
report=struct('method_ids',{ids},'parser_passed',true,'dispatch_checked',false);
report.modifications=r4_check_modifications();
if ~include_dispatch, return; end
old_rng=rng; guard=onCleanup(@()rng(old_rng)); %#ok<NASGU>
rng(355120,'twister');
truth={rand(4,2),rand(5,2),rand(3,2)};
Y=r4_reconstruct(truth); problem=r4_problem(Y,2,1e-4);
U0={rand(4,2),rand(5,2),rand(3,2)};
cfg=r4_config('smoke'); cfg.max_iters=5; cfg.max_time=Inf;
cfg.inner_iters=3; cfg.check_interval=2; cfg.trace_objective=true;
cfg.stop_tolerance=0; cfg.store_trace_factors=true;
bad=cfg; bad.halpern_safeguard=2;
expect_error(@()r4_run_block(problem,U0,bad,'HFB-N-BF'),'R4:SafeguardFlag');
cfg.halpern_safeguard=false;
expect_error(@()r4_paired_ablation(Y,U0,cfg,'HFB-N-BF'),'R4:PairedSafeguardRequired');
for guarded=[false,true]
    cfg.halpern_safeguard=guarded;
    hc_trace=[]; hc_count=0;
    for k=1:numel(families)
      for m=1:numel(modifications)
      for h=1:2
        spec=r4_method_spec([families{k},'-',modifications{m},'-',histories{h}]);
        id=spec.display_id;
        cfg.history=histories{3-h}; % explicit ID must beat this conflicting fallback
        actual=r4_run_block(problem,U0,cfg,id);
        opt=struct('U',U0{1},'V',U0{2},'W',U0{3},'xi',problem.xi, ...
            'itermax',cfg.max_iters,'timemax',Inf,'inneritermax',cfg.inner_iters, ...
            'inner_tolerance',cfg.inner_tolerance,'check_interval',cfg.check_interval, ...
            'epsilon',0,'isStore',0,'trace_objective',true,'modify',modifications{m}, ...
            'stepmethod',families{k},'projchoose',histories{h});
        [~,A,B,C,direct]=HalpernBCD(Y,problem.rank,double(guarded),opt);
        assert(norm(r4_pack(actual.factors)-r4_pack({A,B,C}))<=1e-12, ...
            'Wrapper did not execute the independently specified family/modification/history.');
        assert(actual.details.returned_iteration==cfg.max_iters && ...
            direct.returned_iteration==cfg.max_iters);
        assert(isequal(actual.details.checkpoint_iters,direct.checkpoint_iters));
        assert(isequaln(actual.details.lambda,direct.lambda), ...
            'Wrapper coefficient sequence differs from direct explicit-history call.');
        assert(isequaln(actual.details.gamma,direct.gamma));
        assert(strcmp(actual.method_spec.modification,modifications{m}) && ...
            strcmp(actual.details.modification,modifications{m}));
        assert(strcmp(actual.method_spec.gamma_rule,'previous_correction_budget_v1'));
        expected='operator'; if h==2, expected='iterate'; end
        assert(strcmp(actual.details.reference_history,expected), ...
            'Core did not receive the intended history.');
        assert(strcmp(actual.method,id) && strcmp(actual.method_history,histories{h}));
        assert(actual.metrics.finite && actual.metrics.nonnegative);
        assert(actual.halpern_safeguard==guarded && actual.details.halpern_safeguard==guarded);
        suffix='_unchecked';
        if guarded
            suffix='_safeguarded';
            assert(strcmp(actual.acceptance_mode,'halpern_periodic_safeguard'));
            before=actual.trace.F(1);
            values=[before,actual.details.checkpoint_f];
            assert(all(diff(values)<=1e-10*max(1,before)),'Checkpoint descent check failed.');
            assert(isequal(actual.details.checkpoint_iters,cfg.check_interval:cfg.check_interval:cfg.max_iters));
            assert(~actual.details.returned_is_checkpoint, ...
                'The budget must not force an extra acceptance check at a partial window.');
        else
            assert(strcmp(actual.acceptance_mode,'halpern_unchecked'));
            assert(actual.details.num_checks==0 && actual.details.num_rollbacks==0 && ...
                actual.details.reference_mttkrp==0 && actual.details.reference_time==0, ...
                'Unchecked mode unexpectedly performed reference/acceptance work.');
            assert(isempty(actual.details.checkpoint_iters));
        end
        assert(isequal(reshape(unique(actual.trace.iter),1,[]),0:actual.details.returned_iteration), ...
            'Actual outer iterates were incorrectly filtered to checkpoint times.');
        if strcmp(families{k},'HC')
            if isempty(hc_trace), hc_trace=actual.trace.x;
            else
                assert(isequal(hc_trace,actual.trace.x), ...
                    'HC changed its trajectory across N/E/R or BF/AF labels.');
            end
            hc_count=hc_count+1;
        end
        report.([matlab.lang.makeValidName(id),suffix])=r4_check_trace_factors(actual,problem,U0);
      end
      end
    end
    assert(hc_count==6);
end
report.dispatch_checked=true;
report.default_halpern_configurations=19;
report.default_HC_configurations=1;
report.compatibility_halpern_ids_checked=24;
report.HC_legacy_aliases_checked=6;
report.safeguard_protocols_checked=2;
report.passed=true;
end

function expect_error(action,identifier)
caught=false;
try
    action();
catch exception
    assert(strcmp(exception.identifier,identifier),'An unexpected error was raised.');
    caught=true;
end
assert(caught,'Invalid/duplicate method was not rejected.');
end
