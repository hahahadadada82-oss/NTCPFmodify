function report = r4_check_methods(include_dispatch)
%R4_CHECK_METHODS Check the twelve IDs and actual BF/AF dispatch on a tiny CP problem.
% Requires MATLAB, but no external solver. Not a performance benchmark.
if nargin<1, include_dispatch=true; end
r4_setup();
ids=r4_method_ids(); specs=r4_method_specs(ids,'BF');
assert(numel(ids)==12 && numel(unique({specs.canonical_id}))==12);
families={'HC','HA','HFA','HFB'}; histories={'BF','AF'};
for k=1:numel(families)
    for h=1:2
        id=[families{k},'-',histories{h}];
        p=r4_method_spec(id,histories{3-h});
        assert(strcmp(p.family,families{k}) && strcmp(p.history,histories{h}));
        assert(strcmp(p.id,id) && strcmp(p.canonical_id,id) && ~p.legacy_alias);
        old=r4_method_spec(families{k},histories{h});
        assert(old.legacy_alias && strcmp(old.id,families{k}) && strcmp(old.canonical_id,id));
    end
end
expect_error(@()r4_method_spec('HFB-XX'),'R4:UnknownMethod');
expect_error(@()r4_method_spec('GN-AF'),'R4:UnknownMethod');
expect_error(@()r4_method_specs({'HFB','HFB-BF'},'BF'),'R4:DuplicateMethod');
report=struct('method_ids',{ids},'parser_passed',true,'dispatch_checked',false);
if ~include_dispatch, return; end
old_rng=rng; guard=onCleanup(@()rng(old_rng)); %#ok<NASGU>
rng(355120,'twister');
truth={rand(4,2),rand(5,2),rand(3,2)};
Y=r4_reconstruct(truth); problem=r4_problem(Y,2,1e-4);
U0={rand(4,2),rand(5,2),rand(3,2)};
cfg=r4_config('smoke'); cfg.max_iters=6; cfg.max_time=Inf;
cfg.inner_iters=3; cfg.check_interval=2; cfg.trace_objective=true;
cfg.stop_tolerance=0; cfg.store_trace_factors=true;
bad=cfg; bad.halpern_safeguard=2;
expect_error(@()r4_run_block(problem,U0,bad,'HFB-BF'),'R4:SafeguardFlag');
cfg.halpern_safeguard=false;
expect_error(@()r4_paired_ablation(Y,U0,cfg,'HFB-BF'),'R4:PairedSafeguardRequired');
for guarded=[false,true]
    cfg.halpern_safeguard=guarded;
    for k=1:numel(families)
      for h=1:2
        id=[families{k},'-',histories{h}];
        cfg.history=histories{3-h}; % explicit ID must beat this conflicting fallback
        actual=r4_run_block(problem,U0,cfg,id);
        opt=struct('U',U0{1},'V',U0{2},'W',U0{3},'xi',problem.xi, ...
            'itermax',cfg.max_iters,'timemax',Inf,'inneritermax',cfg.inner_iters, ...
            'inner_tolerance',cfg.inner_tolerance,'check_interval',cfg.check_interval, ...
            'epsilon',0,'isStore',0,'trace_objective',true,'modify','N', ...
            'stepmethod',families{k},'projchoose',histories{h});
        [~,A,B,C,direct]=HalpernBCD(Y,problem.rank,double(guarded),opt);
        assert(norm(r4_pack(actual.factors)-r4_pack({A,B,C}))<=1e-12, ...
            'Wrapper did not execute the independently specified family/history.');
        assert(isequal(actual.details.checkpoint_iters,direct.checkpoint_iters));
        assert(isequaln(actual.details.lambda,direct.lambda), ...
            'Wrapper coefficient sequence differs from direct explicit-history call.');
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
            assert(isequal(unique(actual.trace.iter),[0,actual.details.checkpoint_iters]));
        else
            assert(strcmp(actual.acceptance_mode,'halpern_unchecked'));
            assert(actual.details.num_checks==0 && actual.details.num_rollbacks==0 && ...
                actual.details.reference_mttkrp==0 && actual.details.reference_time==0, ...
                'Unchecked mode unexpectedly performed reference/acceptance work.');
            assert(isempty(actual.details.checkpoint_iters));
            assert(isequal(unique(actual.trace.iter),0:actual.details.returned_iteration), ...
                'Unchecked actual iterates were filtered to checkpoint times.');
        end
        report.([matlab.lang.makeValidName(id),suffix])=r4_check_trace_factors(actual,problem,U0);
      end
    end
end
report.dispatch_checked=true;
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
