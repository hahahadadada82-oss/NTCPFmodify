function diagnostic = r4_paired_ablation(Y,U0,cfg,method)
% Offline equal-sweep-budget diagnostic of the separate safeguarded mechanism.
% This diagnostic run stores factors and is NOT used for timing profiles.
% Candidate values come from the original anchored trajectory (the anchor
% is never reset to a checkpoint). Baseline q-sweeps start at the same Z.
if nargin<4, method='HFB-N-BF'; end
r4_setup();
if ~isfield(cfg,'halpern_safeguard') || ...
        ~(isscalar(cfg.halpern_safeguard) && ...
        (islogical(cfg.halpern_safeguard) || isnumeric(cfg.halpern_safeguard)) && ...
        isreal(cfg.halpern_safeguard) && cfg.halpern_safeguard==1)
    error('R4:PairedSafeguardRequired', ...
        ['This is a check=true window diagnostic. Explicitly select a separate ', ...
         'safeguarded configuration; an unchecked main run has no such checks to replay.']);
end
legacy_history='BF';
if isfield(cfg,'history'), legacy_history=cfg.history; end
method_spec=r4_method_spec(method,legacy_history);
assert(method_spec.is_halpern,'R4:PairedMethod','The paired diagnostic requires a Halpern method.');
problem=r4_problem(Y,size(U0{1},2),cfg.xi);
opt.U=U0{1}; opt.V=U0{2}; opt.W=U0{3};
opt.xi=cfg.xi; opt.itermax=cfg.max_iters; opt.timemax=cfg.max_time;
opt.inneritermax=cfg.inner_iters; opt.inner_tolerance=cfg.inner_tolerance;
opt.check_interval=cfg.check_interval; opt.stepmethod=method_spec.family;
opt.modify=method_spec.modification; opt.projchoose=method_spec.history; opt.isStore=1;
opt.trace_objective=true; opt.diagnostic_local=true; opt.epsilon=0;
[~,~,~,~,out]=HalpernBCD(Y,problem.rank,1,opt);
assert(isfield(out,'candidate_f'),'Core must expose candidate_f for the paired diagnostic.');
[~,modes]=dim_norm_mode(Y);
Z=U0; previous=0;
rows=struct([]);
for s=1:numel(out.checkpoint_iters)
    stop=out.checkpoint_iters(s); q=stop-previous;
    B=Z;
    for k=1:q
        for n=1:3
            other=setdiff(1:3,n);
            Q=(B{other(1)}'*B{other(1)}).*(B{other(2)}'*B{other(2)});
            P=ntcpf_mode_rhs(n,modes,B{1},B{2},B{3});
            B{n}=BCD_blkUpdt(cfg.xi,B{n},Q,P,cfg.inner_iters,cfg.inner_tolerance);
        end
    end
    base=r4_metrics(B,problem); initial=r4_metrics(Z,problem);
    rows(s).window=s; rows(s).sweeps=q;
    rows(s).F_start=initial.objective;
    rows(s).F_q_base=base.objective;
    rows(s).F_candidate=out.candidate_f(s);
    rows(s).base_decrease=initial.objective-base.objective;
    rows(s).candidate_decrease=initial.objective-out.candidate_f(s);
    rows(s).extra_decrease=base.objective-out.candidate_f(s);
    rows(s).rolled_back=out.check_record(s);
    Z={out.Ustore(:,:,stop),out.Vstore(:,:,stop),out.Wstore(:,:,stop)};
    previous=stop;
end
diagnostic.table=struct2table(rows);
diagnostic.core=out;
diagnostic.method=method_spec.id;
diagnostic.method_family=method_spec.family;
diagnostic.method_history=method_spec.history;
diagnostic.method_modification=method_spec.modification;
diagnostic.gamma_rule=method_spec.gamma_rule;
diagnostic.method_canonical_id=method_spec.canonical_id;
diagnostic.method_spec=method_spec;
diagnostic.halpern_safeguard=true;
diagnostic.acceptance_mode='halpern_periodic_safeguard';
diagnostic.core.halpern_safeguard=true;
diagnostic.core.acceptance_mode=diagnostic.acceptance_mode;
diagnostic.mechanism_note='Separate check=true diagnostic; do not present it as replay of an unchecked main run.';
diagnostic.definition='F(q unaccelerated sweeps from Z)-F(actual q-sweep anchored candidate from Z)';
diagnostic.timing_comparable=false;
end
