function diagnostic = r4_paired_ablation(Y,U0,cfg,method)
% Offline equal-sweep-budget check of acceleration at real checkpoints.
% This diagnostic run stores factors and is NOT used for timing profiles.
% Candidate values come from the original anchored trajectory (the anchor
% is never reset to a checkpoint). Baseline q-sweeps start at the same Z.
if nargin<4, method='HFB'; end
r4_setup();
problem=r4_problem(Y,size(U0{1},2),cfg.xi);
opt.U=U0{1}; opt.V=U0{2}; opt.W=U0{3};
opt.xi=cfg.xi; opt.itermax=cfg.max_iters; opt.timemax=cfg.max_time;
opt.inneritermax=cfg.inner_iters; opt.inner_tolerance=cfg.inner_tolerance;
opt.check_interval=cfg.check_interval; opt.stepmethod=method;
opt.modify='N'; opt.projchoose=cfg.history; opt.isStore=1;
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
diagnostic.definition='F(q unaccelerated sweeps from Z)-F(actual q-sweep anchored candidate from Z)';
diagnostic.timing_comparable=false;
end
