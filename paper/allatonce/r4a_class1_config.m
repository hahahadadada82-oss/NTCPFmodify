function cfg = r4a_class1_config(scale)
%R4A_CLASS1_CONFIG Shared parameters for the six synthetic paper classes.
% The public planner sets the case, methods, input bank and budget explicitly.
if nargin<1 || isempty(scale), scale='pilot'; end
r4a_setup();
cfg=rr2_config('legacy-paper','paper',1);
cfg.cases.dims=[200,200,200];
cfg.cases.collinearity=0.95;
cfg.cases.collinearity_mode='pairwise';
cfg.cases.name='class_01_200_pairwise_c095';
cfg.methods=unique([r4a_method_ids({'AHALS'}),{'AHALS-HC-N-BF','HER','GN','L-BFGS-B'}],'stable');
cfg.experiment='paper_synthetic_ntcpf';
cfg.suite=['allatonce_class1_200_pairwise_c095_',lower(char(scale))];
cfg.source_class_dir=''; % Optional MATCHING pairwise 200^3/c=0.95 directory; inputs only.
cfg.output_dir='';
cfg.max_time=600;
cfg.max_iters=1000;
cfg.stop_tolerance=1e-6;
cfg.kkt_target=cfg.stop_tolerance;
cfg.halpern_safeguard=false; cfg.safeguard_decrease_fraction=0.1;
cfg.check_interval=5;       % q; KKT is still checked at EVERY actual iterate.
cfg.window_reference='certified_pg'; % Required for new safeguarded runs; native is historical only.
cfg.store_trace_factors=false; % Scalar histories, initial/final factors only.
cfg.trace=true;
cfg.resume=true;
cfg.xi=1e-30;
cfg.normalize_data=false;
cfg.gap_fraction=1e-4;
cfg.recovery_threshold=1e-8;
cfg.variant_selection='Explicit user choice; no automatic best-variant selection.';
cfg.operator_definition='AHALS-H applies Halpern after each factor block.';
switch lower(char(scale))
    case 'pilot'
        cfg.datasets=1; cfg.starts=3;
    case 'paper'
        cfg.datasets=10; cfg.starts=10;
    otherwise
        error('R4A:Scale','Use pilot or paper. Both retain the requested 200^3 tensor and pairwise cosine 0.95.');
end
% Remove old block-method identities; their values do not describe this run.
remove=intersect(fieldnames(cfg),{'method_specs','inner_solver', ...
    'inner_stopping_rule','rr2_note','rr2_stopping_policy'});
cfg=rmfield(cfg,remove);
cfg.stopping_rule='projected_kkt_relative_v1';
cfg.stopping_policy='Common regularized KKT checked at each actual accepted full-variable iterate.';
end
