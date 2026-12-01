function cfg = rr2_config(profile, suite, class_ids)
%RR2_CONFIG Explicit revision profiles; no observation-noise/xi coupling.
% Start from the repository's real r4_config, then state every override.
% legacy-paper preserves the paper's synthetic data scale and xi=1e-30.
% normalized-sensitivity is a separate, explicitly different objective scale.
if nargin<1 || isempty(profile), profile='legacy-paper'; end
if nargin<2 || isempty(suite), suite='smoke'; end
if nargin<3, class_ids=[]; end
switch lower(suite)
    case 'noiseless'
        cfg=r4_config('accuracy'); % Its xi=0 is overridden below deliberately.
    case {'paper','smoke','hard','ablation'}
        cfg=r4_config(suite);
    otherwise
        error('RR2:Suite','Use paper, smoke, hard, ablation, or noiseless.');
end
% 24 coefficient/modification/history configurations plus four baselines.
% The six HC labels share an identical update and are recorded as such.
cfg.methods=r4_method_ids();
cfg.stopping_rule='projected_kkt_relative_v1';
cfg.stop_tolerance=1e-6;
cfg.kkt_target=cfg.stop_tolerance;
cfg.profile_target='kkt';
cfg.gamma_rule='previous_correction_budget_v1';
cfg.halpern_safeguard=false; % Main comparison accepts each Halpern step directly.
switch lower(profile)
    case 'legacy-paper'
        cfg.xi=1e-30;
        cfg.normalize_data=false;
    case 'normalized-sensitivity'
        cfg.xi=1e-10;
        cfg.normalize_data=true;
    otherwise
        error('RR2:Profile','Choose legacy-paper or normalized-sensitivity explicitly.');
end
if ~strcmpi(suite,'smoke')
    cfg.inner_iters=500;
    cfg.inner_tolerance=0.1;
end
if ~isempty(class_ids)
    available=[cfg.cases.id];
    assert(all(ismember(class_ids,available)),'Requested class ID does not belong to this suite.');
    cfg.cases=cfg.cases(ismember(available,class_ids));
end
% Preserve the paper's classwise iteration budgets, while replacing its
% change-based stopping condition by the SAME KKT threshold in every class.
if strcmpi(suite,'paper')
    caps=1000*ones(size(cfg.cases));
    caps(ismember([cfg.cases.id],[1,2]))=5000;
    if numel(unique(caps))>1
        error('RR2:SplitClasses', ...
            'Use rr2_run_synthetic for all classes, or select a class in rr2_config.');
    end
    cfg.max_iters=caps(1);
end
if strcmpi(suite,'noiseless')
    assert(all(arrayfun(@(s)all(s.noise_levels==0),cfg.cases)));
end
cfg.rr2_profile=profile;
cfg.rr2_suite=suite;
cfg.rr2_family='synthetic';
cfg.rr2_note=['Corrected R4 algorithms and paired statistics; preserves the selected ', ...
    'objective profile, not a bitwise reproduction of archived figures.'];
% Shared time/iteration ceilings are resource limits, not convergence.
% The median driver inherits this KKT rule unless fixed-budget mode is
% explicitly requested for every selected method together.
cfg.rr2_stopping_policy='common_kkt_each_outer_iterate_with_shared_budgets';
if cfg.stop_tolerance==0, cfg.rr2_stopping_policy='common_budgets_only'; end
cfg.suite=[strrep(profile,'-','_'),'_',suite];
cfg.resume=true;
cfg=rr2_resolve_methods(cfg);
end
