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
% The formal comparison contains all eight family/history combinations,
% two alternating baselines, and both all-at-once baselines.
cfg.methods={'AHALS','HER','HC-BF','HC-AF','HA-BF','HA-AF', ...
    'HFA-BF','HFA-AF','HFB-BF','HFB-AF','L-BFGS-B','GN'};
cfg.stopping_rule='paper_relative_changes_v1';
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
% Preserve paper Eq. (51) for every solver: max(relative fit change,
% relative change of every factor) <= epsilon_1. Classes 1/2 use 1e-6
% and 5000 iterations; all remaining paper classes use 1e-8 and 1000.
% rr2_run_synthetic runs one class per directory to retain both settings.
if strcmpi(suite,'paper')
    caps=1000*ones(size(cfg.cases));
    caps(ismember([cfg.cases.id],[1,2]))=5000;
    tolerances=1e-8*ones(size(cfg.cases));
    tolerances(ismember([cfg.cases.id],[1,2]))=1e-6;
    if numel(unique(caps))>1
        error('RR2:SplitClasses', ...
            'Use rr2_run_synthetic for all classes, or select a class in rr2_config.');
    end
    cfg.max_iters=caps(1);
    cfg.stop_tolerance=tolerances(1);
end
if strcmpi(suite,'noiseless')
    assert(all(arrayfun(@(s)all(s.noise_levels==0),cfg.cases)));
end
cfg.rr2_profile=profile;
cfg.rr2_suite=suite;
cfg.rr2_family='synthetic';
cfg.rr2_note=['Corrected R4 algorithms and paired statistics; preserves the selected ', ...
    'objective profile, not a bitwise reproduction of archived figures.'];
% A shared time budget is additional to Eq. (51), not its replacement.
% KKT and absolute residuals are diagnostics; they do not independently stop
% one solver. The median driver explicitly disables Eq. (51) for all of its
% selected methods together and records that separate diagnostic policy.
cfg.rr2_stopping_policy='common_paper_eq51_with_shared_budgets';
if cfg.stop_tolerance==0, cfg.rr2_stopping_policy='common_budgets_only'; end
cfg.suite=[strrep(profile,'-','_'),'_',suite];
cfg.resume=true;
cfg=rr2_resolve_methods(cfg);
end
