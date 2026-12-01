function [outdirs,configs] = rr2_run_synthetic(profile,suite,output_root,class_ids,overrides)
%RR2_RUN_SYNTHETIC Run real repository entry points, one class per manifest.
% Example:
% dirs=rr2_run_synthetic('legacy-paper','paper',fullfile(pwd,'results_rr2'),1:10);
% Repeating the exact same call resumes atomic per-method files.
if nargin<1 || isempty(profile), profile='legacy-paper'; end
if nargin<2 || isempty(suite), suite='smoke'; end
if nargin<3 || isempty(output_root), output_root=fullfile(pwd,'results_rr2'); end
if nargin<4, class_ids=[]; end
if nargin<5, overrides=struct; end
r4_setup();
if strcmpi(suite,'noiseless'), base=r4_config('accuracy');
else, base=r4_config(suite); end
if isempty(class_ids), class_ids=[base.cases.id]; end
assert(all(ismember(class_ids,[base.cases.id])),'Unknown class ID for suite.');
allowed={'methods','datasets','starts','seed','max_time','max_iters', ...
    'inner_iters','inner_tolerance','check_interval','history','halpern_safeguard', ...
    'trace_objective','gtol','ftol','xtol','stop_tolerance', ...
    'profile_target','kkt_target','gap_fraction','recovery_threshold','resume'};
keys=fieldnames(overrides);
assert(all(ismember(keys,allowed)), ...
    'An override is unsupported. xi and normalization are controlled by the named profile.');
outdirs=cell(1,numel(class_ids)); configs=outdirs;
for k=1:numel(class_ids)
    cfg=rr2_config(profile,suite,class_ids(k));
    for j=1:numel(keys), cfg.(keys{j})=overrides.(keys{j}); end
    if isfield(overrides,'stop_tolerance') && ~isfield(overrides,'kkt_target') && cfg.stop_tolerance>0
        cfg.kkt_target=cfg.stop_tolerance;
    end
    cfg.rr2_stopping_policy='common_kkt_each_outer_iterate_with_shared_budgets';
    if cfg.stop_tolerance==0, cfg.rr2_stopping_policy='common_budgets_only_explicit'; end
    cfg=rr2_resolve_methods(cfg);
    cfg.output_dir=fullfile(output_root,[strrep(profile,'-','_'),'_',suite], ...
        sprintf('class_%02d',class_ids(k)));
    r4_dependencies(cfg.methods,true,cfg.history);
    count=cfg.datasets*cfg.starts*numel(cfg.methods);
    fprintf('Class %d: %d solver runs; nominal caps total %.2f h (excluding overhead).\n', ...
        class_ids(k),count,count*cfg.max_time/3600);
    outdirs{k}=run_reviewer4(cfg);
    configs{k}=cfg;
    [~,absolute_quality]=r4_analyze(outdirs{k});
    rr2_export_absolute(outdirs{k},fullfile(outdirs{k},'absolute_quality_by_run.csv'),absolute_quality);
    clear absolute_quality;
end
end
