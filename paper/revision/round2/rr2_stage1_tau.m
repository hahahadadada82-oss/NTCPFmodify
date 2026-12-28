% STAGE 1 ONLY: run 23 configurations and write KKT tau plots/tables.
% Run the repository-root requirements.m once to configure/check paths.
% Paths are detected from this checkout. Change outroot if needed.
% This script ends after the screening outputs. It does not choose methods,
% call rr2_run_median, or start any selected-method experiment.
% Halpern accelerations are accepted at every iteration (check=0). Objective
% logging never triggers a reference or rollback; the shared stopping test
% checks the SAME normalized projected-gradient residual at every outer point.
% Every class: 10 tensors x 10 paired starts, KKT <= 1e-6, at most 1000
% outer iterations. HC-N-BF is the only HC representative; it runs only once
% per paired trial, and its saved curve is reused in all N/E/R panels.
helper=fileparts(mfilename('fullpath'));
repo=fileparts(fileparts(helper));
outroot=fullfile(repo,'revision','results','reviewer4_kkt_ner_23_10x10_explicitN_ridgeAHALS_norm01');
class_ids=1:10; % Edit this list to run a specified subset of the ten classes.

addpath(fullfile(repo,'revision'));
r4_setup();
addpath(helper);
if ~isfolder(outroot), mkdir(outroot); end
methods23=r4_method_ids();
assert(numel(methods23)==23,'Update the repository to the single-HC comparison.');
r4_dependencies(methods23,true);

mainopts=struct();
mainopts.methods=methods23;
mainopts.datasets=10; mainopts.starts=10;
mainopts.seed=35512;
mainopts.max_iters=1000;
mainopts.max_time=60; % Retained per-run time ceiling; also stops a run early.
mainopts.inner_tolerance=0.1; mainopts.inner_iters=500; % Paper norm ratio; squared internally.
mainopts.check_interval=5; % Interface/logging parameter; check=0 disables all acceptance checks.
mainopts.halpern_safeguard=false;
mainopts.trace_objective=true;
mainopts.stop_tolerance=1e-6;
mainopts.kkt_target=mainopts.stop_tolerance;
mainopts.profile_target='kkt';
% Legacy gtol/ftol/xtol do not independently control solver stopping.
mainopts.gap_fraction=1e-4; mainopts.recovery_threshold=1e-8;
mainopts.resume=true;

[main_dirs,main_cfgs]=rr2_run_synthetic('legacy-paper','paper', ...
    fullfile(outroot,'main23'),class_ids,mainopts);
pooled_dir=fullfile(outroot,'total_tau_23_configurations');
pooled=rr2_pool_profiles(main_dirs,pooled_dir);
objective_gap_pooled_dir=fullfile(outroot,'objective_gap_tau_23_configurations');
rr2_pool_profiles(main_dirs,objective_gap_pooled_dir,'objective_gap');
profile_file=fullfile(pooled_dir,'pooled_profile.mat');
save(fullfile(outroot,'main_index.mat'),'repo','helper','outroot', ...
    'methods23','class_ids','mainopts','main_dirs','main_cfgs','pooled_dir','profile_file', ...
    'objective_gap_pooled_dir');

fprintf('\nStage one is complete. Review:\n%s\n', ...
    fullfile(pooled_dir,'pooled_performance_profile.pdf'));
fprintf('No methods have been selected and no median experiment has been started.\n');
fprintf('After reviewing the results, fill selected_methods in rr2_stage2_median.m and run that script separately.\n');
