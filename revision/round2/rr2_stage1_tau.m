% STAGE 1 ONLY: run all 28 configurations and write KKT tau plots/tables.
% Paths are detected from this checkout. Change outroot if needed and
% install/check the external solvers before starting the formal experiment.
% This script ends after the screening outputs. It does not choose methods,
% call rr2_run_median, or start any selected-method experiment.
% Halpern accelerations are accepted at every iteration (check=0). Objective
% logging never triggers a reference or rollback; the shared stopping test
% checks the SAME normalized projected-gradient residual at every outer point.
% All configurations/classes use KKT <= 1e-6. rr2_config keeps the paper's
% 5000/1000 iteration ceilings. The six HC labels share the same update.
helper=fileparts(mfilename('fullpath'));
repo=fileparts(fileparts(helper));
outroot=fullfile(repo,'revision','results','reviewer4_kkt_ner_rerun');

addpath(fullfile(repo,'revision'));
r4_setup();
addpath(helper);
if ~isfolder(outroot), mkdir(outroot); end
methods28=r4_method_ids();
assert(numel(methods28)==28,'Update the repository to the KKT and N/E/R implementation.');
r4_dependencies(methods28,true);

mainopts=struct();
mainopts.methods=methods28;
mainopts.datasets=20; mainopts.starts=20;
mainopts.seed=35512; mainopts.max_time=60; % Added common budget; not a value stated in the paper.
mainopts.inner_tolerance=0.1; mainopts.inner_iters=500;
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
    fullfile(outroot,'main28'),1:10,mainopts);
pooled_dir=fullfile(outroot,'total_tau_28_configurations');
pooled=rr2_pool_profiles(main_dirs,pooled_dir);
objective_gap_pooled_dir=fullfile(outroot,'objective_gap_tau_28_configurations');
rr2_pool_profiles(main_dirs,objective_gap_pooled_dir,'objective_gap');
profile_file=fullfile(pooled_dir,'pooled_profile.mat');
save(fullfile(outroot,'main_index.mat'),'repo','helper','outroot', ...
    'methods28','mainopts','main_dirs','main_cfgs','pooled_dir','profile_file', ...
    'objective_gap_pooled_dir');

fprintf('\nStage one is complete. Review:\n%s\n', ...
    fullfile(pooled_dir,'pooled_performance_profile.pdf'));
fprintf('No methods have been selected and no median experiment has been started.\n');
fprintf('After reviewing the results, fill selected_methods in rr2_stage2_median.m and run that script separately.\n');
