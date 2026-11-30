% STAGE 1 ONLY: run all twelve configurations and write tau plots/tables.
% Paths are detected from this checkout. Change outroot if needed and
% install/check the external solvers before starting the formal experiment.
% This script ends after the screening outputs. It does not choose methods,
% call rr2_run_median, or start any selected-method experiment.
% Halpern accelerations are accepted at every iteration (check=0). Objective
% logging is observational only and never triggers a reference or rollback.
helper=fileparts(mfilename('fullpath'));
repo=fileparts(fileparts(helper));
outroot=fullfile(repo,'revision','results','reviewer4_formal_rerun');

addpath(fullfile(repo,'revision'));
r4_setup();
addpath(helper);
if ~isfolder(outroot), mkdir(outroot); end
methods12=r4_method_ids();
assert(numel(methods12)==12,'Update the core repository to the twelve-method implementation.');
r4_dependencies(methods12,true);

mainopts=struct();
mainopts.methods=methods12;
mainopts.datasets=20; mainopts.starts=20;
mainopts.seed=35512; mainopts.max_time=60;
mainopts.inner_tolerance=0.1; mainopts.inner_iters=500;
mainopts.check_interval=5; % Interface/logging parameter; check=0 disables all acceptance checks.
mainopts.halpern_safeguard=false;
mainopts.trace_objective=true;
mainopts.gtol=1e-8; mainopts.ftol=1e-14; mainopts.xtol=1e-10;
mainopts.stop_tolerance=0;
mainopts.gap_fraction=1e-4; mainopts.recovery_threshold=1e-8;
mainopts.resume=true;

[main_dirs,main_cfgs]=rr2_run_synthetic('legacy-paper','paper', ...
    fullfile(outroot,'main12'),1:10,mainopts);
pooled_dir=fullfile(outroot,'total_tau_twelve_methods');
pooled=rr2_pool_profiles(main_dirs,pooled_dir);
profile_file=fullfile(pooled_dir,'pooled_profile.mat');
save(fullfile(outroot,'main_index.mat'),'repo','helper','outroot', ...
    'methods12','mainopts','main_dirs','main_cfgs','pooled_dir','profile_file');

fprintf('\nStage one is complete. Review:\n%s\n', ...
    fullfile(pooled_dir,'pooled_performance_profile.pdf'));
fprintf('No methods have been selected and no median experiment has been started.\n');
fprintf('After reviewing the results, fill selected_methods in rr2_stage2_median.m and run that script separately.\n');
