% Reuse an archived tensor + its saved starts; rerun selected methods only.
% First run requirements.m from the repository root to configure toolboxes.
% Edit instance_dir and selected_methods below, then run this file.
repo=fileparts(mfilename('fullpath'));
addpath(repo); addpath(fullfile(repo,'revision')); r4_setup();
instance_dir=fullfile(repo,'ncpd_algos','result_instances','highdim_c0.1_R5_noise');
selected_methods={}; % Fill YOUR selected IDs; no method is chosen automatically.
% Example syntax only: {'HFA-N-BF','HFB-R-AF','HER','L-BFGS-B','GN'}
selection_name='manual_selection_ridgeAHALS_01'; % Separate results for the ridge-consistent kernel.
outdir=fullfile(repo,'revision','results','legacy_instance_median', ...
    'highdim_c0.1_R5_noise',selection_name);

opts=struct;
opts.start_indices=[];       % Every saved old start. Use 1:10 only if >=10 exist.
opts.project_initials=true;  % Same max(U0,0) for ALL methods; raw/used starts saved.
opts.max_iters=1000;
opts.max_time=60;            % Common time ceiling as well as the iteration cap.
opts.inner_iters=500;
opts.inner_tolerance=0.1;     % Original fixed squared-update threshold; do not reinterpret.
opts.stop_tolerance=1e-6;    % Same online KKT test at every actual outer iterate.
opts.xi=1e-30;              % Regularization coefficient, NOT observation noise.
opts.halpern_safeguard=false; % check=0: accept every Halpern accelerated step.
opts.check_interval=5;       % Inactive for acceleration acceptance when check=0.
opts.case_id=201;            % Local label only, not an inferred paper class.
opts.resume=true;
opts.selection_reason='Author selection after reviewing the tau comparison.';
% Default MAT variables: Y, X_true, initialset. If named differently, use:
% opts.variable_names=struct('Y','actual_Y_name','X_true','actual_true_name', ...
%     'initialset','actual_initialset_name');
% Noise parameters remain unknown unless you know the original generator:
% opts.noise_levels=[3,3]; opts.noise_distribution='half-normal';
% For a genuinely noiseless instance, explicitly set opts.noise_levels=[0,0].

assert(~isempty(selected_methods),'Fill selected_methods with YOUR chosen methods first.');
[outdir,plots]=rr2_run_legacy_median(instance_dir,selected_methods,outdir,opts);
fprintf('Figures and curve summaries: %s\n',plots.directory);
