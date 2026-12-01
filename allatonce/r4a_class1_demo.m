% Whole-variable GN/L-BFGS-B + Halpern: custom Class 1, 200^3, cosine 0.95.
% Run the new engine build and r4a_check first; see allatonce/README.md.
repo=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo,'revision'));
addpath(fullfile(repo,'allatonce'));
r4a_setup();
cfg=r4a_class1_config('pilot');
% Default: 200x200x200, rank 5, cosine 0.95, noiseless;
% 1 instance x 3 paired starts x 38 methods, each <=1000 iterations/60 s.
% Full protocol: cfg=r4a_class1_config('paper'); gives 10 x 10 x 38.
cfg.output_dir=fullfile(repo,'allatonce','results','class1_200_c095_pilot_v1');
% Optional reuse requires MATCHING 200^3/c=0.95 saved inputs and manifest:
% cfg.source_class_dir='E:\path\to\matching_200_c095_class_01';
% The old paper Class 1 (50^3, c=0.8) is intentionally incompatible.
% To choose a SMALLER screening list explicitly, for example:
% cfg.methods={'GN','GN-HFA-N-BF','GN-HFB-N-BF', ...
%              'L-BFGS-B','L-BFGS-B-HFA-N-BF','L-BFGS-B-HFB-N-BF'};
% Use a new output_dir whenever you change methods/counts/budgets/sources.
outdir=r4a_run_class1(cfg);
disp(outdir);
