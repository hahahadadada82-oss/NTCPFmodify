% STAGE 2 ONLY: run AFTER you review the stage-one tau plot.
% Fill selected_methods yourself. An empty list never starts an experiment.
% Valid IDs: r4_method_ids(); e.g. HFA-BF (N), HFA-E-BF, HFB-R-AF,
% AHALS, HER, L-BFGS-B, GN. HC's six labels use the same update.
% You may choose any nonempty distinct subset; three is not enforced.
% Solver acceptance settings are inherited from stage one, including its
% disabled Halpern safeguard. This script does not silently enable checks.
% The median driver retains the SAME per-outer-iterate KKT stopping rule and
% tolerance as stage one. Fixed-budget mode is a separate explicit option.
% Native numerical termination is recorded; missing histories are not padded.
helper=fileparts(mfilename('fullpath'));
repo=fileparts(fileparts(helper));
% If stage one used a custom outroot, point this to that main_index.mat.
main_index_file=fullfile(repo,'revision','results', ...
    'reviewer4_kkt_ner_rerun','main_index.mat');
selected_methods={};
selection_reason='Author selection after reviewing the full 28-configuration KKT tau plot.';
selection_name='manual_selection_01'; % change this when choosing another subset

assert(~isempty(selected_methods), ...
    ['First review the tau plot, then fill selected_methods with your chosen IDs. ', ...
     'No methods are selected automatically.']);
index=load(main_index_file);
assert(all(isfield(index,{'repo','helper','outroot','main_dirs','profile_file'})), ...
    'Use the main_index.mat saved by rr2_stage1_tau.m.');
addpath(fullfile(repo,'revision')); r4_setup(); addpath(helper);
selection_dir=fullfile(index.outroot,'median_selected',selection_name);
selection=rr2_record_selection(index.profile_file,selected_methods, ...
    fullfile(selection_dir,'choice'),selection_reason);
selected_methods=selection.selected_methods;

% Original Fig.7-9: Classes 1-6, fixed first tensor, all original 20 starts.
median_dirs=rr2_run_median(index.main_dirs(1:6),selected_methods, ...
    fullfile(selection_dir,'runs'));
plot_outputs=cell(size(median_dirs));
for j=1:numel(median_dirs)
    plot_outputs{j}=rr2_plot_accuracy(median_dirs{j},1,selected_methods);
end
save(fullfile(selection_dir,'median_index.mat'),'selected_methods','selection', ...
    'median_dirs','plot_outputs','main_index_file');
fprintf('Selected-method median experiment complete: %s\n',selection_dir);
