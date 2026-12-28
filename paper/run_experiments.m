%% Synthetic NTCPF experiments (MATLAB R2024a)
% Run from this folder. Change action only after inspecting the plan.
% The numerical routines record their own source signatures in each study.
% See README.md for case selection, paired inputs and resume instructions.

%% ======================== USER CONFIGURATION START ========================
settings = struct();

%% 1. Study stage and action
settings.study_stage = 'screen';  % screen / inner / rank25 / safeguard_ablation / manual
settings.action = 'plan';             % new / resume / analyze / plan; manual also supports median

%% 2. Choose a protocol, then keep the same names for resume and analysis.
protocol = 'standard';  % standard: six classes / high: C03-C04 at 1e-4
settings.study_root = '';  % Empty uses allatonce/results/studies
switch protocol
    case 'standard'
        settings.study_name = 'paper_revision_6classes_seed1_t600_noise3_3';
        settings.study_selection_name = 'noisy_dense_methods_v1';
        settings.kkt_tolerance = 1e-6;
        settings.study_case_ids = 2;  % C02 supplements
        if strcmpi(settings.study_stage,'screen'), settings.study_case_ids = []; end
        settings.study_ablation_datasets = 5;
        settings.study_ablation_starts = 5;
    case 'high'
        settings.study_name = 'paper_high_kkt1e4';
        settings.study_selection_name = 'noisy_dense_methods_kkt1e4';
        settings.kkt_tolerance = 1e-4;
        settings.study_case_ids = 4;  % C04 supplements
        if strcmpi(settings.study_stage,'screen'), settings.study_case_ids = [3 4]; end
        settings.study_ablation_datasets = 10;
        settings.study_ablation_starts = 10;
    otherwise
        error('Choose standard or high.');
end
settings.study_include_hc = true;     % Retain the 23-method parent screen protocol
settings.study_selected_methods = {}; % Use the complete per-case lists below for supplements

%% 3. Complete per-case method lists; screen uses its own full method grid
settings.study_methods_by_case = struct();

settings.study_methods_by_case.C02 = { ...
    'AHALS', 'HER', 'AHALS-HFA-E-BF', 'AHALS-HFB-E-BF', 'AHALS-HFB-R-AF'};
settings.study_methods_by_case.C04 = {'AHALS-HFB-E-BF', 'AHALS-HFB-E-AF', 'HER'};
if strcmpi(settings.study_stage,'rank25')
    settings.study_selection_name = [settings.study_selection_name,'_rank25'];
    controls = {'AHALS','HER','GN','L-BFGS-B'};
    settings.study_methods_by_case.C02 = [controls, ...
        {'AHALS-HFA-E-BF','AHALS-HFB-E-BF','AHALS-HFB-R-AF'}];
    settings.study_methods_by_case.C04 = [controls,{'AHALS-HFB-E-AF','AHALS-HFB-E-BF'}];
end

%% 4. Tensor dimensions, observation noise and paired initializations
settings.dims = [200, 200, 200];
settings.rank = 5;                   % Parent protocol rank; the rank25 stage uses study_rank below
settings.zero_fraction = 0.8;        % Retain the parent study's sparse-factor setting
settings.datasets = 10;
settings.starts = 10;
settings.seed = 1;
settings.study_noisy_levels = [3, 3];
settings.study_noise_distribution = 'half-normal';
settings.xi = 1e-30;
settings.normalize_data = false;
% C02/C04 use pairwise column cosines 0.2/0.95, respectively.
% Inner studies read the original screen tensors, true factors and initial factors.
% The completed 0.1 screen figures remain the reference; that tolerance is
% omitted from this supplemental sweep, so its solvers are not run again.
% Rank25 creates a new paired rank-25 input bank and has no guarded prerequisite.

%% 5. Shared budgets, stopping threshold and solver parameters
settings.max_iters = 1000;
settings.max_time = 600;
settings.inner_iters = 500;
settings.inner_tolerance = 0.1;       % Parent protocol value; inner scans the list in section 7
settings.lbfgs_memory = 10;
settings.cg_max_iters = 15;
settings.cg_tol = 1e-6;
settings.max_total_iters = [];
settings.gn_delta = [];

%% 6. Safeguard policy and offline analysis thresholds
settings.check_interval = 5;             % Window length when enabled; this does not disable checking
settings.study_q_values = 5;             % Window lengths for the dedicated safeguard stages
settings.safeguard_decrease_fraction = 0.1; % Paper theta, only active for safeguarded updates
settings.study_inner_safeguard = false;   % Every inner-tolerance supplement is unchecked
settings.study_rank25_safeguard = false;  % Unchecked higher-rank comparison
% Planning and execution both verify these supplementary OFF settings.
% Select safeguard or safeguard_ablation to study the protection mechanism.
% The regularized KKT stopping criterion is evaluated at every actual iterate.
settings.gap_fraction = 1e-4;
settings.recovery_threshold = 1e-8;

%% 7. Inner-tolerance sensitivity; counts below control this stage independently
settings.study_inner_cases = [2 4];
settings.study_inner_datasets = 10;   % Independent tensor instances per case
settings.study_inner_starts = 10;     % Shared starts per instance: 100 paired problems per case
settings.study_inner_tolerances = [0.3, 1e-2, 1e-4];

%% 8. Higher-rank supplement: selected cases, using datasets x starts above
settings.study_rank = 25;
settings.study_rank25_inner_tolerance = []; % Optional R25-only norm ratio; [] inherits parent

%% 9. Environment restoration; external paths are optional when already found
settings.auto_setup = true;
settings.run_checks = true;
settings.mingw_root = getenv('MW_MINGW64_LOC');
settings.tensorlab_root = '';
settings.lbfgsb_root = '';

%% 10. Safeguard study name. Sample counts are in section 2
settings.study_ablation_name = 'theta0p1';
% The ablation uses the window lengths in study_q_values above.

%% 11. Optional manual experiments: used only when study_stage = 'manual'
% Common dimensions, rank, counts, budgets and solver settings remain above.
% new/plan use the fields below; resume/analyze/median read the saved manifest.
% output_root also controls the dedicated safeguard_ablation result base.
settings.existing_dir = '';          % Existing class directory containing manifest.mat
settings.run_name = 'my_experiment';
settings.output_root = '';           % Empty: this repository's allatonce/results
settings.new_output_dir = '';        % Empty: timestamped directory; explicit path must not exist
settings.factor_type = 'dense';      % dense / sparse
settings.collinearity_mode = 'pairwise'; % pairwise column cosine / legacy mean construction
settings.collinearity = 0.95;        % Dense list allowed, e.g. [0.2, 0.95]; sparse uses no target
settings.noise_levels = [0, 0];      % Manual additive/multiplicative stage parameters; [3,3] for noise
settings.noise_distribution = 'half-normal'; % half-normal / gaussian
settings.halpern_safeguard = false;  % Manual only. Study stages set their own policy
settings.halpern_local_linesearch = false; % AHALS-H only; mutually exclusive with periodic safeguard
settings.local_linesearch_mode = 'minimum'; % 'minimum' (old strict minimizer), or 'descent_budget'
settings.local_linesearch_decrease_fraction = 0.5; % Separate experimental option, inactive in the paper
settings.local_linesearch_inherit_source = false; % Copy source tensor + solver settings for paired ON/OFF (not counts/methods)
settings.local_linesearch_max_iters_override = []; % [] preserves saved cap; e.g., 3000 explicitly overrides it
settings.window_reference = 'certified_pg'; % GN/L-BFGS-B; AHALS keeps its exact-column reference
settings.source_class_dir = '';     % Optional compatible saved input bank, not standalone legacy MAT files

% Default grid: AHALS + 18 Halpern variants + HER/GN/L-BFGS-B = 22 methods.
% HC is included only if added to steps; the screen stage uses study_include_hc.
settings.method_mode = 'grid';       % grid / custom
settings.base_methods = {'AHALS'};
settings.standalone_methods = {'HER', 'GN', 'L-BFGS-B'};
settings.steps = {'HA', 'HFA', 'HFB'};
settings.modifications = {'N', 'E', 'R'};
settings.projections = {'BF', 'AF'};
settings.custom_methods = { ...
    'AHALS', 'AHALS-HFB-E-BF', 'HER', 'GN', 'L-BFGS-B'};
% custom uses the complete names above and adds any missing base controls.

%% 12. Optional synthetic median plots: manual action = 'median', no solver runs
% These settings do not alter the preserved real-data median/downstream scripts.
settings.median_methods = {'AHALS', 'HER', 'GN', 'L-BFGS-B'};
settings.median_dataset = 1;         % One saved tensor instance; use all its saved starts
settings.median_axis = 'time';       % time / iteration / both
settings.median_output_dir = '';     % Empty: a median subfolder in existing_dir


%% ======================== USER CONFIGURATION END ========================

fprintf('Stage %s | action %s | KKT %.3g | safeguard settings q=%d, theta=%.3g when enabled.\n', ...
    settings.study_stage,settings.action,settings.kkt_tolerance,settings.check_interval, ...
    settings.safeguard_decrease_fraction);
experiment_root = fileparts(mfilename('fullpath'));
assert(isfile(fullfile(experiment_root,'allatonce','r4a_setup.m')), ...
    'R4U:Location','Keep run_experiments.m in the repository root.');
addpath(experiment_root,'-begin');
addpath(fullfile(experiment_root,'revision'),'-begin');
addpath(fullfile(experiment_root,'allatonce'),'-begin');
r4a_setup();
action = lower(u_text(settings.action,'action',false));
assert(any(strcmp(action,{'new','resume','analyze','median','plan'})), ...
    'R4U:Action','action must be new, resume, analyze, median, or plan.');
settings.run_checks = u_flag(settings.run_checks,'run_checks');
settings.auto_setup = u_flag(settings.auto_setup,'auto_setup');
settings.halpern_local_linesearch = u_flag(settings.halpern_local_linesearch,'halpern_local_linesearch');
settings.local_linesearch_inherit_source = u_flag(settings.local_linesearch_inherit_source,'local_linesearch_inherit_source');
if ~strcmpi(settings.study_stage,'manual')
    assert(~settings.halpern_local_linesearch && ~settings.local_linesearch_inherit_source, ...
        'R4U:LocalLinesearchStage','Local line search is a separate experimental policy; select study_stage=''manual''.');
end

% Dedicated paired ablation: reuse old inputs, never old solver outcomes.
if strcmpi(settings.study_stage,'safeguard_ablation')
    study_plan = r4u_guard_ablation_plan(settings,experiment_root);
    if any(strcmp(action,{'new','resume'}))
        selected_bases = study_plan.required_bases;
        u_prepare_environment(settings,selected_bases,experiment_root);
        if settings.run_checks && ~isempty(study_plan.jobs)
            checks = u_checks(selected_bases,study_plan.jobs(1).cfg);
            checks.window = r4a_check_window(false); assert(checks.window.passed);
            checks.guard_ablation = r4u_check_guard_ablation();
            assert(checks.guard_ablation.passed);
        end
    end
    study_report = r4u_run_guard_ablation(settings,experiment_root,study_plan);
    return;
end

% The study planner supplies fixed case/stage paths and paired input reuse.
% It runs one requested stage only; variant selection stays manual.
% The current paper workflow omits median; its old opt-in route is retained.
if ~strcmpi(settings.study_stage,'manual')
    study_plan = r4u_study_plan(settings,experiment_root);
    u_verify_supplement_plan(settings,study_plan);
    if any(strcmp(action,{'new','resume'})) && ~strcmpi(settings.study_stage,'median')
        selected_bases = study_plan.required_bases;
        u_prepare_environment(settings,selected_bases,experiment_root);
        if settings.run_checks && ~isempty(study_plan.jobs)
            checks = u_checks(selected_bases,study_plan.jobs(1).cfg);
            checks.study = r4a_check_study(); assert(checks.study.passed);
            if isfield(study_plan,'unchecked_supplement') && study_plan.unchecked_supplement
                checks.supplement_guards = r4u_check_supplement_guards(experiment_root);
                assert(checks.supplement_guards.passed);
            end
            checks.budget_endpoint = r4a_check_budget_endpoint();
            assert(checks.budget_endpoint.passed);
            checks.protocol_analysis = r4a_check_protocol_analysis();
            assert(checks.protocol_analysis.passed);
        end
    end
    study_report = r4u_run_study(settings,experiment_root,study_plan);
    return;
end

if any(strcmp(action,{'resume','analyze','median'}))
    outdir = u_path(settings.existing_dir,experiment_root,'existing_dir',false);
    manifest = fullfile(outdir,'manifest.mat');
    assert(isfile(manifest),'R4U:Manifest','No manifest.mat in %s.',outdir);
    saved = load(manifest,'cfg');
    assert(isfield(saved,'cfg') && isstruct(saved.cfg) && isscalar(saved.cfg), ...
        'R4U:Manifest','The selected manifest must contain a configuration struct.');
    cfg = saved.cfg;
    cfg.output_dir = outdir;
    outdirs = {outdir}; cfgs = {cfg};
    fprintf('%s: using the saved manifest configuration. New-experiment fields are ignored.\n',action);
    fprintf('Result directory: %s\n',outdir);
    if strcmp(action,'analyze')
        analysis = r4a_analyze(outdir);
        if isfield(cfg,'halpern_local_linesearch') && cfg.halpern_local_linesearch
            local_report=local_halpern_linesearch_summary(outdir);
        end
    elseif strcmp(action,'median')
        if settings.run_checks
            checks.median=r4a_check_median();
            assert(checks.median.passed);
        end
        median_options=struct('axis',settings.median_axis, ...
            'output_dir',u_path(settings.median_output_dir,experiment_root,'median_output_dir',true));
        median_report=r4a_plot_median(outdir,settings.median_methods, ...
            settings.median_dataset,median_options);
        fprintf('Median plots: %s\n',median_report.output_directory);
    else
        cfg.resume = true; cfgs = {cfg};
        u_print(cfg,1,1);
        selected_bases = u_bases(cfg.methods);
        u_prepare_environment(settings,selected_bases,experiment_root);
        if settings.run_checks
            checks = u_checks(selected_bases,cfg);
        end
        outdir = r4a_run_class1(cfg);
        if isfield(cfg,'halpern_local_linesearch') && cfg.halpern_local_linesearch
            local_report=local_halpern_linesearch_summary(outdir);
        end
    end
    return;
end

cfgs = u_configurations(settings,experiment_root);
outdirs = cellfun(@(item)item.output_dir,cfgs,'UniformOutput',false);
total_runs = 0; nominal_seconds = 0;
for experiment_index = 1:numel(cfgs)
    cfg = cfgs{experiment_index};
    u_print(cfg,experiment_index,numel(cfgs));
    count = cfg.datasets*cfg.starts*numel(cfg.methods);
    total_runs = total_runs+count;
    nominal_seconds = nominal_seconds+count*cfg.max_time;
end
fprintf('\nTotal: %d solver runs; sum of nominal time caps %.2f hours (not a runtime prediction).\n', ...
    total_runs,nominal_seconds/3600);
if strcmp(action,'plan')
    outdir = outdirs{1};
    fprintf('Plan only: no tensors, solver runs, output folders or native builds were created.\n');
    return;
end

selected_bases = u_bases(cfgs{1}.methods);
u_prepare_environment(settings,selected_bases,experiment_root);
if settings.run_checks
    checks = u_checks(selected_bases,cfgs{1});
end
% Existing dependency checks verify only the selected engines; no MEX build.
r4a_dependencies(cfgs{1}.methods,true);
for experiment_index = 1:numel(cfgs)
    cfg = cfgs{experiment_index};
    fprintf('\nRunning experiment %d/%d into %s\n',experiment_index,numel(cfgs),cfg.output_dir);
    outdir = r4a_run_class1(cfg);
    outdirs{experiment_index} = outdir;
    u_generation_summary(outdir,cfg);
    if isfield(cfg,'halpern_local_linesearch') && cfg.halpern_local_linesearch
        local_report=local_halpern_linesearch_summary(outdir);
    end
end
fprintf('\nFinished. Result directories are available in outdirs:\n');
disp(outdirs(:));

function u_verify_supplement_plan(s,plan)
% Inspect actual scheduled jobs, not just the requested switch. A stale
% planner that ignores an OFF setting must fail before setup or solver runs.
stage=lower(char(s.study_stage));
if ~any(strcmp(stage,{'inner','rank25'})), return; end
field='study_inner_safeguard'; expected_stage='04_inner_off';
if strcmp(stage,'rank25')
    field='study_rank25_safeguard'; expected_stage='05_rank25_off';
end
requested=false;
if isfield(s,field), requested=u_flag(s.(field),field); end
if requested, return; end % An explicitly requested historical ON API remains available.
assert(isfield(plan,'stage') && strcmp(plan.stage,stage) && ...
    isfield(plan,'jobs') && ~isempty(plan.jobs) && ...
    isfield(plan,'unchecked_supplement') && isequal(plan.unchecked_supplement,true), ...
    'R4U:SupplementGuardNotApplied', ...
    ['%s=false was not implemented by the active planner (%s). ', ...
     'Install the root-level supplementary workflow files together; no solver was started.'], ...
    field,which('r4u_study_plan'));
[~,actual_stage]=fileparts(plan.stage_directory);
assert(strcmp(actual_stage,expected_stage),'R4U:SupplementGuardNotApplied', ...
    'Unchecked %s must use %s, not an old guarded result directory.',stage,expected_stage);
for k=1:numel(plan.jobs)
    cfg=plan.jobs(k).cfg;
    assert(isfield(cfg,'halpern_safeguard') && isequal(cfg.halpern_safeguard,false) && ...
        isfield(cfg,'acceptance') && strcmp(cfg.acceptance,'always'), ...
        'R4U:SupplementGuardNotApplied', ...
        '%s=false but job %d still enables guarded acceptance. No solver was started.',field,k);
end
fprintf('[supplement policy] %s: safeguard=OFF, acceptance=always; %d jobs, 0 guarded jobs. KKT at every actual iterate.\n', ...
    stage,numel(plan.jobs));
end

function cfgs = u_configurations(s,root)
% Validate the full batch before the first solver starts.
if s.local_linesearch_inherit_source
    % Permit both local ON and local OFF: a strict paired study can rerun
    % the identical input bank and budgets under the same patched source.
    s=u_inherit_local_source(s,root);
else
    assert(isempty(s.local_linesearch_max_iters_override),'R4U:LocalIterationOverride', ...
        'local_linesearch_max_iters_override is only for inherited source configurations; otherwise set max_iters directly.');
end
s.local_linesearch_mode=lower(u_text(s.local_linesearch_mode,'local_linesearch_mode',false));
assert(any(strcmp(s.local_linesearch_mode,{'minimum','descent_budget'})), ...
    'R4U:LocalLinesearchMode','local_linesearch_mode must be minimum or descent_budget.');
validateattributes(s.local_linesearch_decrease_fraction,{'numeric'}, ...
    {'real','finite','scalar','>',0,'<=',1},mfilename,'local_linesearch_decrease_fraction');
s.local_linesearch_decrease_fraction=double(s.local_linesearch_decrease_fraction);
validateattributes(s.dims,{'numeric'},{'real','finite','vector','numel',3,'integer','positive'},mfilename,'dims');
validateattributes(s.rank,{'numeric'},{'real','finite','scalar','integer','positive'},mfilename,'rank');
assert(all(s.dims>=s.rank),'R4U:Rank','Each dimension must be at least rank.');
assert(s.dims(3)>=2,'R4U:Dimensions', ...
    'The current three-way runner requires dims(3)>=2; MATLAB drops a trailing singleton dimension.');
validateattributes(s.datasets,{'numeric'},{'real','finite','scalar','integer','positive'},mfilename,'datasets');
validateattributes(s.starts,{'numeric'},{'real','finite','scalar','integer','positive','<=',999},mfilename,'starts');
% The existing seed spacing is 1000 per instance. Keep initial streams from
% overlapping the next instance's generation stream.
validateattributes(s.seed,{'numeric'},{'real','finite','scalar','integer','nonnegative'},mfilename,'seed');
assert(double(s.seed)+100000+1000*double(s.datasets)+double(s.starts)+50000000<=double(intmax('uint32')), ...
    'R4U:Seed','Derived data/start/order seeds exceed the MATLAB uint32 RNG range.');
validateattributes(s.xi,{'numeric'},{'real','finite','scalar','nonnegative'},mfilename,'xi');
validateattributes(s.max_time,{'numeric'},{'real','finite','scalar','positive'},mfilename,'max_time');
validateattributes(s.kkt_tolerance,{'numeric'},{'real','finite','scalar','positive'},mfilename,'kkt_tolerance');
s.halpern_safeguard=u_flag(s.halpern_safeguard,'halpern_safeguard');
if s.halpern_local_linesearch
    assert(~s.halpern_safeguard,'R4U:LocalLinesearchConflict', ...
        'Set halpern_safeguard=false when halpern_local_linesearch=true.');
    assert(s.xi>0,'R4U:LocalLinesearchRidge','Local line-search convergence uses fixed xi>0.');
end
validateattributes(s.check_interval,{'numeric'}, ...
    {'real','finite','scalar','integer','positive','<=',double(intmax('int32'))},mfilename,'check_interval');
validateattributes(s.gap_fraction,{'numeric'},{'real','finite','scalar','>',0,'<',1},mfilename,'gap_fraction');
validateattributes(s.recovery_threshold,{'numeric'},{'real','finite','scalar','positive'},mfilename,'recovery_threshold');
validateattributes(s.noise_levels,{'numeric'},{'real','finite','vector','numel',2,'>=',0,'<',100},mfilename,'noise_levels');
validateattributes(s.zero_fraction,{'numeric'},{'real','finite','scalar','>=',0,'<',1},mfilename,'zero_fraction');
native_integer_fields={'max_iters','inner_iters','lbfgs_memory','cg_max_iters'};
validateattributes(s.inner_tolerance,{'numeric'}, ...
    {'real','finite','scalar','>=',0,'<=',1},mfilename,'inner_tolerance');
for j=1:numel(native_integer_fields)
    name=native_integer_fields{j};
    validateattributes(s.(name),{'numeric'},{'real','finite','scalar','integer','positive','<=',double(intmax('int32'))},mfilename,name);
    s.(name)=double(s.(name));
end
if ~isempty(s.max_total_iters)
    validateattributes(s.max_total_iters,{'numeric'},{'real','finite','scalar','integer','positive','<=',double(intmax('int32'))},mfilename,'max_total_iters');
    s.max_total_iters=double(s.max_total_iters);
end
validateattributes(s.cg_tol,{'numeric'},{'real','finite','scalar','>',0,'<',1},mfilename,'cg_tol');
s.cg_tol=double(s.cg_tol);
kind = lower(u_text(s.factor_type,'factor_type',false));
assert(any(strcmp(kind,{'dense','sparse'})),'R4U:FactorType','factor_type must be dense or sparse.');
distribution = lower(u_text(s.noise_distribution,'noise_distribution',false));
assert(any(strcmp(distribution,{'half-normal','gaussian'})), ...
    'R4U:Noise','noise_distribution must be half-normal or gaussian.');
normalize = u_flag(s.normalize_data,'normalize_data');
label = u_text(s.run_name,'run_name',false);
assert(~isempty(regexp(label,'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')), ...
    'R4U:RunName','run_name must use letters, digits, underscores or hyphens and start with a letter/digit.');
if strcmp(kind,'dense') && s.rank>1
    validateattributes(s.collinearity,{'numeric'},{'real','finite','vector','nonempty','>=',0,'<=',1},mfilename,'collinearity');
    values = reshape(s.collinearity,1,[]);
    assert(numel(unique(values))==numel(values),'R4U:Cosine','Remove duplicate collinearity values.');
else
    assert(isempty(s.collinearity) || isscalar(s.collinearity), ...
        'R4U:Cosine','Sparse/rank-one factors do not have a controlled collinearity sweep.');
    values = NaN;
    fprintf('Column-cosine target is not applicable for %s rank-%d factors; c=NaN denotes N/A.\n',kind,s.rank);
end
requested_mode=lower(u_text(s.collinearity_mode,'collinearity_mode',false));
assert(any(strcmp(requested_mode,{'mean','pairwise'})),'R4U:CosineMode', ...
    'collinearity_mode must be pairwise or mean.');
mode_spec=struct('kind',kind,'rank',double(s.rank),'collinearity_mode',requested_mode);
collinearity_mode=r4_collinearity_mode(mode_spec);
if strcmp(collinearity_mode,'pairwise')
    assert(all(values<1),'R4U:Cosine', ...
        'Pairwise cosine must be below 1 to keep distinct factor columns.');
end
output_root = u_path(s.output_root,root,'output_root',true);
if isempty(output_root), output_root=fullfile(root,'allatonce','results'); end
explicit_output = u_path(s.new_output_dir,root,'new_output_dir',true);
source_dir = u_path(s.source_class_dir,root,'source_class_dir',true);
assert(numel(values)==1 || (isempty(explicit_output) && isempty(source_dir)), ...
    'R4U:Sweep','For a collinearity list, leave new_output_dir and source_class_dir empty.');
if ~isempty(source_dir)
    assert(isfile(fullfile(source_dir,'manifest.mat')),'R4U:InputSource', ...
        'source_class_dir must contain a compatible manifest and completed runs.');
end
methods = u_methods(s);
if s.halpern_local_linesearch
    nh=0;
    for k=1:numel(methods)
        spec=r4a_method_spec(methods{k});
        if spec.is_halpern
            nh=nh+1;
            assert(strcmp(spec.base_method,'AHALS'),'R4U:LocalLinesearchScope', ...
                'Local line search supports AHALS-H only. GN/L-BFGS-B may be standalone controls.');
        end
    end
    assert(nh>0,'R4U:LocalLinesearchScope','Select at least one AHALS-H variant.');
end
cfgs = cell(1,numel(values));
stamp = datestr(now,'yyyymmdd_HHMMSS');
for k=1:numel(values)
    cfg = r4a_class1_config('pilot');
    cfg.cases.dims = double(reshape(s.dims,1,[]));
    cfg.cases.rank = double(s.rank);
    cfg.cases.kind = kind;
    cfg.cases.collinearity = values(k);
    cfg.cases.collinearity_mode = collinearity_mode;
    cfg.cases.zero_fraction = double(s.zero_fraction);
    cfg.cases.noise_levels = double(reshape(s.noise_levels,1,[]));
    cfg.cases.noise_distribution = distribution;
    case_tag = kind;
    if isfinite(values(k))
        case_tag=[kind,'_',collinearity_mode,'_c',strrep(sprintf('%.6g',values(k)),'.','p')];
    end
    cfg.cases.name = [label,'_',case_tag];
    cfg.experiment = 'unified_halpern_manual_v1';
    cfg.reference_policies=struct('AHALS','exact_column_scan', ...
        'GN','certified_pg','LBFGSB','certified_pg','HER','native_her_restart');
    if s.halpern_local_linesearch
        cfg.reference_policies.AHALS='local_quadratic_segment';
        cfg.experiment='unified_halpern_local_linesearch_v1';
        if strcmp(s.local_linesearch_mode,'descent_budget')
            cfg.reference_policies.AHALS='local_descent_budget';
            cfg.experiment='unified_halpern_local_descent_budget_v1';
        end
    end
    reference_mode=lower(u_text(s.window_reference,'window_reference',false));
    assert(any(strcmp(reference_mode,{'certified_pg','native'})), ...
        'R4U:WindowReference','window_reference must be certified_pg or native.');
    protocol='unchecked';
    if s.halpern_safeguard
        protocol=sprintf('window_q%d_%s',s.check_interval,reference_mode);
    elseif s.halpern_local_linesearch
        protocol='local_linesearch';
        if strcmp(s.local_linesearch_mode,'descent_budget')
            protocol=['local_budget_theta',strrep(sprintf('%.6g',s.local_linesearch_decrease_fraction),'.','p')];
        end
    end
    cfg.suite = [cfg.cases.name,'_',protocol];
    cfg.datasets = double(s.datasets); cfg.starts = double(s.starts); cfg.seed = double(s.seed);
    cfg.xi = double(s.xi); cfg.normalize_data = normalize;
    cfg.max_iters = s.max_iters; cfg.max_time = double(s.max_time);
    cfg.stop_tolerance = double(s.kkt_tolerance); cfg.kkt_target = cfg.stop_tolerance;
    cfg.gap_fraction = double(s.gap_fraction); cfg.recovery_threshold = double(s.recovery_threshold);
    cfg.inner_iters = s.inner_iters; cfg.inner_tolerance = double(s.inner_tolerance);
    cfg.trace_objective = true;
    cfg.lbfgs_memory = s.lbfgs_memory; cfg.cg_max_iters = s.cg_max_iters; cfg.cg_tol = s.cg_tol;
    if ~isempty(s.max_total_iters), cfg.max_total_iters=s.max_total_iters; end
    if ~isempty(s.gn_delta)
        validateattributes(s.gn_delta,{'numeric'},{'real','finite','scalar','positive'},mfilename,'gn_delta');
        cfg.gn_delta=double(s.gn_delta);
    end
    cfg.methods = methods;
    cfg.source_class_dir = source_dir;
    cfg.halpern_safeguard = s.halpern_safeguard;
    cfg.halpern_local_linesearch = s.halpern_local_linesearch;
    cfg.local_linesearch_mode = s.local_linesearch_mode;
    cfg.local_linesearch_decrease_fraction = s.local_linesearch_decrease_fraction;
    cfg.local_linesearch_inherit_source = s.local_linesearch_inherit_source;
    cfg.local_linesearch_max_iters_override = s.local_linesearch_max_iters_override;
    cfg.check_interval = double(s.check_interval);
    if isfield(s,'safeguard_decrease_fraction')
        cfg.safeguard_decrease_fraction = s.safeguard_decrease_fraction;
    end
    cfg.window_reference = reference_mode;
    cfg.trace = true; cfg.store_trace_factors = false; cfg.resume = true;
    cfg = r4a_options(cfg);
    if isempty(explicit_output)
        prefix=fullfile(output_root,sprintf('%s_%02d_%s',cfg.suite,k,stamp));
        destination=prefix; suffix=0;
        while exist(destination,'file')~=0
            suffix=suffix+1; destination=sprintf('%s_%02d',prefix,suffix);
        end
    else
        destination=explicit_output;
        assert(exist(destination,'file')==0,'R4U:OutputExists', ...
            'New output directory already exists: %s. Use action=resume to continue it.',destination);
    end
    cfg.output_dir=destination; cfgs{k}=cfg;
end
end

function s=u_inherit_local_source(s,root)
% Clone the original objective, input construction and timed solver budgets.
% The prefix counts, method list, local-search policy and an explicitly
% supplied max_iters override remain manual.
source=u_path(s.source_class_dir,root,'source_class_dir',false);
filename=fullfile(source,'manifest.mat');
assert(isfile(filename),'R4U:LocalLinesearchSource','Missing source manifest: %s',filename);
loaded=load(filename,'cfg');
assert(isfield(loaded,'cfg')&&isstruct(loaded.cfg)&&isscalar(loaded.cfg), ...
    'R4U:LocalLinesearchSource','Source manifest lacks scalar cfg.');
old=loaded.cfg;
assert(isfield(old,'cases')&&isscalar(old.cases)&&old.cases.id==1, ...
    'R4U:LocalLinesearchSource','Select a synthetic single-class input bank (saved class id 1).');
spec=old.cases;
case_fields={'dims','rank','kind','collinearity','zero_fraction','noise_levels','noise_distribution'};
setting_fields={'dims','rank','factor_type','collinearity','zero_fraction','noise_levels','noise_distribution'};
for j=1:numel(case_fields)
    field=case_fields{j};
    assert(isfield(spec,field),'R4U:LocalLinesearchSource','Source case lacks %s.',field);
    s.(setting_fields{j})=spec.(field);
end
mode=r4_collinearity_mode(spec);
if any(strcmp(mode,{'pairwise','mean'})), s.collinearity_mode=mode;
else, s.collinearity_mode='pairwise'; end % not applicable for sparse/rank-one cases
required={'seed','normalize_data','xi','max_iters','max_time','inner_iters','inner_tolerance', ...
    'stop_tolerance','datasets','starts','kkt_target','stopping_rule'};
optional={'lbfgs_memory','cg_max_iters','cg_tol','max_total_iters','gn_delta', ...
    'check_interval','gap_fraction','recovery_threshold'};
assert(all(isfield(old,required)),'R4U:LocalLinesearchSource','Source lacks compatible solver-budget or KKT fields.');
assert(old.kkt_target==old.stop_tolerance&&strcmp(old.stopping_rule,'projected_kkt_relative_v1'), ...
    'R4U:LocalLinesearchSource','Source must use the current common projected-KKT stopping protocol.');
for field={'seed','normalize_data','xi','max_iters','max_time','inner_iters','inner_tolerance'}
    s.(field{1})=old.(field{1});
end
s.kkt_tolerance=old.stop_tolerance;
for field=optional
    if isfield(old,field{1}), s.(field{1})=old.(field{1}); end
end
if ~isempty(s.local_linesearch_max_iters_override)
    validateattributes(s.local_linesearch_max_iters_override,{'numeric'}, ...
        {'real','finite','scalar','integer','positive','<=',double(intmax('int32'))}, ...
        mfilename,'local_linesearch_max_iters_override');
    s.max_iters=double(s.local_linesearch_max_iters_override);
    % If the source used the standard auxiliary L-BFGS-B cap, preserve
    % its relation to the new outer cap rather than inheriting a stale cap.
    if isfield(old,'max_total_iters') && ...
            isequal(double(old.max_total_iters),100*(double(old.max_iters)+1))
        s.max_total_iters=100*(s.max_iters+1);
    end
    fprintf('[local source] Explicit max_iters override: saved %d -> requested %d.\n', ...
        old.max_iters,s.max_iters);
end
assert(s.datasets<=old.datasets&&s.starts<=old.starts,'R4U:LocalLinesearchSource', ...
    'Requested prefix %d x %d exceeds original bank %d x %d.', ...
    s.datasets,s.starts,old.datasets,old.starts);
s.source_class_dir=source;
fprintf('[local source] Inherited tensor/objective/solving protocol from %s.\n',source);
fprintf('[local source] Prefix %d/%d datasets and %d/%d starts, same saved data and U0.\n', ...
    s.datasets,old.datasets,s.starts,old.starts);
fprintf('[local source] Seed=%d, xi=%g, inner_iters=%d, inner_tol=%g, max_iters=%d, max_time=%g, KKT=%g.\n', ...
    s.seed,s.xi,s.inner_iters,s.inner_tolerance,s.max_iters,s.max_time,s.kkt_tolerance);
end

function methods = u_methods(s)
mode=lower(u_text(s.method_mode,'method_mode',false));
requested={};
switch mode
    case 'grid'
        bases=u_list(s.base_methods,'base_methods',true);
        standalone=u_list(s.standalone_methods,'standalone_methods',true);
        steps=u_list(s.steps,'steps',true);
        modifications=u_list(s.modifications,'modifications',true);
        histories=u_list(s.projections,'projections',true);
        assert(all(ismember(bases,{'AHALS','GN','L-BFGS-B'})),'R4U:Methods', ...
            'Select AHALS, GN and/or L-BFGS-B as acceleration bases.');
        assert(all(ismember(standalone,{'AHALS','HER','GN','L-BFGS-B'})), ...
            'R4U:Methods','standalone_methods may contain AHALS, HER, GN, L-BFGS-B.');
        assert(all(ismember(steps,{'HA','HFA','HFB','HC'})),'R4U:Methods','steps must use HA, HFA, HFB, HC.');
        assert(all(ismember(modifications,{'N','E','R'})) && all(ismember(histories,{'BF','AF'})), ...
            'R4U:Methods','Use N/E/R and BF/AF.');
        if any(~strcmp(steps,'HC'))
            assert(~isempty(modifications) && ~isempty(histories), ...
                'R4U:Methods','Dynamic steps require at least one modification and projection setting.');
        end
        for b=1:numel(bases)
            requested{end+1}=bases{b}; %#ok<AGROW>
            for h=1:numel(steps)
                if strcmp(steps{h},'HC')
                    requested{end+1}=[bases{b},'-HC-N-BF']; %#ok<AGROW>
                else
                    for m=1:numel(modifications)
                        for p=1:numel(histories)
                            requested{end+1}=strjoin({bases{b},steps{h},modifications{m},histories{p}},'-'); %#ok<AGROW>
                        end
                    end
                end
            end
        end
        requested=[requested,standalone];
        assert(~isempty(requested),'R4U:Methods','Select at least one method.');
    case 'custom'
        requested=u_list(s.custom_methods,'custom_methods',false);
    otherwise
        error('R4U:Methods','method_mode must be grid or custom.');
end
methods={};
for k=1:numel(requested)
    spec=r4a_method_spec(requested{k});
    if ~any(strcmp(spec.id,methods)), methods{end+1}=spec.id; end %#ok<AGROW>
end
bases=u_bases(methods);
missing=bases(~ismember(bases,methods));
if ~isempty(missing)
    fprintf('Adding required unaccelerated controls: %s\n',strjoin(missing,', '));
    methods=[missing,methods];
end
end

function bases = u_bases(methods)
methods=u_list(methods,'methods',false); bases={};
for k=1:numel(methods)
    spec=r4a_method_spec(methods{k});
    if ~any(strcmp(spec.base_method,bases)), bases{end+1}=spec.base_method; end %#ok<AGROW>
end
end

function u_print(cfg,index,total)
fprintf('\n[%d/%d] %s\n',index,total,cfg.cases.name);
fprintf('Factors=%s; dimensions=[%d %d %d]; rank=%d.\n', ...
    cfg.cases.kind,cfg.cases.dims,cfg.cases.rank);
if strcmp(cfg.cases.kind,'sparse')
    fprintf('Zero probability=%g; column cosine is not controlled.\n',cfg.cases.zero_fraction);
elseif cfg.cases.rank>1
    fprintf('Target %s column cosine=%.6g; dense-factor zero probability is not used.\n', ...
        r4_collinearity_mode(cfg.cases),cfg.cases.collinearity);
else
    fprintf('Rank one: column cosine is not applicable.\n');
end
fprintf('Observation noise=[%g %g] (%s); ridge xi=%g; normalize=%d; seed=%d.\n', ...
    cfg.cases.noise_levels,cfg.cases.noise_distribution,cfg.xi,cfg.normalize_data,cfg.seed);
fprintf('%d instances x %d shared starts x %d methods = %d solver runs.\n', ...
    cfg.datasets,cfg.starts,numel(cfg.methods),cfg.datasets*cfg.starts*numel(cfg.methods));
fprintf('Per run: max_iters=%d; max_time=%g s; KKT=%g at every actual point.\n', ...
    cfg.max_iters,cfg.max_time,cfg.stop_tolerance);
if cfg.halpern_safeguard
    reference_mode='native';
    if isfield(cfg,'window_reference'), reference_mode=cfg.window_reference; end
    fprintf('Halpern acceptance: periodic window q=%d, theta=%.8g.\n', ...
            cfg.check_interval,cfg.safeguard_decrease_fraction);
    fprintf('References: AHALS=exact column scan; GN/L-BFGS-B=%s.\n',reference_mode);
elseif isfield(cfg,'halpern_local_linesearch') && cfg.halpern_local_linesearch
    local_mode='minimum'; % Historical local-search manifests have no submode.
    if isfield(cfg,'local_linesearch_mode'), local_mode=cfg.local_linesearch_mode; end
    if strcmp(local_mode,'descent_budget')
        fprintf('Halpern acceptance: local descent_budget, theta=%g (no periodic scan).\n', ...
            cfg.local_linesearch_decrease_fraction);
    else
        fprintf('Halpern acceptance: local minimum (analytic quadratic minimizer; no periodic scan).\n');
    end
else
    fprintf('Halpern acceptance: always (unchecked).\n');
end
if any(ismember(u_bases(cfg.methods),{'AHALS','HER'}))
    fprintf('AHALS/HER inner cap=%d; preserved norm-change ratio=%g.\n', ...
        cfg.inner_iters,cfg.inner_tolerance);
end
fprintf('One dense observation tensor alone occupies approximately %.3f GiB.\n',prod(cfg.cases.dims)*8/1024^3);
fprintf('Methods: %s\n',strjoin(cfg.methods,', '));
fprintf('Output: %s\n',cfg.output_dir);
if ~isempty(cfg.source_class_dir), fprintf('Import compatible inputs from: %s\n',cfg.source_class_dir); end
end

function u_prepare_environment(s,bases,root)
% One-click setup; no installation script needs a separate manual run.
if s.auto_setup
    mingw_root=u_text(s.mingw_root,'mingw_root',true); %#ok<NASGU>
    lbfgsb_root=u_path(s.lbfgsb_root,root,'lbfgsb_root',true); %#ok<NASGU>
    tensorlab_root=u_path(s.tensorlab_root,root,'tensorlab_root',true); %#ok<NASGU>
    requirements_selected_bases=bases; %#ok<NASGU>
    run(fullfile(root,'requirements.m'));
end
u_solver_paths(s,bases,root);
end

function checks=u_checks(bases,cfg)
checks=struct();
external=bases(ismember(bases,{'GN','L-BFGS-B'}));
blocks=bases(ismember(bases,{'AHALS','HER'}));
if ~isempty(blocks)
    checks.block=r4a_check_block(blocks);
    assert(checks.block.passed);
end
if ~isempty(external)
    checks.external=r4a_check(external); assert(checks.external.passed);
    if cfg.halpern_safeguard
        checks.periodic_window=r4a_check_window(external);
        assert(checks.periodic_window.passed);
        checks.native_recovery=r4a_check_recovery(external);
        assert(checks.native_recovery.passed);
    end
end
if isfield(cfg,'halpern_local_linesearch') && cfg.halpern_local_linesearch
    checks.local_linesearch=test_local_halpern_linesearch();
    assert(checks.local_linesearch.passed);
    checks.local_descent_budget=test_local_halpern_budget();
    assert(checks.local_descent_budget.passed);
end
checks.passed=true;
end

function u_solver_paths(s,bases,root)
% Set up only the requested engines. Never compile from this launcher.
if any(strcmp(bases,'GN'))
    folder=u_package(s.tensorlab_root,'tensorlab',root);
    assert(~isempty(folder),'R4U:Tensorlab', ...
        'Set settings.tensorlab_root to the folder containing nlsb_gndl.m.');
    addpath(genpath(folder),'-begin');
end
if any(strcmp(bases,'L-BFGS-B'))
    folder=u_package(s.lbfgsb_root,'lbfgsb',root);
    if ~isempty(folder)
        metadata=fullfile(root,'allatonce','generated','r4a_lbfgsb_build.mat');
        if isfile(metadata)
            record=load(metadata,'build_info');
            if isfield(record,'build_info') && isfield(record.build_info,'source_root')
                [a,selected]=fileattrib(folder);
                [b,compiled]=fileattrib(record.build_info.source_root);
                same=a && b;
                if same
                    if ispc, same=strcmpi(selected.Name,compiled.Name);
                    else, same=strcmp(selected.Name,compiled.Name); end
                end
                assert(same,'R4U:LBFGSBInstallation', ...
                    ['The selected L-BFGS-B root differs from the existing hook build. ', ...
                     'Run r4a_build_lbfgsb with the selected source root before switching installations.']);
            end
        end
        addpath(fullfile(folder,'Matlab'),'-begin');
    end
end
r4a_setup();
end

function folder = u_package(requested,kind,root)
requested=u_path(requested,root,[kind,'_root'],true);
if ~isempty(requested)
    assert(u_package_valid(requested,kind),'R4U:Package','Invalid %s package directory: %s.',kind,requested);
    folder=requested; return;
end
candidates={};
if strcmp(kind,'tensorlab')
    current=which('nlsb_gndl');
    if ~isempty(current), candidates{end+1}=fileparts(current); end
    patterns={'tensorlab*','Tensorlab*','TensorLab*'};
else
    metadata=fullfile(root,'allatonce','generated','r4a_lbfgsb_build.mat');
    if isfile(metadata)
        loaded=load(metadata,'build_info');
        if isfield(loaded,'build_info') && isfield(loaded.build_info,'source_root')
            candidates{end+1}=loaded.build_info.source_root;
        end
    end
    current=which('lbfgsb_wrapper');
    if ~isempty(current), candidates{end+1}=fileparts(fileparts(current)); end
    patterns={'L-BFGS-B-C*','lbfgsb*'};
end
% A previously selected valid installation has priority.
for k=1:numel(candidates)
    if u_package_valid(candidates{k},kind), folder=candidates{k}; return; end
end
candidates={}; locations={root,fullfile(root,'external'),fullfile(root,'toolboxes'),fileparts(root)};
for j=1:numel(locations)
    for p=1:numel(patterns)
        entries=dir(fullfile(locations{j},patterns{p}));
        for k=1:numel(entries)
            candidate=fullfile(entries(k).folder,entries(k).name);
            if entries(k).isdir && u_package_valid(candidate,kind)
                candidates{end+1}=candidate; %#ok<AGROW>
            end
        end
    end
end
if ispc
    [~,keep]=unique(lower(string(candidates)),'stable'); candidates=candidates(keep);
else
    candidates=unique(candidates,'stable');
end
assert(numel(candidates)<=1,'R4U:Packages', ...
    'Multiple %s installations found; set the corresponding settings path explicitly.',kind);
folder=''; if ~isempty(candidates), folder=candidates{1}; end
end

function yes = u_package_valid(folder,kind)
yes=false; if isempty(folder) || ~isfolder(folder), return; end
if strcmp(kind,'tensorlab')
    names={'nlsb_gndl.m','cpdgen.m','mtkrprod.m','mpcg.m'};
    yes=all(cellfun(@(name)isfile(fullfile(folder,name)),names));
else
    yes=isfolder(fullfile(folder,'Matlab')) && isfile(fullfile(folder,'src','lbfgsb.c'));
end
end

function u_generation_summary(outdir,cfg)
data=load(fullfile(outdir,'instances','c01_d001.mat'),'generation');
g=data.generation;
fprintf('First instance: actual relative observation noise=%g; zero fractions=%s.\n', ...
    g.relative_noise,mat2str(g.zero_fraction,4));
disp(array2table(g.collinearity,'VariableNames',{'MeanCosine','MinCosine','MaxCosine'}, ...
    'RowNames',{'Mode1','Mode2','Mode3'}));
if strcmp(cfg.cases.kind,'dense') && cfg.cases.rank>1
    mode=r4_collinearity_mode(cfg.cases);
    if strcmp(mode,'pairwise')
        error_per_mode=max(abs(g.collinearity(:,2:3)-cfg.cases.collinearity),[],2);
        assert(all(error_per_mode<1e-10), ...
            'R4U:GeneratedCosine','A stored factor column pair misses the prescribed cosine.');
    else
        assert(all(abs(g.collinearity(:,1)-cfg.cases.collinearity)<1e-3), ...
            'R4U:GeneratedCosine','The stored mean column cosine target is inconsistent.');
    end
end
end

function values = u_list(value,name,allow_empty)
if ischar(value) || isstring(value), value=cellstr(value); end
assert(iscell(value) && (isvector(value) || isempty(value)), ...
    'R4U:List','%s must be a cell/string list.',name);
assert(allow_empty || ~isempty(value),'R4U:List','%s must not be empty.',name);
values=cell(1,numel(value));
for k=1:numel(value), values{k}=upper(strtrim(u_text(value{k},name,false))); end
end

function text = u_text(value,name,allow_empty)
if isstring(value) && isscalar(value), value=char(value); end
assert(ischar(value) && (isrow(value) || isempty(value)), ...
    'R4U:Text','%s must be a character row or scalar string.',name);
text=strtrim(value);
assert(allow_empty || ~isempty(text),'R4U:Text','%s must not be empty.',name);
end

function value = u_flag(value,name)
assert(isscalar(value) && (islogical(value) || ...
    (isnumeric(value) && isreal(value) && isfinite(value) && any(value==[0,1]))), ...
    'R4U:Logical','%s must be true or false.',name);
value=logical(value);
end

function value = u_path(value,root,name,allow_empty)
value=u_text(value,name,allow_empty);
if isempty(value), return; end
absolute=startsWith(value,'/') || startsWith(value,'\') || ...
    ~isempty(regexp(value,'^[A-Za-z]:[\\/]','once'));
if ~absolute, value=fullfile(root,value); end
end
