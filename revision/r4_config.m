function cfg = r4_config(suite)
% Explicit, reproducible settings for the reviewer-4 experiments.
% These are proposed revision settings, not the settings of archived figures.
if nargin == 0, suite = 'smoke'; end
cfg.suite = char(suite);
cfg.seed = 35512;
cfg.methods = r4_method_ids();
cfg.datasets = 20;
cfg.starts = 20;
cfg.max_time = 60;
cfg.max_iters = 5000;
cfg.inner_iters = 1000;
cfg.inner_tolerance = 0.1; % retain the original fixed squared-update-ratio delta
cfg.inner_solver = 'ridge_ahals_squared_update_v1';
cfg.inner_stopping_rule = 'original_squared_update_ratio_v1';
cfg.check_interval = 5;
cfg.halpern_safeguard = false; % formal tau runs accept every Halpern update directly
cfg.history = 'BF'; % legacy bare-name fallback; explicit method IDs override it
cfg.xi = 1e-10;
cfg.normalize_data = true;
cfg.trace_objective = true; % every accepted-point KKT/objective observation is timed
cfg.store_trace_factors = false; % accepted snapshots only for a separate median study
cfg.gtol = 1e-8;
cfg.ftol = 1e-14;
cfg.xtol = 1e-10;
cfg.stop_tolerance = 1e-6; % same normalized projected-gradient target for every method/class
cfg.stopping_rule = 'projected_kkt_relative_v1';
cfg.gamma_rule = 'previous_correction_budget_v1';
cfg.profile_target = 'kkt';
cfg.kkt_target = cfg.stop_tolerance;
cfg.gap_fraction = 1e-4;
cfg.recovery_threshold = 1e-8;
cfg.output_dir = '';
cfg.resume = true;
cfg.cases = paper_cases();
switch lower(char(suite))
    case 'paper'
        % Main tau protocol: 10 tensors x 10 shared starts in every class.
        cfg.datasets = 10; cfg.starts = 10;
        cfg.max_iters = 1000;
        cfg.inner_iters = 500;
    case 'smoke'
        cfg.datasets = 1; cfg.starts = 2;
        cfg.max_time = 2; cfg.max_iters = 20; cfg.inner_iters = 5;
        cfg.cases = cfg.cases(1);
        cfg.cases.dims = [8,9,10]; cfg.cases.rank = 3;
    case 'hard'
        cfg.datasets = 10; cfg.starts = 10;
        cfg.cases = repmat(cfg.cases(1),1,4);
        for k = 1:4
            cfg.cases(k).id = 10+k;
            cfg.cases(k).name = sprintf('hard_%d',k);
            cfg.cases(k).dims = [50,50,50];
            cfg.cases(k).rank = 10;
            cfg.cases(k).collinearity = 0.95 + 0.04*(k>2);
            cfg.cases(k).noise_levels = [3,3]*mod(k+1,2);
            cfg.cases(k).noise_distribution = 'gaussian';
        end
    case 'accuracy'
        cfg.cases = cfg.cases([1,3,5,7,9]);
        % Keep the same ridge objective. Noiseless data and stricter
        % accuracy budgets do not remove the regularization coefficient.
        cfg.max_time = 120; cfg.max_iters = 10000;
        cfg.gtol = 1e-12; cfg.ftol = 0; cfg.xtol = 1e-14;
    case 'ablation'
        cfg.cases = cfg.cases(1:2);
        cfg.datasets = 5; cfg.starts = 10;
        specs = r4_method_specs(cfg.methods);
        cfg.methods = cfg.methods(~ismember({specs.family},{'L-BFGS-B','GN'}));
    otherwise
        error('r4_config:Suite','Unknown suite: %s',suite);
end
end

function cases = paper_cases()
base = struct('id',1,'name','','kind','dense','dims',[50,50,50], ...
    'rank',5,'collinearity',0.8,'zero_fraction',0.8, ...
    'noise_levels',[0,0],'noise_distribution','half-normal');
cases = repmat(base,1,10);
for k = 1:10
    cases(k).id = k;
    cases(k).name = sprintf('class_%02d',k);
    cases(k).noise_levels = [3,3]*mod(k+1,2);
    if k>=3, cases(k).dims = [120,120,100]; cases(k).collinearity=0.1; end
    if k==5 || k==6, cases(k).rank = 27; end
    if k>=7
        cases(k).kind = 'sparse';
        cases(k).noise_distribution = 'gaussian';
    end
    if k>=9, cases(k).rank = 25; end
end
end
