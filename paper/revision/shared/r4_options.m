function opts = r4_options(opts)
%R4_OPTIONS Validate common budgets; retain method-specific options.
if nargin == 0 || isempty(opts), opts = struct; end
if ~isstruct(opts) || ~isscalar(opts)
    error('R4:Options','opts must be a scalar struct.');
end
defaults = struct('max_iters',5000,'max_time',60,'gtol',1e-8, ...
    'ftol',1e-14,'xtol',1e-10,'trace',true,'lbfgs_memory',10, ...
    'cg_max_iters',15,'cg_tol',1e-6,'store_trace_factors',false, ...
    'stop_tolerance',1e-6,'safeguard_decrease_fraction',0.1, ...
    'halpern_local_linesearch',false,'local_linesearch_mode','minimum', ...
    'local_linesearch_decrease_fraction',0.5);
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(opts,names{k}), opts.(names{k}) = defaults.(names{k}); end
end
% Independent local quadratic-segment acceptance; never combine it with
% periodic rollback. Keep the old/default unchecked paths unchanged.
value=opts.halpern_local_linesearch;
if ~(isscalar(value) && (islogical(value) || ...
        (isnumeric(value) && isreal(value) && isfinite(value) && any(value==[0,1]))))
    error('R4:LocalLinesearchFlag','halpern_local_linesearch must be scalar true or false.');
end
opts.halpern_local_linesearch=logical(value);
value=opts.local_linesearch_mode;
if ~((ischar(value) && isrow(value)) || (isstring(value) && isscalar(value)))
    error('R4:LocalLinesearchMode','local_linesearch_mode must be minimum or descent_budget.');
end
opts.local_linesearch_mode=lower(strtrim(char(value)));
if ~any(strcmp(opts.local_linesearch_mode,{'minimum','descent_budget'}))
    error('R4:LocalLinesearchMode','local_linesearch_mode must be minimum or descent_budget.');
end
theta=opts.local_linesearch_decrease_fraction;
if ~(isnumeric(theta) && isreal(theta) && isscalar(theta) && ...
        isfinite(theta) && theta>0 && theta<=1)
    error('R4:LocalLinesearchFraction','local_linesearch_decrease_fraction must lie in (0,1].');
end
opts.local_linesearch_decrease_fraction=double(theta);
if opts.halpern_local_linesearch && isfield(opts,'halpern_safeguard')
    value=opts.halpern_safeguard;
    assert(isscalar(value) && (islogical(value) || ...
        (isnumeric(value) && isreal(value) && isfinite(value) && any(value==[0,1]))), ...
        'R4:SafeguardFlag','halpern_safeguard must be scalar true or false.');
    assert(~logical(value),'R4:LocalLinesearchConflict', ...
        'Choose local line search OR periodic safeguard, not both.');
end
theta=opts.safeguard_decrease_fraction;
if ~(isnumeric(theta) && isreal(theta) && isscalar(theta) && isfinite(theta) && ...
        theta>0 && theta<=1)
    error('R4:SafeguardFraction','safeguard_decrease_fraction must lie in (0,1].');
end
opts.safeguard_decrease_fraction=double(theta);
if ~isfield(opts,'max_total_iters')
    opts.max_total_iters = 100*(opts.max_iters+1);
end
integers = {'max_iters','max_total_iters','lbfgs_memory','cg_max_iters'};
for k = 1:numel(integers)
    value = opts.(integers{k});
    if ~(isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value) && ...
            value >= 1 && value == floor(value))
        error('R4:Options','%s must be a positive integer.',integers{k});
    end
end
if opts.max_iters > intmax('int32') || opts.max_total_iters > intmax('int32')
    error('R4:Options','L-BFGS-B iteration budgets must fit in int32.');
end
% gtol/ftol/xtol are retained for old configuration files, but do not stop
% the formal adapters. All methods use stop_tolerance and the same helper.
nonnegative = {'gtol','ftol','xtol','stop_tolerance'};
for k = 1:numel(nonnegative)
    value = opts.(nonnegative{k});
    if ~(isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value) && value >= 0)
        error('R4:Options','%s must be a finite nonnegative scalar.',nonnegative{k});
    end
end
if ~(isnumeric(opts.max_time) && isreal(opts.max_time) && isscalar(opts.max_time) && ...
        ~isnan(opts.max_time) && opts.max_time > 0)
    error('R4:Options','max_time must be positive; Inf disables this budget.');
end
if ~(isnumeric(opts.cg_tol) && isreal(opts.cg_tol) && isscalar(opts.cg_tol) && ...
        isfinite(opts.cg_tol) && opts.cg_tol > 0 && opts.cg_tol < 1)
    error('R4:Options','cg_tol must lie strictly between zero and one.');
end
if ~(isscalar(opts.trace) && (islogical(opts.trace) || ...
        (isnumeric(opts.trace) && any(opts.trace == [0,1]))))
    error('R4:Options','trace must be scalar true or false.');
end
opts.trace = logical(opts.trace);
value=opts.store_trace_factors;
if ~(isscalar(value) && (islogical(value) || ...
        (isnumeric(value) && isreal(value) && any(value==[0,1]))))
    error('R4:Options','store_trace_factors must be scalar true or false.');
end
opts.store_trace_factors=logical(value);
end
