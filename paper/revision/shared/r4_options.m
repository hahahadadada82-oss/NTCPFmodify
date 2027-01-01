function opts = r4_options(opts)
%R4_OPTIONS Validate common budgets; retain method-specific options.
if nargin == 0 || isempty(opts), opts = struct; end
if ~isstruct(opts) || ~isscalar(opts)
    error('R4:Options','opts must be a scalar struct.');
end
defaults = struct('max_iters',5000,'max_time',60,'gtol',1e-8, ...
    'ftol',1e-14,'xtol',1e-10,'trace',true,'lbfgs_memory',10, ...
    'cg_max_iters',15,'cg_tol',1e-6,'store_trace_factors',false, ...
    'stop_tolerance',1e-6,'safeguard_decrease_fraction',0.1);
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(opts,names{k}), opts.(names{k}) = defaults.(names{k}); end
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
