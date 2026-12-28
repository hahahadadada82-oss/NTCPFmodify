function [U,V,W,timemax,itermax,inneritermax,stepmethod,modify,projchoose,epsilon,isStore,Ustore,Vstore,Wstore,xi,settings] = ini(opt,r)
% Shared initialization for the revised HALS/Halpern/HER comparisons.
% The first sixteen outputs preserve the legacy interface. The final struct
% contains explicit tracing/inner-tolerance options. xi defaults to zero for
% legacy empirical runs; the positive-ridge theorem requires xi>0.

if nargin < 1 || isempty(opt), opt = struct(); end
if ~isstruct(opt) || ~isscalar(opt)
    error('ini:InvalidOptions','opt must be a scalar struct.');
end
if ~isscalar(r) || ~isfinite(r) || r < 1 || r ~= floor(r)
    error('ini:InvalidRank','r must be a positive integer.');
end
if ~all(isfield(opt,{'U','V','W'}))
    error('ini:MissingFactors','Supply opt.U, opt.V, and opt.W.');
end
U = opt.U; V = opt.V; W = opt.W;
for factor = {U,V,W}
    A = factor{1};
    if ~isa(A,'double') || ~ismatrix(A) || ~isreal(A) || ...
            size(A,2) ~= r || size(A,1) < 1 || any(~isfinite(A(:)))
        error('ini:InvalidFactors','Initial factors must be finite real double matrices with r columns.');
    end
end
U = max(U,0); V = max(V,0); W = max(W,0);
xi = option(opt,'xi',0);
epsilon = option(opt,'epsilon',1e-6);
timemax = option(opt,'timemax',60);
itermax = option(opt,'itermax',5000);
inneritermax = option(opt,'inneritermax',1000);
nonnegative_scalar(xi,'xi');
nonnegative_scalar(epsilon,'epsilon');
if ~isscalar(timemax) || isnan(timemax) || timemax <= 0
    error('ini:InvalidTime','timemax must be positive (Inf is allowed).');
end
positive_integer(itermax,'itermax');
positive_integer(inneritermax,'inneritermax');
stepmethod = upper(char(option(opt,'stepmethod','HFB')));
if strcmp(stepmethod,'COMMON'), stepmethod = 'HC'; end
if strcmp(stepmethod,'AHALS'), stepmethod = 'BASE'; end
if ~any(strcmp(stepmethod,{'BASE','HC','HA','HFA','HFB'}))
    error('ini:InvalidMethod','Use BASE, HC, HA, HFA, or HFB.');
end
modify = upper(char(option(opt,'modify','N')));
if strcmp(modify,'NONE'), modify='N'; end
if ~any(strcmp(modify,{'N','E','R'}))
    error('ini:InvalidModification','Use N, E, or R for the reference adjustment.');
end
legacy_history = option(opt,'projchoose','BF');
projchoose = normalize_history(legacy_history);
if isfield(opt,'reference_history') && ~isempty(opt.reference_history)
    chosen = normalize_history(opt.reference_history);
    if isfield(opt,'projchoose') && ~isempty(opt.projchoose) && ~strcmp(chosen,projchoose)
        error('ini:ConflictingHistory','reference_history and projchoose disagree.');
    end
    projchoose = chosen;
end
isStore = logical_option(opt,'isStore',false);
Ustore = []; Vstore = []; Wstore = [];
if isStore
    Ustore = zeros(size(U,1),r,itermax);
    Vstore = zeros(size(V,1),r,itermax);
    Wstore = zeros(size(W,1),r,itermax);
end
settings.inner_tolerance = option(opt,'inner_tolerance',0.1);
if ~isnumeric(settings.inner_tolerance) || ~isreal(settings.inner_tolerance) || ...
        ~isscalar(settings.inner_tolerance) || ~isfinite(settings.inner_tolerance) || ...
        settings.inner_tolerance<0 || settings.inner_tolerance>1
    error('ini:AHALSInnerTolerance', ...
        ['inner_tolerance must be a real finite scalar in [0,1]. ', ...
         'It is the Frobenius-norm ratio; the kernel squares it internally.']);
end
settings.inner_tolerance=double(settings.inner_tolerance);
settings.check_interval = option(opt,'check_interval',5);
positive_integer(settings.check_interval,'check_interval');
settings.safeguard_decrease_fraction = option(opt,'safeguard_decrease_fraction',0.1);
theta=settings.safeguard_decrease_fraction;
if ~(isnumeric(theta) && isreal(theta) && isscalar(theta) && isfinite(theta) && ...
        theta>0 && theta<=1)
    error('ini:SafeguardFraction','safeguard_decrease_fraction must lie in (0,1].');
end
settings.safeguard_decrease_fraction=double(theta);
settings.trace_objective = logical_option(opt,'trace_objective',false);
settings.diagnostic_local = logical_option(opt,'diagnostic_local',false);
settings.min_iter = option(opt,'min_iter',0);
if ~isscalar(settings.min_iter) || ~isfinite(settings.min_iter) || ...
        settings.min_iter < 0 || settings.min_iter ~= floor(settings.min_iter)
    error('ini:InvalidMinimumIterations','min_iter must be a nonnegative integer.');
end
settings.reference_history = lower(projchoose);
end

function value = option(opt,name,default)
if isfield(opt,name) && ~isempty(opt.(name)), value = opt.(name); else, value = default; end
end

function value = logical_option(opt,name,default)
value = option(opt,name,default);
if ~isscalar(value) || ~(islogical(value) || isnumeric(value)) || ...
        ~isfinite(value) || ~(value==0 || value==1)
    error('ini:InvalidBoolean','%s must be true or false.',name);
end
value = logical(value);
end

function nonnegative_scalar(value,name)
if ~isscalar(value) || ~isreal(value) || ~isfinite(value) || value < 0
    error('ini:InvalidScalar','%s must be finite and nonnegative.',name);
end
end

function positive_integer(value,name)
if ~isscalar(value) || ~isfinite(value) || value < 1 || value ~= floor(value)
    error('ini:InvalidInteger','%s must be a positive integer.',name);
end
end

function history = normalize_history(value)
value = upper(char(value));
if any(strcmp(value,{'BF','BEFORE','OPERATOR','OPERATOR_OUTPUT'}))
    history = 'OPERATOR';
elseif any(strcmp(value,{'AF','AFTER','ITERATE','ACCEPTED_ITERATE'}))
    history = 'ITERATE';
else
    error('ini:InvalidHistory','Use operator/BF or iterate/AF for the coefficient history.');
end
end
