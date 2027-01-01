function opts = r4a_options(opts)
%R4A_OPTIONS Shared budgets for the whole-variable exploratory extension.
% halpern_safeguard enables periodic checkpoint acceptance. The common
% regularized KKT test is made at EVERY actual iterate in either mode.
% Native globalization constructs T before this outer transform.
% r4_options validates safeguard_decrease_fraction in (0,1], default 0.1.
if nargin==0, opts=struct; end
opts=r4_options(opts);
mode='always';
if isfield(opts,'acceptance')
    value=opts.acceptance;
    if ~((ischar(value) && isrow(value)) || (isstring(value) && isscalar(value)))
        error('R4A:Acceptance','acceptance must be always or periodic_window.');
    end
    mode=lower(char(value));
    if ~any(strcmp(mode,{'always','periodic_window'}))
        error('R4A:Acceptance','acceptance must be always or periodic_window.');
    end
end
if isfield(opts,'halpern_safeguard')
    value=opts.halpern_safeguard;
    if ~(isscalar(value) && (islogical(value) || ...
            (isnumeric(value) && isreal(value) && any(value==[0,1]))))
        error('R4A:WindowOptions','halpern_safeguard must be scalar true or false.');
    end
    % This public switch is authoritative, including when a caller edits a
    % previously normalized configuration that already has acceptance set.
    enabled=logical(value);
else
    enabled=strcmp(mode,'periodic_window');
end
if ~isfield(opts,'check_interval'), opts.check_interval=5; end
q=opts.check_interval;
if ~(isnumeric(q) && isreal(q) && isscalar(q) && isfinite(q) && ...
        q>=1 && q==floor(q) && q<=double(intmax('int32')))
    error('R4A:WindowOptions','check_interval must be a positive integer; use halpern_safeguard=false to disable checks.');
end
opts.check_interval=double(q);
if ~isfield(opts,'window_reference'), opts.window_reference='certified_pg'; end
value=opts.window_reference;
if ~((ischar(value) && isrow(value)) || (isstring(value) && isscalar(value)))
    error('R4A:WindowOptions','window_reference must be certified_pg or native.');
end
opts.window_reference=lower(char(value));
if ~any(strcmp(opts.window_reference,{'certified_pg','native'}))
    error('R4A:WindowOptions','window_reference must be certified_pg or native.');
end
if enabled && ~strcmp(opts.window_reference,'certified_pg')
    error('R4A:UncertifiedWindow', ...
        ['New sliding-window runs require window_reference=''certified_pg''. ', ...
        'The old native-only reference is supported for historical analysis, ', ...
        'not for a new run claiming checkpoint stationarity.']);
end
if enabled && strcmp(opts.window_reference,'certified_pg') && isfield(opts,'xi')
    if ~(isnumeric(opts.xi) && isreal(opts.xi) && isscalar(opts.xi) && ...
            isfinite(opts.xi) && opts.xi>0)
        error('R4A:CertifiedXi','The certified checkpoint configuration requires fixed xi>0.');
    end
end
opts.halpern_safeguard=enabled;
opts.acceptance='always';
if enabled, opts.acceptance='periodic_window'; end
% The complete trace is required for paired time-to-target analysis.
opts.trace=true;
end
