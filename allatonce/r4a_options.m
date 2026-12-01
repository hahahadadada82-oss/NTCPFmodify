function opts = r4a_options(opts)
%R4A_OPTIONS Shared budgets for the whole-variable exploratory extension.
% No objective acceptance test is added: all finite Halpern candidates are
% adopted. The common regularized KKT test is still made at every actual
% iterate. Native globalization constructs T before this outer transform.
if nargin==0, opts=struct; end
opts=r4_options(opts);
if ~isfield(opts,'acceptance'), opts.acceptance='always'; end
if ~strcmpi(opts.acceptance,'always')
    error('R4A:Acceptance','This extension implements acceptance=always (check=0) only.');
end
if isfield(opts,'halpern_safeguard') && opts.halpern_safeguard
    error('R4A:Acceptance','This experiment uses check=0. The blockwise checkpoint theorem is not transferred to this extension.');
end
opts.acceptance='always'; opts.halpern_safeguard=false;
% The complete trace is required for paired time-to-target analysis.
opts.trace=true;
end
