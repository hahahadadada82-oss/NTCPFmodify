function [beta,betamax,gamma,gamma_b,eta,projMode] = ini_her(opt)
% HER extrapolation parameters. The mixed-point restart structure is retained;
% herBCD selects the common regularized objective or explicit legacy fit audit.
if nargin < 1 || isempty(opt), opt = struct(); end
beta = option(opt,'beta',0.8);
betamax = option(opt,'betamax',1);
gamma = option(opt,'gamma',1.05);
gamma_b = option(opt,'gamma_b',1.01);
eta = option(opt,'eta',1.5);
projMode = option(opt,'projMode',[1,1,1]);
values = {beta,betamax,gamma,gamma_b,eta};
for k = 1:numel(values)
    x = values{k};
    if ~isscalar(x) || ~isreal(x) || ~isfinite(x)
        error('ini_her:InvalidParameter','HER parameters must be finite real scalars.');
    end
end
if beta < 0 || beta > 1 || betamax < beta || betamax > 1
    error('ini_her:InvalidBeta','Require 0 <= beta <= betamax <= 1.');
end
if gamma_b <= 1 || gamma < gamma_b || eta < gamma
    error('ini_her:InvalidGrowth','Require 1 < gamma_b <= gamma <= eta.');
end
if numel(projMode) ~= 3 || any(~isfinite(projMode(:))) || ...
        any(~(projMode(:)==0 | projMode(:)==1))
    error('ini_her:InvalidProjection','projMode must contain three 0/1 values.');
end
projMode = reshape(projMode,1,3);
end

function value = option(opt,name,default)
if isfield(opt,name) && ~isempty(opt.(name)), value = opt.(name); else, value = default; end
end
