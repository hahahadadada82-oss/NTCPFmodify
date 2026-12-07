function [keep,threshold] = r4a_window_decision(Fcheckpoint,Freference,Fcandidate,theta)
%R4A_WINDOW_DECISION Require a fraction of the reference objective decrease.
% Default theta=1 accepts exactly when Fcandidate<=Freference. Explicit
% theta=0.5 retains the historical half-reference-decrease policy.
% The reference comes from the configured checkpoint policy: a certified
% native/PG point, or the legacy first native base. It is not q base steps.
% Invalid references stop the run; a nonfinite candidate is simply rejected.
if nargin<4, theta=1; end
if ~(isnumeric(theta) && isreal(theta) && isscalar(theta) && isfinite(theta) && ...
        theta>0 && theta<=1)
    error('R4A:SafeguardFraction','safeguard_decrease_fraction must lie in (0,1].');
end
if ~(finite_scalar(Fcheckpoint) && finite_scalar(Freference))
    error('R4A:ReferenceNonfinite','The checkpoint and reference objectives must be finite real scalars.');
end
if Freference>Fcheckpoint
    if Freference-Fcheckpoint<=128*eps*max(1,abs(Fcheckpoint))
        error('R4A:ReferenceRoundoff','The reference objective increased within the roundoff threshold; descent is not certified.');
    end
    error('R4A:ReferenceIncrease','The reference objective must not exceed the checkpoint objective.');
end
if ~(isnumeric(Fcandidate) && isreal(Fcandidate) && isscalar(Fcandidate))
    error('R4A:CandidateObjective','The candidate objective must be a real scalar.');
end
if theta==1
    % Avoid cancellation and require the selected candidate to be no worse
    % than the reference in the actually computed objective values.
    threshold=Freference;
    keep=isfinite(Fcandidate) && Fcandidate<=Freference;
else
    required=theta*(Fcheckpoint-Freference);
    threshold=Fcheckpoint-required;
    % A rounded threshold must not admit zero progress when the reference
    % made representable progress.
    keep=isfinite(Fcandidate) && Fcheckpoint-Fcandidate>=required;
end
end

function yes=finite_scalar(value)
yes=isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value);
end
