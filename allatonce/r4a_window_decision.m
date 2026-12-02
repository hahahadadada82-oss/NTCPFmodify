function [keep,threshold] = r4a_window_decision(Fcheckpoint,Freference,Fcandidate)
%R4A_WINDOW_DECISION Half-reference-descent test on the regularized objective.
% The reference is the FIRST feasible native base from the checkpoint, not
% the native base at the window endpoint and not q independent base steps.
% Invalid references stop the run; a nonfinite candidate is simply rejected.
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
threshold=Fcheckpoint+0.5*(Freference-Fcheckpoint);
keep=isfinite(Fcandidate) && Fcandidate<=threshold;
end

function yes=finite_scalar(value)
yes=isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value);
end
