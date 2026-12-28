function [reference,certificate] = r4a_certify_reference(z,Fz,gz,native,valuefun)
%R4A_CERTIFY_REFERENCE Certify reference progress toward nonnegative KKT.
% Reset alpha=1 at EVERY checkpoint. Prefer the already evaluated native
% proposal when its decrease is at least ||P_+(z-alpha*g)-z||^2/(2*alpha).
% Otherwise test the projected-gradient proposal itself and halve alpha
% until one of the two candidates satisfies that same decrease bound.
% A native-only test must NOT be repeatedly backtracked without also
% testing PG: the PG trial failures provide the uniform step-size bound.
% valuefun evaluates the regularized objective, accounts for time/work,
% and may return Inf for a recognized numerical trial overflow. Unexpected
% errors and time-budget aborts propagate. No gradient is recomputed here.
% The exact-arithmetic checkpoint theorem is in manuscript/
% certified_checkpoint_theorem.tex. Finite-precision failures are explicit;
% a failed certificate is never a certificate of KKT convergence.
if ~(isnumeric(z) && isreal(z) && isvector(z) && ~isempty(z) && ...
        all(isfinite(z(:))) && all(z(:)>=0) && ...
        isnumeric(gz) && isreal(gz) && isvector(gz) && ...
        numel(gz)==numel(z) && all(isfinite(gz(:))) && ...
        finite_scalar(Fz) && isa(valuefun,'function_handle'))
    error('R4A:CertificateInput','Supply a finite feasible checkpoint, its objective/gradient, and an objective callback.');
end
z=z(:); gz=gz(:);
if ~(isstruct(native) && isscalar(native) && all(isfield(native,{'x','F'})))
    error('R4A:CertificateInput','native must contain x and F; use empty x and Inf F when unavailable.');
end
if ~(isnumeric(native.x) && isreal(native.x) && ...
        (isempty(native.x) || (isvector(native.x) && numel(native.x)==numel(z))) && ...
        isnumeric(native.F) && isreal(native.F) && isscalar(native.F))
    error('R4A:CertificateInput','Native reference dimensions/objective type are invalid.');
end
native.x=native.x(:);
native_valid=~isempty(native.x) && all(isfinite(native.x)) && ...
    all(native.x>=0) && isfinite(native.F);
% On the orthant this is algebraically z-P_+(z-g), without cancellation
% from subtracting two nearly identical large coordinates.
residual_norm=norm(min(z,gz));
if ~isfinite(residual_norm)
    error('R4A:CertificateFailure','The checkpoint projected-KKT residual is not representable.');
end
alpha=1; backtracks=0; pg_evaluations=0;
while true
    p=max(0,z-alpha*gz);
    % Algebraically p-z, evaluated without loss of small components when
    % p and z have large, nearly identical coordinates.
    d=-min(z,alpha*gz);
    step_norm=norm(d);
    required=0.5*(step_norm/sqrt(alpha))^2;
    usable=all(isfinite(p)) && isfinite(step_norm) && isfinite(required);
    if usable
        if residual_norm>0 && (step_norm==0 || required==0)
            error('R4A:CertificateRoundoff', ...
                'Projected reference progress rounded to zero while the checkpoint KKT residual is nonzero.');
        end
        if native_valid
            observed=Fz-native.F;
            % Compare actual stored differences, not F_native<=Fz-required:
            % the latter can round to F_native<=Fz and certify no progress.
            if isfinite(observed) && observed>=required
                reference=struct('x',native.x,'F',native.F,'source','native');
                certificate=finish(true,observed);
                return;
            end
        end
        if residual_norm>0 && all(p==z)
            error('R4A:CertificateRoundoff', ...
                'The PG fallback is not representably different from the non-KKT checkpoint.');
        end
        if step_norm==0
            % This branch is possible only at zero computed KKT residual.
            reference=struct('x',z,'F',Fz,'source','projected_gradient');
            certificate=finish(false,0);
            return;
        end
        pg_evaluations=pg_evaluations+1;
        Fp=valuefun(p);
        if ~(isnumeric(Fp) && isreal(Fp) && isscalar(Fp))
            error('R4A:CertificateInput','The objective callback must return one real scalar.');
        end
        observed=Fz-Fp;
        if isfinite(Fp) && isfinite(observed) && observed>=required
            reference=struct('x',p,'F',Fp,'source','projected_gradient');
            certificate=finish(false,observed);
            return;
        end
    end
    next_alpha=0.5*alpha;
    if next_alpha==0 || next_alpha==alpha
        error('R4A:CertificateFailure','Reference backtracking exhausted the representable positive step sizes.');
    end
    alpha=next_alpha; backtracks=backtracks+1;
end

    function info=finish(reused,observed)
        info=struct('alpha',alpha,'required_decrease',required, ...
            'observed_decrease',observed,'backtracks',backtracks, ...
            'pg_objective_evals',pg_evaluations,'native_reused',logical(reused), ...
            'residual_norm',residual_norm,'certified',true);
    end
end

function yes=finite_scalar(value)
yes=isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value);
end
