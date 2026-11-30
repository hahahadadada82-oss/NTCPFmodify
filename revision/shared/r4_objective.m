function [F, g, aux] = r4_objective(x, problem)
%R4_OBJECTIVE Common regularized half-squared CP fit and exact gradient.
% Reuses mode-1 MTTKRP for the scalar objective. If cancellation makes the
% Gram identity unreliable, explicitly forms the residual. The same direct
% residual is then used for its gradient, rather than clipping a negative
% computed objective to zero and declaring a false high-accuracy solution.
U = r4_unpack(x, problem);
N = problem.order; R = problem.rank;
grams = cell(1,N); model_gram = ones(R,R);
for n = 1:N
    grams{n} = U{n}.'*U{n};
    model_gram = model_gram .* grams{n};
end
model_norm2 = sum(model_gram(:));
P1 = r4_mttkrp(U,problem,1);
cross_term = sum(U{1}(:).*P1(:));
fit = 0.5*(problem.normY2+model_norm2-2*cross_term);
scale = problem.normY2+abs(model_norm2)+2*abs(cross_term);
direct = fit <= 128*eps*max(1,scale) || ~isfinite(fit);
contractions = 1;
reconstructions = 0;
if direct
    residual = r4_reconstruct(U,problem)-problem.Y;
    fit = 0.5*sum(residual(:).^2);
    reconstructions = 1;
end
penalty = 0.5*problem.xi*sum(x(:).^2);
F = fit+penalty;
if nargout > 1
    gradient_factors = cell(1,N);
    for n = 1:N
        if direct
            order = [n,1:n-1,n+1:N];
            E = reshape(permute(residual,order), problem.dims(n), []);
            other = [N:-1:n+1,n-1:-1:1];
            Gn = E*r4_khatri_rao(U,other);
            contractions = contractions+1;
        else
            H = ones(R,R);
            for m = [1:n-1,n+1:N], H = H.*grams{m}; end
            if n == 1
                P = P1;
            else
                P = r4_mttkrp(U,problem,n);
                contractions = contractions+1;
            end
            Gn = U{n}*H-P;
        end
        gradient_factors{n} = Gn+problem.xi*U{n};
    end
    g = r4_pack(gradient_factors);
end
if nargout > 2
    aux = struct('fit',fit,'penalty',penalty,'direct_residual',direct, ...
        'mttkrp_count',contractions,'reconstructions',reconstructions, ...
        'grams',{grams});
end
end
