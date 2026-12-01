function metrics = r4_metrics(U, problem)
%R4_METRICS Independent final validation, using the explicit residual.
% fit means HALF the squared Frobenius residual, consistently with F.
% The KKT mapping is x-max(0,x-grad F), with unit stepsize. kkt_rel is
% normalized by max(1,||x||), not by the objective value or noise level.
x = r4_pack(U);
U = r4_unpack(x,problem);
residual = r4_reconstruct(U,problem)-problem.Y;
fit = 0.5*sum(residual(:).^2);
G = cell(1,problem.order);
for n = 1:problem.order
    perm = [n,1:n-1,n+1:problem.order];
    Emode = reshape(permute(residual,perm),problem.dims(n),[]);
    other = [problem.order:-1:n+1,n-1:-1:1];
    G{n} = Emode*r4_khatri_rao(U,other)+problem.xi*U{n};
end
g = r4_pack(G);
pg = min(x,g); % algebraically x-max(0,x-g), without subtractive cancellation
penalty = 0.5*problem.xi*sum(x.^2);
objective = fit+penalty;
pg_norm = norm(pg);
kkt_relative = pg_norm/max(1,norm(x));
resnorm = sqrt(2*fit);
if problem.normY2 == 0
    if resnorm == 0, relerr = 0; else relerr = Inf; end
else
    relerr = resnorm/sqrt(problem.normY2);
end
metrics = struct('objective',objective,'fit',fit,'relerr',relerr, ...
    'kkt_abs',pg_norm,'kkt_rel',kkt_relative, ...
    'penalty',penalty,'residual_norm',resnorm, ...
    'nonnegative',all(x>=0),'min_factor_entry',min(x), ...
    'finite',all(isfinite([objective;fit;penalty;g;pg;pg_norm;kkt_relative])));
end
