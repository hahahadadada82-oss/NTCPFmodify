function [f, t_f] = objfun_Tucker(type, normY2, A, B, C, G, Y1, Y2, Y3)
% Compute objective function for Tucker decomposition
% type=1: compute exact objective value
% type=2: compute approximate objective value

tic_f = tic;

if type == 1
    % Compute exact objective: 0.5 * ||Y - G ×₁ A ×₂ B ×₃ C||_F^2
    
    % Compute the reconstruction
    Y_recon = ttm(G, {A, B, C}, 1:3);
    
    % For large tensors, we compute norm difference without forming full tensor
    recon_norm2 = 0;
    
    % Compute cross term <Y, recon>
    cross_term = compute_cross_term(Y1, A, B, C, G);
    
    % Compute norm of reconstruction
    recon_norm2 = compute_recon_norm(A, B, C, G);
    
    f = 0.5 * (normY2 - 2 * cross_term + recon_norm2);
    
elseif type == 2
    % Compute approximate objective (faster)
    % Using current P and Q from the last update
    % This is simplified - in practice you might have different approximations
    f = 0.5 * normY2;  % Placeholder
else
    error('Invalid type');
end

t_f = toc(tic_f);
end