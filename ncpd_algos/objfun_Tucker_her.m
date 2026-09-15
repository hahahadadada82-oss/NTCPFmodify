function [f, t_f] = objfun_Tucker_her(type, normY2, A, B, C, G, Y1, Y2, Y3)
% Compute objective function for Tucker decomposition for herNTD
% In herNTD, we only compute exact objective values
% type parameter is kept for compatibility with original structure

tic_f = tic;

% Compute exact objective: 0.5 * ||Y - G ×₁ A ×₂ B ×₃ C||_F^2
% We compute efficiently without forming the full tensor

% Compute cross term <Y, G ×₁ A ×₂ B ×₃ C>
% This can be computed as: trace(Y1' * A * G1 * kron(C, B)')
G1 = reshape(permute(G, [1, 2, 3]), size(G,1), size(G,2)*size(G,3));
kronCB = kron(C, B);
cross_term = trace(Y1' * A * G1 * kronCB');

% Compute norm of reconstruction: ||G ×₁ A ×₂ B ×₃ C||_F^2
% This equals trace((A'*A) * G1 * (kronCB'*kronCB) * G1')
AtA = A' * A;
kronCBt_kronCB = kronCB' * kronCB;
recon_norm2 = trace(AtA * G1 * kronCBt_kronCB * G1');

% Alternative: more efficient computation using properties
% recon_norm2 = sum(sum(sum((G ×₁ A ×₂ B ×₃ C).^2)));

f = 0.5 * (normY2 - 2 * cross_term + recon_norm2);

t_f = toc(tic_f);
end