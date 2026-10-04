function M = tensor_mult_mode_2_3(G, B, C, mode)
% Compute M = (G ×₂ B ×₃ C)_{(mode)} for Tucker decomposition
% For mode=1: M = G(1) * (C ⊗ B)'
% For mode=2: M = G(2) * (C ⊗ A)'
% For mode=3: M = G(3) * (B ⊗ A)'

[r1, r2, r3] = size(G);

if mode == 1
    % Compute G(1) - mode-1 unfolding of G
    G1 = reshape(permute(G, [1, 2, 3]), r1, r2*r3);
    
    % Compute C ⊗ B
    CB = kron(C, B);
    
    M = G1 * CB';
    
elseif mode == 2
    % Compute G(2) - mode-2 unfolding of G
    G2 = reshape(permute(G, [2, 1, 3]), r2, r1*r3);
    
    % Compute C ⊗ A
    CA = kron(C, A);
    
    M = G2 * CA';
    
elseif mode == 3
    % Compute G(3) - mode-3 unfolding of G
    G3 = reshape(permute(G, [3, 1, 2]), r3, r1*r2);
    
    % Compute B ⊗ A
    BA = kron(B, A);
    
    M = G3 * BA';
else
    error('Invalid mode. Must be 1, 2, or 3.');
end
end