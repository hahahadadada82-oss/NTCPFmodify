function M = compute_tucker_matrix(G, X, Y, mode)
% Compute M = (G ×_j X ×_k Y)_{(mode)} for Tucker decomposition
% For mode=1: M = G(1) * (Y ⊗ X)' where G(1) is mode-1 unfolding
% For mode=2: M = G(2) * (Y ⊗ Z)' where Z is the other factor
% For mode=3: M = G(3) * (X ⊗ Z)'

[r1, r2, r3] = size(G);

switch mode
    case 1
        % Compute G(1) - mode-1 unfolding of G
        G1 = reshape(permute(G, [1, 2, 3]), r1, r2*r3);
        
        % Compute Y ⊗ X
        YX = kron(Y, X);
        
        M = G1 * YX';
        
    case 2
        % Compute G(2) - mode-2 unfolding of G
        G2 = reshape(permute(G, [2, 1, 3]), r2, r1*r3);
        
        % Compute Y ⊗ Z (where Z is the other factor, in this case A)
        % Note: In the context of the main function, we need to pass
        % the correct factors. This function is simplified and assumes
        % the other factor is passed as the third argument.
        YZ = kron(Y, X); % Here X and Y are the two factors
        
        M = G2 * YZ';
        
    case 3
        % Compute G(3) - mode-3 unfolding of G
        G3 = reshape(permute(G, [3, 1, 2]), r3, r1*r2);
        
        % Compute X ⊗ Y
        XY = kron(X, Y);
        
        M = G3 * XY';
        
    otherwise
        error('Invalid mode. Must be 1, 2, or 3.');
end
end