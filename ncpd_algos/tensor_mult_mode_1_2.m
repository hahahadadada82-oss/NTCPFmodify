function M = tensor_mult_mode_1_2(G, A, B, mode)
        % 计算 (G ×₁ A ×₂ B) 的模态展开
        [r1, r2, r3] = size(G);
        
        if mode == 3
            % 模态3展开: G(3) * (B ⊗ A)'
            G3 = reshape(permute(G, [3,1,2]), r3, r1*r2);
            M = G3 * kron(B, A)';
        else
            error('只实现了mode=3的情况');
        end
    end