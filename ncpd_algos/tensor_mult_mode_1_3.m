function M = tensor_mult_mode_1_3(G, A, C, mode)
        % 计算 (G ×₁ A ×₃ C) 的模态展开
        [r1, r2, r3] = size(G);
        
        if mode == 2
            % 模态2展开: G(2) * (C ⊗ A)'
            G2 = reshape(permute(G, [2,1,3]), r2, r1*r3);
            M = G2 * kron(C, A)';
        else
            error('只实现了mode=2的情况');
        end
    end