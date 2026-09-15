function [beta, G_newproj] = halpernstep_Tensor(i, G0, G_old, G_oldproj, G_new, stepmethod, modify, projchoose)
        % 对张量应用Halpern步
        % 将张量展平为向量
        G0_vec = G0(:);
        G_old_vec = G_old(:);
        G_oldproj_vec = G_oldproj(:);
        G_new_vec = G_new(:);
        
        % 使用向量版的halpernstep
        [beta, G_newproj_vec] = halpernstep(i, G0_vec', G_old_vec', G_oldproj_vec', G_new_vec', ...
                                           stepmethod, modify, projchoose);
        
        % 将结果重塑回张量
        G_newproj = reshape(G_newproj_vec, size(G0));
end