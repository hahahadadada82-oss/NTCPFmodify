function test_objective_function()
    % 创建一个小的随机张量
    dims = [20, 20, 20];
    ranks = [3, 3, 3];
    
    % 生成随机因子
    A = max(0, randn(dims(1), ranks(1)));
    B = max(0, randn(dims(2), ranks(2)));
    C = max(0, randn(dims(3), ranks(3)));
    G = max(0, randn(ranks));
    
    % 生成随机张量Y
    Y = randn(dims);
    
    % 计算目标函数值
    normY2 = norm(Y(:))^2;
    Y_mode = unfold3mode(Y, dims);
    
    % 方法1: 使用公式计算
    f_formula = objfun_Tucker_her(1, normY2, A, B, C, G, Y_mode{1}, Y_mode{2}, Y_mode{3});
   
    % 方法3: 展开公式计算
    [r1, r2, r3] = size(G);
    G1 = reshape(G, r1, r2*r3);
    kronCB = kron(C, B);
    
    % 计算交叉项: <Y, G ×₁ A ×₂ B ×₃ C>
    cross_term = trace(Y_mode{1}' * A * G1 * kronCB');
    
    % 计算重建范数: ||G ×₁ A ×₂ B ×₃ C||_F^2
    AtA = A' * A;
    kronCBt_kronCB = kronCB' * kronCB;
    recon_norm2 = trace(AtA * G1 * kronCBt_kronCB * G1');
    
    f_expanded = 0.5 * (normY2 - 2*cross_term + recon_norm2);
    
    fprintf('=== 目标函数计算验证 ===\n');
    fprintf('公式计算: %.6e\n', f_formula);
    fprintf('展开计算: %.6e\n', f_expanded);
    fprintf('差异: 公式-直接 = %.6e', abs(f_expanded - f_formula));
    
    if abs(f_expanded - f_formula) > 1e-6
        warning('目标函数计算可能有问题！');
    end
end