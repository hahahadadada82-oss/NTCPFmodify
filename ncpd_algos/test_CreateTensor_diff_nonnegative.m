function [Zdprime, Z, U] = test_CreateTensor_diff_nonnegative(dims, collinearity, R, l1, l2, par)
% Generate a random nonnegative tensor with specified collinearity
% Input:
%   dims         : dimensions of the original tensor [I, J, K]
%   collinearity : target collinearity between factor vectors (0-1)
%   R            : CP rank
%   l1           : homoscedastic noise level
%   l2           : heteroscedastic noise level
%   par          : random seed
% Output:
%   Zdprime      : noisy tensor
%   Z            : noiseless tensor
%   U            : nonnegative factor matrices with specified collinearity

%% Set random seed for reproducibility
rng(par);

%% 1. Generate nonnegative factor matrices with controlled collinearity
U = cell(3, 1);

for n = 1:3
    fprintf('Generating factor matrix %d with collinearity = %.2f\n', n, collinearity);
    U{n} = generate_collinear_nonnegative_matrix(dims(n), R, collinearity);
end

%% 2. Create the noiseless tensor
Z = ktensor(U);
Zfull = full(Z);

% 彻底消除浮点数乘法带来的极小负误差（如 -1.0e-16），确保绝对非负
Zfull = tensor(max(double(Zfull), 0)); 

fprintf('Noiseless tensor norm: %.6f\n', norm(Zfull));

%% 3. Add noise while preserving nonnegativity
if l1 > 0 || l2 > 0
    [Zdprime, Zprime] = add_controlled_noise(Zfull, l1, l2);
else
    Zdprime = Zfull;
    Zprime = Zfull;
end

fprintf('Final tensor norm: %.6f\n', norm(Zdprime));

%% 4. Verify properties
verify_nonnegativity(U, Zfull, Zdprime, collinearity);

end

%% Helper function 1: Generate nonnegative matrix with controlled collinearity
function A = generate_collinear_nonnegative_matrix(n, R, target_coll)
    % 1. Create a matrix with completely disjoint supports (Collinearity = 0)
    A_orth = zeros(n, R);
    for r = 1:R
        % 分配不同的维度给不同的秩，确保内积为0
        start_idx = max(1, round((r-1)*n/R) + 1);
        end_idx = min(n, max(start_idx, round(r*n/R)));
        A_orth(start_idx:end_idx, r) = abs(randn(end_idx - start_idx + 1, 1)) + 0.1;
    end
    
    % 列归一化
    for r = 1:R
        if norm(A_orth(:, r)) > 0
            A_orth(:, r) = A_orth(:, r) / norm(A_orth(:, r));
        end
    end

    % 2. Create a highly collinear matrix (Collinearity ≈ 1)
    % 共享同一个基础向量，加入微小扰动
    shared_vec = abs(randn(n, 1)) + 0.5;
    A_coll = repmat(shared_vec, 1, R) + 0.1 * abs(randn(n, R));
    
    % 列归一化
    for r = 1:R
        A_coll(:, r) = A_coll(:, r) / norm(A_coll(:, r));
    end

    % 3. Binary search for the optimal blending weight
    w_low = 0;
    w_high = 1;
    A = A_orth; % 默认从正交开始
    
    for iter = 1:50
        w = (w_low + w_high) / 2;
        
        % 线性混合两个矩阵，因为权重和原矩阵均为非负，所以结果绝对非负
        A_temp = (1 - w) * A_orth + w * A_coll;
        
        % 列归一化
        for r = 1:R
            if norm(A_temp(:, r)) > 0
                A_temp(:, r) = A_temp(:, r) / norm(A_temp(:, r));
            end
        end
        
        % 计算当前混合权重的共线性
        current_coll = compute_collinearity(A_temp);
        
        % 判断是否达到精度要求
        if abs(current_coll - target_coll) < 1e-3
            A = A_temp;
            break;
        elseif current_coll < target_coll
            w_low = w;  % 共线性太低，增加高度共线矩阵的权重
            A = A_temp; % 保存当前最接近的结果
        else
            w_high = w; % 共线性太高，减少高度共线矩阵的权重
        end
    end
    
    final_coll = compute_collinearity(A);
    fprintf('  Achieved collinearity: %.3f (target: %.3f)\n', final_coll, target_coll);
end

%% Helper function 2: Compute average collinearity between columns
function avg_collinearity = compute_collinearity(A)
% Compute average cosine similarity between columns of A
    [n, R] = size(A);
    similarities = zeros(R, R);
    
    for i = 1:R
        for j = i+1:R
            if norm(A(:, i)) > 0 && norm(A(:, j)) > 0
                cos_sim = dot(A(:, i), A(:, j)) / (norm(A(:, i)) * norm(A(:, j)));
                similarities(i, j) = cos_sim;
            end
        end
    end
    
    non_zero_similarities = similarities(similarities ~= 0);
    if isempty(non_zero_similarities)
        avg_collinearity = 0;
    else
        avg_collinearity = mean(non_zero_similarities);
    end
end

%% Helper function 3: Add controlled noise while preserving nonnegativity
function [Zdprime, Zprime] = add_controlled_noise(Z, l1, l2)
% Add noise while ensuring the result stays nonnegative
    
    nZ = norm(Z);
    
    % Homoscedastic noise (same variance everywhere)
    if l1 > 0
        noise_level1 = 1/sqrt(100/l1 - 1) * nZ;
        N1 = tensor(abs(randn(size(Z))));  % Use absolute value for nonnegative noise
        nN1 = norm(N1);
        Zprime = Z + (noise_level1 / nN1) * N1;
    else
        Zprime = Z;
    end
    
    % Ensure nonnegativity after first noise addition
    Zprime = tensor(max(double(Zprime), 0));
    
    % Heteroscedastic noise (proportional to signal)
    if l2 > 0
        nZprime = norm(Zprime);
        noise_level2 = 1/sqrt(100/l2 - 1) * nZprime;
        
        % Create noise proportional to the current tensor values
        N2 = tensor(abs(randn(size(Zprime))));  % Nonnegative noise
        N2Zprime = N2 .* Zprime;  % Element-wise multiplication
        nN2Zprime = norm(N2Zprime);
        
        Zdprime = Zprime + (noise_level2 / nN2Zprime) * N2Zprime;
    else
        Zdprime = Zprime;
    end
    
    % Final nonnegativity enforcement 
    Zdprime = tensor(max(double(Zdprime), 0));
end

%% Helper function 4: Verify properties of generated tensors
function verify_nonnegativity(U, Z, Zdprime, target_collinearity)
% Verify that all factor matrices and tensors are nonnegative
    
    fprintf('\n=== Verification Results ===\n');
    
    % Check factor matrices
    for n = 1:3
        min_val = min(U{n}(:));
        max_val = max(U{n}(:));
        fprintf('U{%d}: min=%.6f, max=%.6f %s\n', ...
            n, min_val, max_val, ternary(min_val >= 0, '(OK)', '(NEGATIVE!)'));
    end
    
    % Check tensor nonnegativity
    z_min = min(Z(:));
    zd_min = min(Zdprime(:));
    fprintf('Tensor Z: min=%.6f %s\n', z_min, ternary(z_min >= 0, '(OK)', '(NEGATIVE!)'));
    fprintf('Tensor Zdprime: min=%.6f %s\n', zd_min, ternary(zd_min >= 0, '(OK)', '(NEGATIVE!)'));
    
    % Check collinearity
    for n = 1:3
        actual_coll = compute_collinearity(U{n});
        fprintf('U{%d} collinearity: %.3f (target: %.3f)\n', n, actual_coll, target_collinearity);
    end
    
    fprintf('=== Verification Complete ===\n\n');
end

%% Helper function 5: Ternary operator replacement
function result = ternary(condition, true_val, false_val)
% Simple ternary operator implementation
    if condition
        result = true_val;
    else
        result = false_val;
    end
end