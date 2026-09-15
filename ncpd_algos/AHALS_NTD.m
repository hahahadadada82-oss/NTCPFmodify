function [A, B, C, G, out] = AHALS_NTD(Y, ranks, opt)
% Computes order-3 Nonnegative Tucker Decomposition via BCD with AHALS
% === Inputs ==============================================================
% Y, ranks        : order-3 data tensor and Tucker ranks [r1, r2, r3]
%                  if Y has 1 cell, then Y{1} is the data tensor
%                  if Y has 4 cell, Y is stored in Tucker form
%                  Y{1,2,3} are mode-factors A,B,C, Y{4} is core tensor G
% opt (algorithm parameters)
%  .timemax      : max run time(sec), default 60
%  .itermax      : max num iterations of outer loop, default 100
%  .inneritermax : max num iteration of inner loop, default 50
%  .A .B .C .G  : initial mode-1,2,3 factors and core tensor <-- must present
%  .isStore      : =1 store intermediate A,B,C,G of iterations
%                  default =0 (off)
% === Output ==============================================================
% A,B,C,G        : estimated mode-1,2,3 factors and core tensor
% out (algorithm output)
%  .f            : cost in each iteration
%  .t            : timestamp of each iteration
%  .f0           : initial cost value
%  .t0           : time used for initialization
%  .Astore       : intermediate A of all iteration (if isStore = 1)
%                  same for Bstore, Cstore, Gstore
% Note. Computation of factor fitting error is done outside this function

%% Time
time_start = tic;

%% Input handling and initializations
if (nargin < 3) opt = []; end

% Extract ranks
r1 = ranks(1);
r2 = ranks(2);
r3 = ranks(3);

% Input opt handling for function initializations
[A, B, C, G, timemax, itermax, inneritermax, ~, ~, ~, epsilon, ...
 isStore, Astore, Bstore, Cstore, Gstore] = ini_Tucker(opt, ranks);

% Initialize as nonnegative
A = max(A, 0);
B = max(B, 0);
C = max(C, 0);
G = max(G, 0);

%% Algorithm initialization
% Get tensor dimensions
dims = size(Y);
I = dims(1);
J = dims(2);
K = dims(3);

% Norm of Y
normY2 = Y(:)' * Y(:);

% Precompute unfoldings of Y
Y_mode = unfold3mode(Y, dims);

% Allocate space for cost value
f = zeros(1, itermax);
t = zeros(1, itermax); 

% Compute initial cost
f0 = objfun_Tucker_her(1, normY2, A, B, C, G, Y_mode{1}, Y_mode{2}, Y_mode{3});

t0 = toc(time_start);
if (t0 >= timemax)
    error('Initialization run longer then max runtime, set opt.timemax bigger');
end
t_now = t0;

%% Main Loop
i = 1;
while i <= itermax && t_now < timemax
    %{
    % Nonnegative Tucker Decomposition formulation:
    %   min_{A≥0,B≥0,C≥0,G≥0} 0.5 * ||Y - G ×₁ A ×₂ B ×₃ C||_F^2
    %}
    
    %% *** Update A (mode-1 factor) ***
    % Fix B, C, G, update A
    A_old = A;
    
    % Compute M_A = (G ×₂ B ×₃ C)_{(1)} for Tucker decomposition
    M_A = compute_tucker_matrix(G, B, C, 1);
    
    % Compute Q_A and P_A for A subproblem
    Q_A = M_A * M_A';  % r1 × r1
    P_A = Y_mode{1} * M_A';  % I × r1
    
    % Update A using AHALS
    A = BCD_blkUpdt(A, Q_A, P_A, inneritermax);
    
    %% *** Update B (mode-2 factor) ***
    % Fix A, C, G, update B
    B_old = B;
    
    % Compute M_B = (G ×₁ A ×₃ C)_{(2)}
    M_B = compute_tucker_matrix(G, A, C, 2);
    
    Q_B = M_B * M_B';
    P_B = Y_mode{2} * M_B';
    
    B = BCD_blkUpdt(B, Q_B, P_B, inneritermax);
    
    %% *** Update C (mode-3 factor) ***
    % Fix A, B, G, update C
    C_old = C;
    
    % Compute M_C = (G ×₁ A ×₂ B)_{(3)}
    M_C = compute_tucker_matrix(G, A, B, 3);
    
    Q_C = M_C * M_C';
    P_C = Y_mode{3} * M_C';
    
    C = BCD_blkUpdt(C, Q_C, P_C, inneritermax);
    
    %% *** Update G (core tensor) ***
    % Fix A, B, C, update G
    G_old = G;
    
    % Compute M_G = (C ⊗ B ⊗ A) for vectorized problem
    M_G = kron(kron(C, B), A);
    
    % Compute Q_G and P_G for G subproblem
    Q_G = M_G' * M_G;  % (r1*r2*r3) × (r1*r2*r3)
    P_G = Y(:)' * M_G;  % 1 × (r1*r2*r3)
    
    % Reshape G to vector for update
    G_vec = G(:);
    
    % Update G using AHALS
    G_vec_new = BCD_blkUpdt(G_vec', Q_G, P_G, inneritermax)';
    
    % Reshape back to tensor
    G = reshape(G_vec_new, [r1, r2, r3]);

    %% Error computations
    % Compute exact objective value
    [f(i), ~] = objfun_Tucker_her(1, normY2, A, B, C, G, ...
                                   Y_mode{1}, Y_mode{2}, Y_mode{3});
    
    % Compute relative changes
    a1 = norm(A - A_old, 'fro') / (norm(A, 'fro') + eps);
    a2 = norm(B - B_old, 'fro') / (norm(B, 'fro') + eps);
    a3 = norm(C - C_old, 'fro') / (norm(C, 'fro') + eps);
    a4 = norm(G(:) - G_old(:)) / (norm(G(:)) + eps);
    
    %% Stopping criteria
    if i > 1 && max([abs(f(i) - f(i-1))/(abs(f(i)) + eps), a1, a2, a3, a4]) < epsilon
        break;
    end
    
    t(i) = toc(time_start);
    t_now = t(i);
    
    %% Store, break check and iteration ++
    if isStore == 1
        Astore(:, :, i) = A;
        Bstore(:, :, i) = B;
        Cstore(:, :, i) = C;
        Gstore(:, :, :, i) = G;
    end
    
    if isnan(f(i))
        warning('AHALS_NTD: f=NaN');
        break;
    end
    
    i = i + 1;
end

%% Output processing
% 实际迭代次数
actual_iter = i - 1;
if actual_iter > 0
    out.f = f(1:actual_iter);
    out.t = t(1:actual_iter);
else
    out.f = f0;
    out.t = t0;
end
out.f0 = f0;
out.t0 = t0;

% Intermediate A,B,C,G
if isStore == 1
    Astore(:, :, actual_iter+1:end) = [];
    Bstore(:, :, actual_iter+1:end) = [];
    Cstore(:, :, actual_iter+1:end) = [];
    Gstore(:, :, :, actual_iter+1:end) = [];
    out.Astore = Astore;
    out.Bstore = Bstore;
    out.Cstore = Cstore;
    out.Gstore = Gstore;
end

fprintf('AHALS_NTD完成! 迭代次数: %d, 最终目标值: %.6e, 总时间: %.3f秒\n', ...
    actual_iter, out.f(end), out.t(end));
end