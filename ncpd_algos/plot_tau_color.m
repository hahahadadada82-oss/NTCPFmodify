function plot_tau_color(tausteps, tautimes, algorithm_names)
% This function is used to plot the step/time τ-plot of algorithms.
% Input:
% tausteps : m x n matrix, where m is the number of algorithms, and n is the number of problem instances (for iteration steps)
% tautimes : m x n matrix, where m is the number of algorithms, and n is the number of problem instances (for time)
% algorithm_names : cell array containing algorithm names

% 检查输入维度是否一致
[m1, n1] = size(tausteps);
[m2, n2] = size(tautimes);
if m1 ~= m2
    error('tausteps and tautimes must have the same number of rows (algorithms)');
end
m = m1; % 使用一致的行数

% 创建一个2x1的子图布局
figure('Position', [100, 100, 800, 400], 'Color', 'w', 'InvertHardcopy', 'off'); % 适当减小画布大小

% Define line styles and colors
line_styles = {'-', '--', ':', '-.'};

% ==== Key modification: Enhance color differentiation ==== 
% Create highly distinguishable color scheme
if m <= 8
    % Use predefined high-contrast palette (supports up to 8 colors)
    distinct_colors = [
        0.47 0.67 0.19;   % Green
        0.85 0.33 0.10;   % Dark orange
        0.93 0.69 0.13;   % Golden yellow
        0.49 0.18 0.56;   % Purple
        0.00 0.45 0.74;   % Dark blue
        0.77 0.05 0.33;   % Rose red
        0.30 0.75 0.93;   % Light blue
        0.64 0.08 0.18;   % Dark red
    ];
    colors = distinct_colors(1:m, :);
else
    % For more than 8 algorithms, use colors uniformly distributed in HSV space
    hues = linspace(0, 1, m);  % Uniform distribution on color wheel
    hues = hues(randperm(m));   % Random permutation to enhance distinction
    saturation = 0.85;         % High saturation maintains vibrancy
    value = 0.90;              % High brightness avoids darkness
    colors = hsv2rgb([hues(:), saturation*ones(m,1), value*ones(m,1)]);
end
% ============================

% ========== 第一个子图：Iteration steps ==========
% 计算正方形子图位置
subplot_height = 0.7;  % 子图高度
subplot_width = 0.35;  % 子图宽度
left_margin = 0.1;  % 左侧边距
right_margin = 0.05;  % 右侧边距
subplot_gap = 0.05;  % 子图间距

% 左侧子图位置
ax1_pos = [left_margin, 0.2, subplot_width, subplot_height];
ax1 = axes('Position', ax1_pos);
hold on;

% ========== Step 1: Calculate baseline steps for each problem (minimum steps) ==========
min_steps_per_problem = min(tausteps, [], 1); % Minimum value for each column

% ========== Step 2: Calculate relative performance ratio τ for steps ==========
tau_ratios_steps = tausteps ./ min_steps_per_problem; % τ value for each algorithm on each problem

max_tau_steps = 0; % Record maximum τ value for axis range

for i = 1:m
    % Get and sort τ values for current algorithm
    tau_current = sort(tau_ratios_steps(i, :));
    
    % Generate cumulative probability (between 0 and 1)
    prob = (1:n1) / n1;
    
    % Plot step plot (standard τ plot method)
    tau_extended = [tau_current, 10];
    prob_extended = [prob, 1];
    
    stairs([0, tau_extended], [0, prob_extended], ...
        'LineWidth', 2.5, ...  % Increase line width
        'Color', colors(i,:), ...
        'LineStyle', line_styles{mod(i-1,4)+1});
    
    % Update maximum τ value
    max_tau_steps = max(max_tau_steps, tau_current(end));
end

% ========== Graph beautification for subplot 1 ==========
grid on;
xlabel('Performance Ratio $\tau$ (Iteration steps)', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('Fraction of Problems Solved', 'FontSize', 12);

% Set axis limits
xlim([1, 10]);
ylim([0, 1]);

% 确保坐标轴是正方形
axis square;

% Set background color to improve contrast
set(gca, 'Color', [0.96 0.96 0.96]);
hold off;

% ========== 第二个子图：Time ==========
% 右侧子图位置
ax2_pos = [left_margin + subplot_width + subplot_gap, 0.2, subplot_width, subplot_height];
ax2 = axes('Position', ax2_pos);
hold on;

% ========== Step 1: Calculate baseline time for each problem (minimum time) ==========
min_time_per_problem = min(tautimes, [], 1); % Minimum value for each column

% ========== Step 2: Calculate relative performance ratio τ for time ==========
tau_ratios_time = tautimes ./ min_time_per_problem; % τ value for each algorithm on each problem

max_tau_time = 0; % Record maximum τ value for axis range

for i = 1:m
    % Get and sort τ values for current algorithm
    tau_current = sort(tau_ratios_time(i, :));
    
    % Generate cumulative probability (between 0 and 1)
    prob = (1:n2) / n2;
    
    % Plot step plot (standard τ plot method)
    tau_extended = [tau_current, 10];
    prob_extended = [prob, 1];
    
    stairs([0, tau_extended], [0, prob_extended], ...
        'LineWidth', 2.5, ...  % Increase line width
        'Color', colors(i,:), ...
        'LineStyle', line_styles{mod(i-1,4)+1});
    
    % Update maximum τ value
    max_tau_time = max(max_tau_time, tau_current(end));
end

% ========== Graph beautification for subplot 2 ==========
grid on;
xlabel('Performance Ratio $\tau$ (Time)', 'Interpreter', 'latex', 'FontSize', 12);
% 不需要ylabel，因为左右子图共享ylabel
set(gca, 'YTickLabel', []);

% Set axis limits
xlim([1, 10]);
ylim([0, 1]);

% 确保坐标轴是正方形
axis square;

% Set background color to improve contrast
set(gca, 'Color', [0.96 0.96 0.96]);
hold off;

% ========== 创建图例 ==========
% 创建自适应多列图例
if m > 8
    % 计算最佳列数（最多3列）
    num_columns = min(3, ceil(m/6));
    
    % 创建多列图例
    leg = legend(algorithm_names, ...
                'FontSize', 9, ...
                'Interpreter', 'none', ...
                'NumColumns', num_columns, ...  % 设置列数
                'Box', 'on');  % 保留图例边框
else
    leg = legend(algorithm_names, ...
                'FontSize', 9, ...
                'Interpreter', 'none', ...
                'Box', 'on');  % 保留图例边框
end

% 将图例放在右侧子图的右下角
leg.Units = 'normalized';
leg_pos = get(leg, 'Position');

% 计算图例在右侧子图中的位置
% 使图例框的右下角与右侧子图框的右下角对齐
% 注意：图例位置是相对于整个图形窗口的
% 右侧子图的坐标轴位置是 ax2_pos

% 计算图例的宽度和高度
legend_width = leg_pos(3);
legend_height = leg_pos(4);

% 计算图例在右侧子图内的位置
% 从右侧子图的坐标轴位置开始计算
legend_x = ax2_pos(1) + ax2_pos(3) - legend_width;  % 右对齐
legend_y = ax2_pos(2);  % 底部对齐

% 设置图例位置
set(leg, 'Position', [legend_x, legend_y, legend_width, legend_height]);

% 保存为CMYK模式的TIFF图像
% 注意：Matlab的print函数默认使用RGB，这里我们通过设置颜色映射到CMYK
% 使用'-cmyk'选项保存为CMYK格式
% 保存为高质量TIFF
% print('tau_performance_profile.tiff', '-dtiff', '-cmyk', '-r300');

% 或者保存为EPS格式（支持CMYK，常用于印刷）
print('tau_performance_profile.eps', '-depsc', '-cmyk', '-r300');

fprintf('图像已保存为CMYK模式的tau_performance_profile.eps\n');
end