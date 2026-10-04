function plot_tau_color_modi(tausteps, tautimes, algorithm_names)
% This function is used to plot the step/time τ-plot of algorithms.
%
% Input:
% tausteps : m x n matrix, where m is the number of algorithms,
%            and n is the number of problem instances (for iteration steps)
% tautimes : m x n matrix, where m is the number of algorithms,
%            and n is the number of problem instances (for time)
% algorithm_names : cell array containing algorithm names


%% ==================== Check input ====================
[m1, n1] = size(tausteps);
[m2, n2] = size(tautimes);

if m1 ~= m2
    error('tausteps and tautimes must have the same number of rows (algorithms)');
end

m = m1;


%% ==================== Figure ====================
figure('Position', [100, 100, 900, 380], ...
       'Color', 'w', ...
       'InvertHardcopy', 'off');


%% ==================== Line styles ====================
line_styles = {'-', '--', ':', '-.'};


%% ==================== Colors ====================
if m <= 8

    % High-contrast color palette
    distinct_colors = [
        0.47 0.67 0.19;   % Green
        0.85 0.33 0.10;   % Dark orange
        0.49 0.18 0.56;   % Purple
        0.93 0.69 0.13;   % Golden yellow
        0.00 0.45 0.74;   % Dark blue
        0.77 0.05 0.33;   % Rose red
        0.30 0.75 0.93;   % Light blue
        0.64 0.08 0.18;   % Dark red
    ];

    colors = distinct_colors(1:m, :);

else

    % For more than 8 algorithms
    hues = linspace(0, 1, m);
    hues = hues(randperm(m));

    saturation = 0.85;
    value = 0.90;

    colors = hsv2rgb([hues(:), ...
                      saturation * ones(m,1), ...
                      value * ones(m,1)]);
end


%% ==================== Layout ====================
subplot_width  = 0.38;

left_margin    = 0.07;
subplot_gap    = 0.03;

bottom_margin  = 0.12;
top_margin     = 0.03;

subplot_height = 1 - bottom_margin - top_margin;


%% =====================================================
%                  Left subplot
%              Iteration-step profile
% ======================================================

ax1_pos = [left_margin, ...
           bottom_margin, ...
           subplot_width, ...
           subplot_height];

ax1 = axes('Position', ax1_pos);

hold(ax1, 'on');


%% ----- Calculate baseline iteration steps -----
min_steps_per_problem = min(tausteps, [], 1);


%% ----- Calculate performance ratios -----
tau_ratios_steps = tausteps ./ min_steps_per_problem;

max_tau_steps = 0;


%% ----- Plot performance profiles -----
for i = 1:m

    % Sort τ values
    tau_current = sort(tau_ratios_steps(i, :));

    % Cumulative probability
    prob = (1:n1) / n1;

    % Extend curve to τ = 10
    tau_extended  = [tau_current, 10];
    prob_extended = [prob, 1];

    stairs(ax1, ...
        [0, tau_extended], ...
        [0, prob_extended], ...
        'LineWidth', 2.5, ...
        'Color', colors(i,:), ...
        'LineStyle', line_styles{mod(i-1,4)+1});

    max_tau_steps = max(max_tau_steps, tau_current(end));

end


%% ----- Beautification -----
grid(ax1, 'on');

xlabel(ax1, ...
    'Performance Ratio $\tau$ (Iteration steps)', ...
    'Interpreter', 'latex', ...
    'FontSize', 12);

ylabel(ax1, ...
    'Fraction of Problems Solved', ...
    'FontSize', 12);

xlim(ax1, [1, 10]);
ylim(ax1, [0, 1]);

% Square plotting area
axis(ax1, 'square');

% Background
set(ax1, ...
    'Color', [0.96 0.96 0.96], ...
    'FontSize', 10, ...
    'Box', 'on');


%% ----- Legend -----
leg_left = legend(ax1, ...
                  algorithm_names, ...
                  'FontSize', 9, ...
                  'Interpreter', 'none', ...
                  'Box', 'on', ...
                  'Location', 'southeast');

hold(ax1, 'off');


%% =====================================================
%                  Right subplot
%                    Time profile
% ======================================================

ax2_pos = [left_margin + subplot_width + subplot_gap, ...
           bottom_margin, ...
           subplot_width, ...
           subplot_height];

ax2 = axes('Position', ax2_pos);

hold(ax2, 'on');


%% ----- Calculate baseline time -----
min_time_per_problem = min(tautimes, [], 1);


%% ----- Calculate performance ratios -----
tau_ratios_time = tautimes ./ min_time_per_problem;

max_tau_time = 0;


%% ----- Plot performance profiles -----
for i = 1:m

    % Sort τ values
    tau_current = sort(tau_ratios_time(i, :));

    % Cumulative probability
    prob = (1:n2) / n2;

    % Extend curve to τ = 10
    tau_extended  = [tau_current, 10];
    prob_extended = [prob, 1];

    stairs(ax2, ...
        [0, tau_extended], ...
        [0, prob_extended], ...
        'LineWidth', 2.5, ...
        'Color', colors(i,:), ...
        'LineStyle', line_styles{mod(i-1,4)+1});

    max_tau_time = max(max_tau_time, tau_current(end));

end


%% ----- Beautification -----
grid(ax2, 'on');

xlabel(ax2, ...
    'Performance Ratio $\tau$ (Time)', ...
    'Interpreter', 'latex', ...
    'FontSize', 12);

% Hide duplicated y-axis labels
set(ax2, 'YTickLabel', []);

xlim(ax2, [1, 10]);
ylim(ax2, [0, 1]);

% Square plotting area
axis(ax2, 'square');

% Background
set(ax2, ...
    'Color', [0.96 0.96 0.96], ...
    'FontSize', 10, ...
    'Box', 'on');


%% ----- Legend -----
leg_right = legend(ax2, ...
                   algorithm_names, ...
                   'FontSize', 9, ...
                   'Interpreter', 'none', ...
                   'Box', 'on', ...
                   'Location', 'southeast');

hold(ax2, 'off');


%% ==================== Export ====================
% 如果需要保存为 EPS，可以使用下面的方式

% set(gcf, 'PaperPositionMode', 'auto');
% print(gcf, ...
%       'tau_performance_profile.eps', ...
%       '-depsc', ...
%       '-cmyk', ...
%       '-r300');

% 如果 MATLAB 版本支持 exportgraphics，也可以使用：
%
% exportgraphics(gcf, ...
%     'tau_performance_profile.eps', ...
%     'ContentType', 'vector');

end