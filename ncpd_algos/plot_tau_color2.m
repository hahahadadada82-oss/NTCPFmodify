function plot_tau_color2(performance_data, algorithm_names, data_type)
% This function is used to plot the τ-performance profile of algorithms.
% It can plot either a single profile (steps OR time) or both side-by-side.
%
% Input:
%   performance_data : EITHER
%       1) A single m x n matrix (for steps OR time)
%       2) A 1x2 cell array {tausteps, tautimes} of two m x n matrices
%          where m = number of algorithms, n = number of problem instances.
%
%   algorithm_names : 1 x m cell array of strings containing algorithm names.
%
%   data_type : (REQUIRED only if performance_data is a single matrix)
%       String specifying the data type. Use 'steps' for iteration steps
%       or 'time' for CPU time. This determines the x-axis label.
%       (Ignored if performance_data is a cell array).

% ========== Step 1: Parse and validate input arguments ==========
if iscell(performance_data) && numel(performance_data) == 2
    % Case: User provided a cell array {tausteps, tautimes}
    plot_both = true;
    tausteps = performance_data{1};
    tautimes = performance_data{2};
    
    [m1, n1] = size(tausteps);
    [m2, n2] = size(tautimes);
    if m1 ~= m2
        error('tausteps and tautimes must have the same number of rows (algorithms).');
    end
    m = m1; % Number of algorithms
    
else
    % Case: User provided a single matrix
    plot_both = false;
    
    if nargin < 3
        error(['When providing a single performance matrix, you must specify the data_type.', ...
               newline, 'Usage: plot_tau_color(matrix, names, ''steps'') or plot_tau_color(matrix, names, ''time'')']);
    end
    
    if ~any(strcmpi(data_type, {'steps', 'time'}))
        error('data_type must be either ''steps'' or ''time''.');
    end
    
    single_data_matrix = performance_data;
    [m, n] = size(single_data_matrix);
end

% Validate algorithm_names length matches number of algorithms (m)
if length(algorithm_names) ~= m
    error('Number of algorithm names must match the number of rows in the performance data matrix.');
end

% ========== Step 2: Setup figure and visual properties ==========
% Define line styles and colors (same as before)
line_styles = {'-', '--', ':', '-.'};
if m <= 8
    distinct_colors = [
        0.47 0.67 0.19; 0.85 0.33 0.10; 0.93 0.69 0.13;
        0.49 0.18 0.56; 0.00 0.45 0.74; 0.77 0.05 0.33;
        0.30 0.75 0.93; 0.64 0.08 0.18;
        ];
    colors = distinct_colors(1:m, :);
else
    hues = linspace(0, 1, m);
    hues = hues(randperm(m));
    saturation = 0.85;
    value = 0.90;
    colors = hsv2rgb([hues(:), saturation*ones(m,1), value*ones(m,1)]);
end

% Create figure with appropriate size
if plot_both
    % Larger figure for two subplots
    figure('Position', [100, 100, 800, 400], 'Color', 'w', 'InvertHardcopy', 'off');
    subplot_width = 0.35;
    subplot_height = 0.7;
    left_margin = 0.1;
    subplot_gap = 0.05;
    ax1_pos = [left_margin, 0.2, subplot_width, subplot_height];
    ax2_pos = [left_margin + subplot_width + subplot_gap, 0.2, subplot_width, subplot_height];
else
    % Standard figure for a single plot
    figure('Position', [100, 100, 700, 600], 'Color', 'w', 'InvertHardcopy', 'off');
    single_plot_pos = [0.15, 0.15, 0.7, 0.7];
end

% ========== Step 3: Define the core plotting function ==========
% This nested function avoids code duplication for plotting a τ-profile.
    function plot_single_tau_profile(ax, data_matrix, xlabel_str)
        % Plots a τ-performance profile on given axes.
        % ax: axes handle to plot on
        % data_matrix: m x n performance matrix
        % xlabel_str: string for the x-axis label
        
        axes(ax); % Make ax the current axes
        hold on;
        
        % Calculate τ ratios: performance / best_performance for each problem
        best_performance_per_problem = min(data_matrix, [], 1);
        tau_ratios = data_matrix ./ best_performance_per_problem;
        
        for i = 1:m
            % Sort τ values for the i-th algorithm
            tau_sorted = sort(tau_ratios(i, :));
            prob = (1:size(tau_ratios, 2)) / size(tau_ratios, 2);
            
            % Extend for the final step in the staircase plot
            tau_extended = [tau_sorted, 10];
            prob_extended = [prob, 1];
            
            stairs([0, tau_extended], [0, prob_extended], ...
                'LineWidth', 2.5, ...
                'Color', colors(i, :), ...
                'LineStyle', line_styles{mod(i-1, 4) + 1});
        end
        
        % Beautify the plot
        grid on;
        xlabel(xlabel_str, 'Interpreter', 'latex', 'FontSize', 12);
        ylabel('Fraction of Problems Solved', 'FontSize', 12);
        xlim([1, 10]);
        ylim([0, 1]);
        axis square;
        set(gca, 'Color', [0.96 0.96 0.96]);
        hold off;
    end

% ========== Step 4: Perform the actual plotting ==========
if plot_both
    % Plot 1: Iteration Steps
    ax1 = axes('Position', ax1_pos);
    plot_single_tau_profile(ax1, tausteps, 'Performance Ratio $\tau$ (Iteration steps)');
    
    % Plot 2: CPU Time
    ax2 = axes('Position', ax2_pos);
    plot_single_tau_profile(ax2, tautimes, 'Performance Ratio $\tau$ (Time)');
    set(ax2, 'YTickLabel', []); % Remove redundant y-axis labels for the right plot
    legend_ax = ax2; % Attach legend to the right subplot
else
    % Plot a single τ-profile
    ax = axes('Position', single_plot_pos);
    if strcmpi(data_type, 'steps')
        xlabel_str = 'Performance Ratio $\tau$ (Iteration steps)';
    else % 'time'
        xlabel_str = 'Performance Ratio $\tau$ (Time)';
    end
    plot_single_tau_profile(ax, single_data_matrix, xlabel_str);
    legend_ax = ax; % Attach legend to the single axes
end

% ========== Step 5: Create and position the legend ==========
% Create adaptive multi-column legend
if m > 8
    num_columns = min(3, ceil(m/6));
    leg = legend(legend_ax, algorithm_names, 'FontSize', 9, ...
        'Interpreter', 'none', 'NumColumns', num_columns, 'Box', 'on');
else
    leg = legend(legend_ax, algorithm_names, 'FontSize', 9, ...
        'Interpreter', 'none', 'Box', 'on');
end

% Position the legend
leg.Units = 'normalized';
legend_width = 0.3;
legend_height = 0.1;

if plot_both
    % Position legend at the bottom-right of the right subplot
    legend_x = ax2_pos(1) + ax2_pos(3) - legend_width;
    legend_y = ax2_pos(2);
else
    % Position legend at the bottom-right of the single plot
    legend_x = single_plot_pos(1) + single_plot_pos(3) - legend_width;
    legend_y = single_plot_pos(2);
end
set(leg, 'Position', [legend_x, legend_y, legend_width, legend_height]);

% ========== Step 6: Save the figure ==========
% Save in CMYK color mode, suitable for academic publications
print('tau_performance_profile.eps', '-depsc', '-cmyk', '-r300');
fprintf('τ-performance profile saved as: tau_performance_profile.eps\n');

end