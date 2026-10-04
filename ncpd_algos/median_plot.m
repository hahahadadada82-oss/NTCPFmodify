function median_plot(varargin)
% This function is to plot the median convergence curve for synthetic experiments
% Supports multiple calling conventions:
%   plot3o_allModes(o1, o2, o3, ...)
%   plot3o_allModes({o1, o2, o3}, axfs, legendNames)
%   plot3o_allModes(o1, o2, axfs, legendNames)

%% Improved input handling
% Check first few arguments to see if they are structs
o_cell = {};
otherArgs = {};
i = 1;

while i <= nargin
    if isstruct(varargin{i})
        % Current argument is a struct, add to o_cell
        o_cell{end+1} = varargin{i};
        i = i + 1;
    elseif iscell(varargin{i}) && ~isempty(varargin{i}) && isstruct(varargin{i}{1})
        % Current argument is a cell array containing structs
        o_cell = varargin{i};
        i = i + 1;
        otherArgs = varargin(i:end); % 提取后面的 axfs 和 legendNames
        break; % Remaining arguments are otherArgs
    else
        % Non-struct argument encountered, rest are otherArgs
        otherArgs = varargin(i:end);
        break;
    end
end

% Error if no struct arguments found
if isempty(o_cell)
    error('Must provide at least one result structure');
end

numAlgos = numel(o_cell);
fprintf('Detected %d algorithm results\n', numAlgos);

%% Parse other arguments
axfs = 14;  
legendNames = {};

numOtherArgs = numel(otherArgs);

if numOtherArgs >= 1 && ~isempty(otherArgs{1}) && isnumeric(otherArgs{1})
    axfs = otherArgs{1};
end
if numOtherArgs >= 2 && ~isempty(otherArgs{2}) && iscell(otherArgs{2})
    legendNames = otherArgs{2};
end

%% Define colors/styles
lw_all  = 0.5;  
lw_mean = 3.0;  

% Set default legend names if not provided
if isempty(legendNames)
    legendNames = arrayfun(@(i) sprintf('Algorithm %d', i), 1:numAlgos, 'UniformOutput', false);
end

% Extend legend names if not enough provided
if numel(legendNames) < numAlgos
    for i = numel(legendNames)+1:numAlgos
        legendNames{i} = sprintf('Algorithm %d', i);
    end
end

%% High-contrast color palette for up to 7 algorithms
% These colors are perceptually distinct and work well on white background
highContrastColors = [
    0.0000, 0.4470, 0.7410;   % Blue
    0.8500, 0.3250, 0.0980;   % Red
    0.4660, 0.6740, 0.1880;   % Green
    0.9290, 0.6940, 0.1250;   % Yellow/Orange
    0.4940, 0.1840, 0.5560;   % Purple
    0.3010, 0.7450, 0.9330;   % Cyan
    0.6350, 0.0780, 0.1840    % Dark red
];

all_colors  = cell(1, numAlgos);
mean_colors = cell(1, numAlgos);
lineStyles  = cell(1, numAlgos);

% Assign colors and line styles
lineStyleOptions = {'-', '--', ':', '-.', '--'};  % ensure variety
for algo_idx = 1:numAlgos
    colorIdx = mod(algo_idx-1, size(highContrastColors,1)) + 1;
    mean_colors{algo_idx} = highContrastColors(colorIdx, :);
    % Make the "all runs" version lighter by mixing with white
    all_colors{algo_idx} = mean_colors{algo_idx} + 0.65*(1 - mean_colors{algo_idx});
    all_colors{algo_idx}(all_colors{algo_idx} > 1) = 1;
    % Cycle line styles if more algorithms than colors
    styleIdx = mod(algo_idx-1, length(lineStyleOptions)) + 1;
    lineStyles{algo_idx} = lineStyleOptions{styleIdx};
end


% Define colors for additional algorithms
if numAlgos > 3   
    default_colors = lines(7);
    for i = 4:numAlgos   
        style_idx = mod(i-1, 4) + 1;
        base_color = default_colors(i-2, :);
        mean_colors{i} = base_color;
        all_colors{i} = base_color + 0.7*(1 - base_color);
        all_colors{i}(all_colors{i} > 1) = 1;
        line_style_options = {'-', '--', ':', '-.'};
        lineStyles{i} = line_style_options{style_idx};
    end
end

%% Create figure and axes
figure('Position', [100, 100, 800, 600]);
set(gcf, 'Color', 'w'); 

gap = 0.05; 
left_main = 0.10; 
right_main = left_main + 0.38 + gap;

ax1 = axes('Position', [left_main,  0.58, 0.38, 0.35]); % f vs iteration
ax2 = axes('Position', [right_main, 0.58, 0.38, 0.35]); % f vs time
ax3 = axes('Position', [left_main,  0.12, 0.38, 0.35]); % e vs iteration
ax4 = axes('Position', [right_main, 0.12, 0.38, 0.35]); % e vs time

%% Plot 1: f vs iteration
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    
    % Check if required fields exist
    if ~isfield(o, 'f') || ~isfield(o, 'mf_iter')
        warning('Algorithm %d missing required fields "f" or "mf_iter"', algo_idx);
        continue;
    end
    
    % Plot all runs
    if size(o.f, 1) > 1
        plot(ax1, o.f', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax1, 'on');
    
    % Plot median/mean
    plot(ax1, o.mf_iter, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax1, 'YScale', 'log');
grid(ax1, 'on');
ylim(ax1, [1e-9, 1e9]); 
xlim(ax1, 'tight');
set(ax1, 'YTick', 10.^(-9:3:9)); 
set(ax1, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [-9:3:9], 'UniformOutput', false));
ylabel(ax1, '$f(k)-f_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');

%% Plot 2: f vs time
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    
    % Check if required fields exist
    if ~isfield(o, 'f_t') || ~isfield(o, 'mf_t') || ~isfield(o_cell{1}, 't')
        warning('Algorithm %d missing required fields for time plot', algo_idx);
        continue;
    end
    
    T = o_cell{algo_idx}.t; 
    
    % Plot all runs
    if size(o.f_t, 1) > 1
        plot(ax2, T, o.f_t', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax2, 'on');
    
    % Plot median/mean
    plot(ax2, T, o.mf_t, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax2, 'YScale', 'log');
grid(ax2, 'on');
ylim(ax2, [1e-9, 1e9]); 
xlim(ax2, 'tight');
set(ax2, 'YTick', 10.^(-9:3:9)); 
set(ax2, 'YTickLabel', []);
ylabel(ax2, '$f($time$)-f_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');

linkaxes([ax1, ax2], 'y');

%% Plot 3: e vs iteration
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    
    % Check if required fields exist
    if ~isfield(o, 'e') || ~isfield(o, 'me_iter')
        warning('Algorithm %d missing required fields "e" or "me_iter"', algo_idx);
        continue;
    end
    
    % Plot all runs
    if size(o.e, 1) > 1
        plot(ax3, o.e', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax3, 'on');
    
    % Plot median/mean
    plot(ax3, o.me_iter, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax3, 'YScale', 'log');
grid(ax3, 'on');
ylim(ax3, [1e-9, 1e0]); 
xlim(ax3, 'tight');
set(ax3, 'YTick', 10.^(-9:3:0)); 
set(ax3, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [-9:3:0], 'UniformOutput', false));
xlabel(ax3, 'Iterations', 'fontsize', axfs); 
ylabel(ax3, '$e(k)-e_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');

%% Plot 4: e vs time
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    
    % Check if required fields exist
    if ~isfield(o, 'e_t') || ~isfield(o, 'me_t') || ~isfield(o_cell{1}, 't')
        warning('Algorithm %d missing required fields for time plot', algo_idx);
        continue;
    end
    
    T = o_cell{algo_idx}.t;
    
    % Plot all runs
    if size(o.e_t, 1) > 1
        plot(ax4, T, o.e_t', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax4, 'on');
    
    % Plot median/mean
    plot(ax4, T, o.me_t, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax4, 'YScale', 'log');
grid(ax4, 'on');
ylim(ax4, [1e-9, 1e0]); 
xlim(ax4, 'tight');
set(ax4, 'YTick', 10.^(-9:3:0)); 
set(ax4, 'YTickLabel', []);
xlabel(ax4, 'Time', 'fontsize', axfs); 
ylabel(ax4, '$e($time$)-e_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');

linkaxes([ax3, ax4], 'y');

%% Add legend
if numAlgos > 0
    leg = legend(ax4, legendNames(1:numAlgos), ...
                'FontSize', axfs-2, ...
                'Location', 'southwest', ...
                'Interpreter', 'latex');
    
    % 移除水平偏移，让图例完全在左下角
    % 如果觉得太靠左，可以保留一个小偏移：
    leg_pos = leg.Position;
    leg.Position = [leg_pos(1) - 0.012, leg_pos(2)- 0.014, leg_pos(3), leg_pos(4)];
end

%% Format all axes
for ax = [ax1, ax2, ax3, ax4]
    ax.FontSize = axfs;
    ax.TickLabelInterpreter = 'latex';
    ax.LineWidth = 1.2; 
    ax.XColor = [0.2 0.2 0.2]; 
    ax.YColor = [0.2 0.2 0.2];
end

fprintf('Plot completed successfully for %d algorithms\n', numAlgos);
exportgraphics(gcf, 'sparse_R20_noise.eps', 'ContentType', 'vector', 'Colorspace', 'cmyk');
end