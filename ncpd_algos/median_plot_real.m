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

%% Color and style setup
all_colors  = cell(1, numAlgos);
mean_colors = cell(1, numAlgos);
lineStyles  = cell(1, numAlgos);

% Define colors for first two algorithms
if numAlgos >= 1
    mean_colors{1} = [0.5, 0.0, 0.8];    % Purple
    all_colors{1}  = [0.8, 0.7, 1.0];    % Light purple
    lineStyles{1} = '-';
end

if numAlgos >= 2
    mean_colors{2} = [0.92, 0.47, 0.20]; % Orange
    all_colors{2}  = [1.0, 0.8, 0.6];    % Light orange
    lineStyles{2} = '-';
end

% Define colors for additional algorithms
if numAlgos > 2
    default_colors = lines(7);
    for i = 3:numAlgos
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
% 增大画布大小，增加子图间距
figure('Position', [100, 100, 800, 350]);  % 修改为 800x350
set(gcf, 'Color', 'w'); 

gap = 0.08;  % 增加间距
left_main = 0.10; 
right_main = left_main + 0.4 + gap;  % 保持子图宽度0.4，增加gap

% 创建正方形子图，调整垂直位置使其填充更多空间
% 子图高度增加到0.75，垂直位置降低到0.18
ax1 = axes('Position', [left_main, 0.18, 0.4, 0.75]);  % f vs iteration
ax2 = axes('Position', [right_main, 0.18, 0.4, 0.75]);  % f vs time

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
ylim(ax1, [1e3, 1e15]); 
xlim(ax1, 'tight');
set(ax1, 'YTick', 10.^(3:3:15)); 
set(ax1, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [3:3:15], 'UniformOutput', false));
xlabel(ax1, 'Iterations', 'fontsize', axfs); 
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
ylim(ax2, [1e3, 1e15]); 
xlim(ax2, 'tight');
set(ax2, 'YTick', 10.^(3:3:15)); 
set(ax2, 'YTickLabel', []);
xlabel(ax2, 'Time', 'fontsize', axfs); 
ylabel(ax2, '$f($time$)-f_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');

linkaxes([ax1, ax2], 'y');

%% Add legend to the second subplot (f vs time)
if numAlgos > 0
    leg = legend(ax2, legendNames(1:numAlgos), ...
                'FontSize', axfs-2, ...
                'Location', 'southwest', ...
                'Interpreter', 'latex');
    
    % 调整图例位置
    leg_pos = leg.Position;
    leg.Position = [leg_pos(1) - 0.012, leg_pos(2) - 0.014, leg_pos(3), leg_pos(4)];
end

%% Format all axes
for ax = [ax1, ax2]
    ax.FontSize = axfs;
    ax.TickLabelInterpreter = 'latex';
    ax.LineWidth = 1.2; 
    ax.XColor = [0.2 0.2 0.2]; 
    ax.YColor = [0.2 0.2 0.2];
end

fprintf('Plot completed successfully for %d algorithms\n', numAlgos);
exportgraphics(gcf, 'r15.eps', 'ContentType', 'vector', 'Colorspace', 'cmyk');
end