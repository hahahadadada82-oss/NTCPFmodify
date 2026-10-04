function median_plot_withrela_r(varargin)
% This function is to plot the median convergence curve for synthetic
% experiments with relative changes of objective values
% Layout: 3 columns x 2 rows
%   col1: ax1 f vs iter (top),  ax2 f vs time (bottom)
%   col2: ax3 e vs iter (top),  ax4 e vs time (bottom)
%   col3: ax5 rela vs iter (top), ax6 rela vs time (bottom)

%% Input handling
o_cell = {};
otherArgs = {};
i = 1;

while i <= nargin
    if isstruct(varargin{i})
        o_cell{end+1} = varargin{i};
        i = i + 1;
    elseif iscell(varargin{i}) && ~isempty(varargin{i}) && isstruct(varargin{i}{1})
        o_cell = varargin{i};
        i = i + 1;
        otherArgs = varargin(i:end);
        break;
    else
        otherArgs = varargin(i:end);
        break;
    end
end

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

if isempty(legendNames)
    legendNames = arrayfun(@(i) sprintf('Algorithm %d', i), 1:numAlgos, 'UniformOutput', false);
end
if numel(legendNames) < numAlgos
    for i = numel(legendNames)+1:numAlgos
        legendNames{i} = sprintf('Algorithm %d', i);
    end
end

highContrastColors = [
    0.0000, 0.4470, 0.7410;
    0.8500, 0.3250, 0.0980;
    0.4660, 0.6740, 0.1880;
    0.9290, 0.6940, 0.1250;
    0.4940, 0.1840, 0.5560;
    0.3010, 0.7450, 0.9330;
    0.6350, 0.0780, 0.1840
];

all_colors  = cell(1, numAlgos);
mean_colors = cell(1, numAlgos);
lineStyles  = cell(1, numAlgos);

lineStyleOptions = {'-', '--', ':', '-.', '--'};
for algo_idx = 1:numAlgos
    colorIdx = mod(algo_idx-1, size(highContrastColors,1)) + 1;
    mean_colors{algo_idx} = highContrastColors(colorIdx, :);
    all_colors{algo_idx} = mean_colors{algo_idx} + 0.65*(1 - mean_colors{algo_idx});
    all_colors{algo_idx}(all_colors{algo_idx} > 1) = 1;
    styleIdx = mod(algo_idx-1, length(lineStyleOptions)) + 1;
    lineStyles{algo_idx} = lineStyleOptions{styleIdx};
end

% Additional colors for algorithms beyond 3
if numAlgos > 6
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

%% Create figure and axes (3 columns x 2 rows)
figure('Position', [100, 50, 1400, 750]);
set(gcf, 'Color', 'w');

% Layout parameters (enlarged margins & gaps to avoid label overlap)
margin_left = 0.13;
margin_right = 0.04;
margin_top = 0.06;
margin_bottom = 0.08;
h_gap = 0.07;
v_gap = 0.08;

total_width = 1 - margin_left - margin_right;
total_height = 1 - margin_top - margin_bottom;
col_width = (total_width - 2*h_gap) / 3;
row_height = (total_height - v_gap) / 2;

% Positions for each subplot (row-major order)
pos = zeros(6,4);
for row = 0:1
    for col = 0:2
        idx = row*3 + col + 1;
        left = margin_left + col * (col_width + h_gap);
        bottom = margin_bottom + (1-row) * (row_height + v_gap);
        pos(idx,:) = [left, bottom, col_width, row_height];
    end
end

% Layout: col1=[ax1(top),ax2(bot)], col2=[ax3(top),ax4(bot)], col3=[ax5(top),ax6(bot)]
ax1 = axes('Position', pos(1,:));   % top-left
ax2 = axes('Position', pos(4,:));   % bottom-left
ax3 = axes('Position', pos(2,:));   % top-middle
ax4 = axes('Position', pos(5,:));   % bottom-middle
ax5 = axes('Position', pos(3,:));   % top-right
ax6 = axes('Position', pos(6,:));   % bottom-right

%% Plot 1: f vs iteration
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    if ~isfield(o, 'f') || ~isfield(o, 'mf_iter')
        warning('Algorithm %d missing required fields "f" or "mf_iter"', algo_idx);
        continue;
    end
    if size(o.f, 1) > 1
        plot(ax1, o.f', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax1, 'on');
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
xlabel(ax1, 'Iteration', 'fontsize', axfs, 'interpreter', 'latex');
%% Plot 2: f vs time
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    if ~isfield(o, 'f_t') || ~isfield(o, 'mf_t') || ~isfield(o_cell{1}, 't')
        warning('Algorithm %d missing required fields for time plot', algo_idx);
        continue;
    end
    T = o_cell{algo_idx}.t;
    if size(o.f_t, 1) > 1
        plot(ax2, T, o.f_t', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax2, 'on');
    plot(ax2, T, o.mf_t, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax2, 'YScale', 'log');
grid(ax2, 'on');
ylim(ax2, [1e-9, 1e9]);
xlim(ax2, 'tight');
set(ax2, 'YTick', 10.^(-9:3:9));
set(ax2, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [-9:3:9], 'UniformOutput', false));
ylabel(ax2, '$f($time$)-f_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');
xlabel(ax2, 'Time', 'fontsize', axfs, 'interpreter', 'latex');
linkaxes([ax1, ax2], 'y');

%% Plot 3: e vs iteration
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    if ~isfield(o, 'e') || ~isfield(o, 'me_iter')
        warning('Algorithm %d missing required fields "e" or "me_iter"', algo_idx);
        continue;
    end
    if size(o.e, 1) > 1
        plot(ax3, o.e', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax3, 'on');
    plot(ax3, o.me_iter, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax3, 'YScale', 'log');
grid(ax3, 'on');
ylim(ax3, [1e-9, 1e0]);
xlim(ax3, 'tight');
set(ax3, 'YTick', 10.^(-9:3:0));
set(ax3, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [-9:3:0], 'UniformOutput', false));
ylabel(ax3, '$e(k)-e_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');
xlabel(ax3, 'Iteration', 'fontsize', axfs, 'interpreter', 'latex');
%% Plot 4: e vs time
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    if ~isfield(o, 'e_t') || ~isfield(o, 'me_t') || ~isfield(o_cell{1}, 't')
        warning('Algorithm %d missing required fields for time plot', algo_idx);
        continue;
    end
    T = o_cell{algo_idx}.t;
    if size(o.e_t, 1) > 1
        plot(ax4, T, o.e_t', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax4, 'on');
    plot(ax4, T, o.me_t, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax4, 'YScale', 'log');
grid(ax4, 'on');
ylim(ax4, [1e-9, 1e0]);
xlim(ax4, 'tight');
set(ax4, 'YTick', 10.^(-9:3:0));
set(ax4, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [-9:3:0], 'UniformOutput', false));
ylabel(ax4, '$e($time$)-e_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');
xlabel(ax4, 'Time', 'fontsize', axfs, 'interpreter', 'latex');
linkaxes([ax3, ax4], 'y');

%% Plot 5: rela vs iteration
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    if ~isfield(o, 'rela_f') || ~isfield(o, 'mrela_iter')
        warning('Algorithm %d missing required fields "rela_f" or "mrela_iter"', algo_idx);
        continue;
    end
    if size(o.rela_f, 1) > 1
        plot(ax5, o.rela_f', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax5, 'on');
    plot(ax5, o.mrela_iter, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax5, 'YScale', 'log');
grid(ax5, 'on');
ylim(ax5, [1e-9, 1e9]);
xlim(ax5, 'tight');
set(ax5, 'YTick', 10.^(-9:3:9));
set(ax5, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [-9:3:9], 'UniformOutput', false));
ylabel(ax5, '$\mathrm{rela}(k)-\mathrm{rela}_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');
xlabel(ax5, 'Iteration', 'fontsize', axfs, 'interpreter', 'latex');
%% Plot 6: rela vs time
for algo_idx = 1:numAlgos
    o = o_cell{algo_idx};
    if ~isfield(o, 'rela_t') || ~isfield(o, 'mrela_t') || ~isfield(o_cell{1}, 't')
        warning('Algorithm %d missing required fields for time plot (rela)', algo_idx);
        continue;
    end
    T = o_cell{algo_idx}.t;
    if size(o.rela_t, 1) > 1
        plot(ax6, T, o.rela_t', 'color', all_colors{algo_idx}, 'linewidth', lw_all, 'HandleVisibility', 'off');
    end
    hold(ax6, 'on');
    plot(ax6, T, o.mrela_t, 'color', mean_colors{algo_idx}, 'linestyle', lineStyles{algo_idx},...
         'linewidth', lw_mean, 'DisplayName', legendNames{algo_idx});
end
set(ax6, 'YScale', 'log');
grid(ax6, 'on');
ylim(ax6, [1e-9, 1e9]);
xlim(ax6, 'tight');
set(ax6, 'YTick', 10.^(-9:3:9));
set(ax6, 'YTickLabel', arrayfun(@(x) sprintf('$10^{%d}$', x), [-9:3:9], 'UniformOutput', false));
ylabel(ax6, '$\mathrm{rela}($time$)-\mathrm{rela}_{\min}$', 'fontsize', axfs, 'interpreter', 'latex');
xlabel(ax6, 'Time', 'fontsize', axfs, 'interpreter', 'latex');
linkaxes([ax5, ax6], 'y');

%% Add legend (placed on ax6)
if numAlgos > 0
    leg = legend(ax6, legendNames(1:numAlgos), ...
                'FontSize', axfs-2, ...
                'Location', 'southwest', ...
                'Interpreter', 'latex');
    leg_pos = leg.Position;
    leg.Position = [leg_pos(1) - 0.015, leg_pos(2) + 0.02, leg_pos(3), leg_pos(4)];
end

%% Format all axes
allAxes = [ax1, ax2, ax3, ax4, ax5, ax6];
for ax = allAxes
    ax.FontSize = axfs;
    ax.TickLabelInterpreter = 'latex';
    ax.LineWidth = 1.2;
    ax.XColor = [0.2 0.2 0.2];
    ax.YColor = [0.2 0.2 0.2];
end

fprintf('Plot completed successfully for %d algorithms\n', numAlgos);
exportgraphics(gcf, 'sparse_R20_noise.eps', 'ContentType', 'vector', 'Colorspace', 'cmyk');
end