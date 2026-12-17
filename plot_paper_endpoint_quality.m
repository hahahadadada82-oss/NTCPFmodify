function plot_paper_endpoint_quality(source, output_dir, show_figures, save_fig)
%PLOT_PAPER_ENDPOINT_QUALITY Final 2-by-3 synthetic endpoint plot.
% SOURCE is a C01/C02/C05/C06 cell array of saved case folders, the
% common screen folder, or the archived case-suffixed CSV folder/ZIP.
% Top: C01 objective, C02 direction and weight errors.
% Bottom: C05 objective, C06 direction and weight errors.
% Raw budget-limited endpoints only; KKT hits and misses are both included.
%
% Use plot_paper_figures('endpoints', options) for repository defaults.
if nargin < 3, show_figures = false; end
if nargin < 4, save_fig = true; end
if ~isfolder(output_dir), mkdir(output_dir); end

cases = ["C01","C02","C05","C06"];
case_dirs = ["C01_dense_low_clean_R5","C02_dense_low_noisy_R5", ...
    "C05_sparse_clean_R5","C06_sparse_noisy_R5"];
run_stem = "endpoint_distribution_by_run";
stat_stem = "endpoint_distribution_summary";
if iscell(source) || (isstring(source) && ~isscalar(source))
    assert(numel(source)==4, 'Endpoint case folders must be in order C01, C02, C05, C06.');
    source = string(source(:).');
    assert(all(strlength(source)>0) && numel(unique(source))==4, ...
        'Each of the four endpoint case folders must be nonempty and distinct.');
    run_paths = fullfile(source,run_stem+".csv");
    summary_paths = fullfile(source,stat_stem+".csv");
else
    assert((ischar(source) && isrow(source)) || (isstring(source) && isscalar(source)), ...
        'Endpoint source must be a case-folder list, directory or ZIP file.');
    if isfile(source)
        [~,~,ext] = fileparts(source);
        assert(strcmpi(ext,'.zip'), 'Expected a ZIP archive or an endpoint results directory.');
        archive = source;
        source = tempname;
        mkdir(source);
        clean_temp = onCleanup(@() rmdir(source,'s')); %#ok<NASGU>
        unzip(archive,source);
    end
    assert(isfolder(source), 'Endpoint source directory was not found: %s', char(source));
    if all(isfolder(fullfile(source,case_dirs)))
        run_paths = fullfile(source,case_dirs,run_stem+".csv");
        summary_paths = fullfile(source,case_dirs,stat_stem+".csv");
    else
        first_csv = run_stem+"C01.csv";
        if ~isfile(fullfile(source,first_csv))
            matches=dir(fullfile(source,'**',first_csv));
            assert(numel(matches)==1, ...
                'Expected one location for the archived %s beneath %s.',char(first_csv),char(source));
            source=matches(1).folder;
        end
        run_paths=fullfile(source,run_stem+cases+".csv");
        summary_paths=fullfile(source,stat_stem+cases+".csv");
    end
end
byRun = cell(size(cases));
summary = cell(size(cases));
for k=1:numel(cases)
    assert(isfile(run_paths(k)) && isfile(summary_paths(k)), ...
        'Missing endpoint-distribution CSVs for %s: %s / %s.', ...
        char(cases(k)),char(run_paths(k)),char(summary_paths(k)));
    byRun{k}=readtable(run_paths(k),'TextType','string','VariableNamingRule','preserve');
    summary{k}=readtable(summary_paths(k),'TextType','string','VariableNamingRule','preserve');
end

fullNames = ["AHALS", "HER", "GN", "L-BFGS-B", ...
    "AHALS-HFA-E-BF", "AHALS-HFB-E-BF", "AHALS-HFB-R-AF", "AHALS-HA-R-AF"];
displayNames = erase(fullNames, "AHALS-");
colors = [102 102 102; 31 31 31; 0 114 170; 196 89 4; ...
    0 140 107; 159 36 95; 102 82 162; 139 98 0] ./ 255;
f = 'f_data_last_within_budget';
d = 'factor_direction_error';
w = 'factor_weight_error';
fLabel = 'Terminal objective $f$';
dLabel = 'Factor direction error $e_{\mathrm{dir}}$';
wLabel = 'Component-weight error $e_{\mathrm{wt}}$';

% Keep panel-specific limits for legibility, but expand them if needed
% rather than silently dropping outliers from a different input archive.
specs = [ ...
    panel("C01", f, fLabel, 'log', [1e-24, 1e-10], ...
        [1e-24, 1e-20, 1e-16, 1e-12], ''), ...
    panel("C05", f, fLabel, 'log', [2e-19, 8e9], ...
        [1e-18, 1e-12, 1e-6, 1, 1e6], ''), ...
    panel("C02", d, dLabel, 'linear', [0.05112, 0.05203], ...
        [0.0512, 0.0514, 0.0516, 0.0518, 0.0520], '%.4f'), ...
    panel("C06", d, dLabel, 'log', [0.035, 0.95], ...
        [0.04, 0.1, 0.2, 0.5, 0.8], '%.2g'), ...
    panel("C02", w, wLabel, 'linear', [0.17658, 0.1789], ...
        [0.1768, 0.1774, 0.1780, 0.1786], '%.4f'), ...
    panel("C06", w, wLabel, 'linear', [0.115, 0.485], ...
        [0.15, 0.25, 0.35, 0.45], '%.2f')];

specs = specs([1:2:end,2:2:end]);
nRows = 2; nCols = 3;
figHeight = 3.20;
vis='off'; if show_figures, vis='on'; end
fig = figure('Color','white','Visible',vis,'Units','inches', ...
    'Position', [1, 1, 7.10, figHeight], 'InvertHardcopy', 'off', ...
    'Name', 'Selected methods: endpoint distributions', 'NumberTitle', 'off');
jitter = RandStream('mt19937ar', 'Seed', 20261215);
colLeft = 0.125;
colGap = 0.036;
colWidth = (0.984-colLeft-(nCols-1)*colGap)/nCols;
rowBottom = 0.3731/figHeight;
rowTop = 1 - 0.0697/figHeight;
rowGap = 0.4740/figHeight;
rowHeight = (rowTop-rowBottom-(nRows-1)*rowGap)/nRows;

for k = 1:numel(specs)
    p = specs(k);
    ci = find(cases == p.Case, 1);
    r = floor((k-1)/nCols);
    c = mod(k-1,nCols);
    pos = [colLeft+c*(colWidth+colGap), ...
           rowTop-rowHeight-r*(rowHeight+rowGap), colWidth, rowHeight];
    ax = axes('Parent', fig, 'Position', pos); %#ok<LAXES>
    drawPanel(ax, p, byRun{ci}, summary{ci}, fullNames, displayNames, ...
              colors, c == 0, jitter);
end
drawnow;
stem=fullfile(output_dir,'endpoint_quality_selected_8_2x3');
outputPdf=[char(stem) '.pdf'];
exportgraphics(fig, outputPdf, 'ContentType', 'vector', 'BackgroundColor', 'white');
if save_fig, savefig(fig,[char(stem) '.fig']); end
if ~show_figures, close(fig); end
fprintf('Saved endpoint distribution figure to %s\n', outputPdf);
end

function drawPanel(ax, p, runs, summary, names, labels, colors, showNames, jitter)
    n = numel(names);
    assert(ismember(p.Metric, runs.Properties.VariableNames), ...
        '%s: the by-run CSV does not contain %s.', char(p.Case), p.Metric);
    isMethod = strtrim(string(runs.method));
    isStatMethod = strtrim(string(summary.method));
    isMetric = strtrim(string(summary.metric));
    xRaw = toNumeric(runs.(p.Metric));
    successRaw = toLogical(runs.kkt_success);
    isLog = strcmp(p.Scale,'log');
    in_panel = ismember(isMethod,names) & isfinite(xRaw);
    zero_floor = NaN;
    if isLog && any(xRaw(in_panel)==0)
        positive=xRaw(in_panel & xRaw>0);
        zero_floor=p.Limits(1)/10;
        if ~isempty(positive), zero_floor=min(zero_floor,min(positive)/10); end
        zero_floor=max(realmin,zero_floor);
        fprintf('%s / %s: exact zeros displayed at %.4g on the log axis.\n', ...
            char(p.Case),p.Metric,zero_floor);
    end

    set(ax, 'XScale', p.Scale, 'YDir', 'reverse', 'YLim', [0.45, n+0.55], ...
        'YTick', 1:n, 'XAxisLocation', 'bottom', 'TickDir', 'out', ...
        'TickLength', [0.006, 0.006], 'TickLabelInterpreter', 'none', ...
        'FontName', 'Arial', 'FontSize', 7.4, 'Box', 'on', ...
        'LineWidth', 0.55, 'XColor', [0.19 0.20 0.22], 'YColor', [0.19 0.20 0.22], ...
        'XMinorTick', 'off', 'YMinorTick', 'off', 'XGrid', 'on', 'YGrid', 'off', ...
        'GridColor', [0.79 0.81 0.83], 'GridAlpha', 0.56, 'Layer', 'bottom');
    if showNames
        yticklabels(ax, cellstr(labels));
    else
        yticklabels(ax, repmat({''}, 1, n));
    end
    hold(ax, 'on');

    observed = [];
    for j = 1:n
        use = isMethod == names(j);
        assert(nnz(use)==100, '%s: expected 100 endpoint rows for %s.', char(p.Case), char(names(j)));
        if ismember('problem', runs.Properties.VariableNames)
            ids = string(runs.problem(use));
            assert(numel(ids) == numel(unique(ids)), '%s: duplicate runs for %s.', ...
                char(p.Case), char(names(j)));
        end
        which = isStatMethod == names(j) & isMetric == string(p.Metric);
        assert(sum(which) == 1, '%s: expected exactly one summary row for %s / %s.', ...
            char(p.Case), char(names(j)), p.Metric);
        x = xRaw(use);
        hits = successRaw(use);
        assert(all(ismember(hits, [0, 1])), '%s: invalid KKT-success column.', char(p.Case));
        valid = isfinite(x);
        nValid = toNumeric(summary.finite_count(which));
        nRows = toNumeric(summary.runs(which));
        assert(nnz(valid) == nValid && nnz(use) == nRows, ...
            '%s: by-run and summary CSV counts differ for %s / %s.', ...
            char(p.Case), char(names(j)), p.Metric);
        assert(all(x(valid)>=0), '%s: unexpected negative endpoint metric.', char(p.Case));
        if isfinite(zero_floor), x(x==0)=zero_floor; end

        y = j + 0.492*(rand(jitter, numel(x), 1)-0.5);
        color = colors(j,:);
        a = valid & hits == 1;
        b = valid & hits == 0;
        if any(a)
            scatter(ax, x(a), y(a), 5, color, 'o', 'filled', ...
                'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.23);
        end
        if any(b)
            scatter(ax, x(b), y(b), 9.5, color, 'x', ...
                'LineWidth', 0.48, 'MarkerEdgeAlpha', 0.37);
        end
        observed = [observed; x(valid)]; %#ok<AGROW>
        if nValid > 0
            q = [toNumeric(summary.q25(which)), toNumeric(summary.median(which)), ...
                 toNumeric(summary.q75(which))];
            assert(all(isfinite(q)) && issorted(q), ...
                '%s: invalid archived quartiles for %s / %s.', ...
                char(p.Case), char(names(j)), p.Metric);
            if isfinite(zero_floor), q(q==0)=zero_floor; end
            plot(ax, q([1 3]), [j j], '-', 'Color', color, 'LineWidth', 1.15);
            plot(ax, q(2), j, 'o', 'MarkerSize', 3.5, 'LineWidth', 0.9, ...
                'Color', color, 'MarkerFaceColor', 'white');
            observed = [observed; q(:)]; %#ok<AGROW>
        end
    end
    if isempty(observed) || all(observed >= p.Limits(1) & observed <= p.Limits(2))
        xlim(ax, p.Limits);
        xticks(ax, p.Ticks);
    else
        low = min([p.Limits(1); observed]);
        high = max([p.Limits(2); observed]);
        if strcmp(p.Scale, 'log')
            xlim(ax, [low/1.06, high*1.06]);
        else
            delta = 0.025*(high-low);
            xlim(ax, [low-delta, high+delta]);
        end
        ax.XTickMode = 'auto';
    end
    if ~isempty(p.TickFormat)
        xtickformat(ax, p.TickFormat);
    end
    xlabel(ax, p.Label, 'FontSize', 8, 'Interpreter', 'latex');
end

function p = panel(caseName, metric, label, scale, limits, ticks, tickFormat)
    p = struct('Case', caseName, 'Metric', metric, 'Label', label, ...
        'Scale', scale, 'Limits', limits, 'Ticks', ticks, 'TickFormat', tickFormat);
end

function x = toNumeric(v)
    if isnumeric(v) || islogical(v)
        x = double(v(:));
    else
        x = str2double(string(v(:)));
    end
end

function x = toLogical(v)
    if isnumeric(v) || islogical(v)
        x = double(v(:));
        return;
    end
    s = lower(strtrim(string(v(:))));
    assert(all(ismember(s,["0","1","false","true"])),'Invalid KKT-success labels.');
    x = double(s=="1" | s=="true");
end
