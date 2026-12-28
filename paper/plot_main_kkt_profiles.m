%% Plot the paper's combined KKT performance profiles (MATLAB R2024a)
% Run from the NTCPFmodify repository root. No solver is executed.
% Edit only this configuration block to choose cases/methods/output.

repo = fileparts(mfilename('fullpath'));
studies = fullfile(repo, 'allatonce', 'results', 'studies');

mainDir = fullfile(studies, ...
    'paper_revision_6classes_seed1_t600_noise3_3', '01_screen');

% Used only when cases 3 or 4 are selected. Change this to mainDir to
% display the original high-collinearity screen (inner tolerance 0.1).
highDir = fullfile(studies, ...
    'paper_high_kkt1e4', '01_screen');

caseIDs = [1, 2, 5, 6];       % Four panels, as in the paper's Fig. 4.
% caseIDs = 1:6;              % Six panels (when C03/C04 are complete).

%% All 23 methods
methods = { ...
    'AHALS', 'HER', 'GN', 'L-BFGS-B'};

colors = [ ...
    102 102 102;    % AHALS
     17  17  17;    % HER
     33 102 172;    % GN
    202 103   2];   % L-BFGS-B

lineStyles = {'--', ':', '-.', '-.'};

%% Halpern configurations
steps = {'HA', 'HFA', 'HFB'};
modifications = {'N', 'E', 'R'};
projections = {'BF', 'AF'};

% Three colors for each Halpern step
palette = [
    180  80   0;    % HA-N
    230 140  30;    % HA-E
    150  30  30;    % HA-R

      0 100  80;    % HFA-N
      0 158 115;    % HFA-E
     80 180  50;    % HFA-R

    100  50 150;    % HFB-N
    178  24  43;    % HFB-E
    156  39 176];   % HFB-R

for i = 1:numel(steps)
    for j = 1:numel(modifications)
        colorIdx = (i-1)*3+j;

        for k = 1:numel(projections)

            methods{end+1} = sprintf( ...
                'AHALS-%s-%s-%s', ...
                steps{i}, modifications{j}, projections{k});

            colors(end+1,:) = palette(colorIdx,:);

            if strcmp(projections{k}, 'BF')
                lineStyles{end+1} = '-';
            else
                lineStyles{end+1} = '--';
            end

        end
    end
end

%% HC representative
methods{end+1} = 'AHALS-HC-N-BF';
colors(end+1,:) = [100 70 40];
lineStyles{end+1} = ':';

%% Normalize colors
colors = colors / 255;

assert(numel(methods)==23);

outputDir = fullfile(repo, 'paper_figures');
outputName = 'main_kkt_profiles';
tauMax = 100;
% ======================= End configuration ==============================

assert(numel(caseIDs) == numel(unique(caseIDs)), 'Duplicate case IDs.');
assert(~isempty(caseIDs) && all(ismember(caseIDs, 1:6)), ...
    'caseIDs must contain case numbers from 1 to 6.');
assert(size(colors,1) >= numel(methods) && numel(lineStyles) >= numel(methods), ...
    'Supply a colour and line style for every selected method.');

caseTags = { ...
    'C01_dense_low_clean_R5', ...
    'C02_dense_low_noisy_R5', ...
    'C03_dense_high_clean_R5', ...
    'C04_dense_high_noisy_R5', ...
    'C05_sparse_clean_R5', ...
    'C06_sparse_noisy_R5'};

caseTitles = { ...
    'Dense low-collinearity, clean', ...
    'Dense low-collinearity, noisy', ...
    'Dense high-collinearity, clean', ...
    'Dense high-collinearity, noisy', ...
    'Sparse, clean', ...
    'Sparse, noisy'};

% Read the complete 23-method saved profiles before opening a figure.
% Merely displaying a subset does NOT redefine the reference time.
profiles = cell(1,numel(caseIDs));
methodCols = cell(1,numel(caseIDs));
for k = 1:numel(caseIDs)
    id = caseIDs(k);
    base = mainDir;
    if ismember(id,[3 4]), base = highDir; end
    filename = fullfile(base,caseTags{id},'all_methods_kkt_profile.mat');
    assert(isfile(filename),'Missing profile file: %s',filename);
    P = load(filename,'tau','rho','methods','success_fraction','costs');
    assert(all(isfield(P,{'tau','rho','methods'})), ...
        'Required profile variables are missing in %s',filename);
    savedMethods = string(P.methods(:));
    assert(numel(savedMethods)==23, ...
        'Expected a full 23-method screen, found %d in %s.', ...
        numel(savedMethods),filename);
    [found,cols] = ismember(string(methods),savedMethods);
    assert(all(found),'Missing requested method(s) in %s: %s',filename, ...
        strjoin(methods(~found),', '));
    assert(size(P.rho,1)==numel(P.tau) && size(P.rho,2)==numel(savedMethods), ...
        'Invalid tau/rho dimensions in %s.',filename);
    profiles{k} = P;
    methodCols{k} = cols;
end

% Use the same eight colours and a single shared legend on all panels.
nRows = ceil(numel(caseIDs)/2);
nCols = min(2,numel(caseIDs));
fig = figure('Color','w','Units','centimeters', ...
    'Position',[2 2 18.0 5.0*nRows+1.4], ...
    'Renderer','painters');
tl = tiledlayout(fig,nRows,nCols,'TileSpacing','compact','Padding','compact');

shortNames = strrep(methods,'AHALS-','');
h = gobjects(1,numel(methods));
firstAx = [];
for k = 1:numel(caseIDs)
    id = caseIDs(k);
    P = profiles{k};
    cols = methodCols{k};
    ax = nexttile(tl);
    hold(ax,'on');
    for m = 1:numel(methods)
        line = stairs(ax,P.tau(:),P.rho(:,cols(m)), ...
            'Color',colors(m,:), 'LineStyle',lineStyles{m}, ...
            'LineWidth',1.2,'DisplayName',shortNames{m});
        if k==1, h(m)=line; end
    end
    if k==1, firstAx=ax; end
    set(ax,'XScale','log','FontName','Arial','FontSize',8, ...
        'LineWidth',0.65,'TickDir','out','Box','on', ...
        'XGrid','on','YGrid','on','GridAlpha',0.18, ...
        'XMinorGrid','off','YMinorGrid','off');
    xlim(ax,[1 tauMax]); ylim(ax,[0 1.02]);
    ticks = [1 2 5 10 20 50 100];
    ticks = ticks(ticks<=tauMax);
    xticks(ax,ticks);
    xticklabels(ax,cellstr(string(ticks)));
    yticks(ax,[0 .25 .5 .75 1]);
    title(ax,sprintf('(%c) C%02d: %s','a'+k-1,id,caseTitles{id}), ...
        'Interpreter','none','FontSize',8.5,'FontWeight','normal');
    if mod(k-1,nCols)==0
        ylabel(ax,'\rho_m(\tau)','Interpreter','tex');
    else
        ax.YTickLabel = [];
    end
    if k > (nRows-1)*nCols
        xlabel(ax,'Time ratio \tau','Interpreter','tex');
    else
        ax.XTickLabel = [];
    end
end

lgd = legend(firstAx,h,shortNames,'Interpreter','none', ...
    'NumColumns',4,'FontSize',8,'Box','off','Orientation','horizontal');
lgd.Layout.Tile = 'south';

if ~isfolder(outputDir), mkdir(outputDir); end
exportgraphics(fig,fullfile(outputDir,[outputName,'.pdf']), ...
    'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,fullfile(outputDir,[outputName,'.png']), ...
    'Resolution',300,'BackgroundColor','white');
savefig(fig,fullfile(outputDir,[outputName,'.fig']));
fprintf('Saved combined profiles in %s\n',outputDir);

% Success counts differ from rho(tauMax) whenever a finite time ratio lies
% beyond the displayed interval. Print the actual saved success fractions.
for k = 1:numel(caseIDs)
    P=profiles{k};
    if isfield(P,'costs')
        success = sum(isfinite(P.costs(:,methodCols{k})),1);
        total = size(P.costs,1);
        fprintf('\nC%02d: KKT success counts (all %d pairs):\n',caseIDs(k),total);
        disp(table(string(methods(:)),success(:), ...
            'VariableNames',{'Method','KKT_Success_Count'}));
    elseif isfield(P,'success_fraction')
        fprintf('\nC%02d: saved KKT success fractions:\n',caseIDs(k));
        fractions = P.success_fraction(methodCols{k});
        disp(table(string(methods(:)),fractions(:), ...
            'VariableNames',{'Method','KKT_Success_Fraction'}));
    end
end
