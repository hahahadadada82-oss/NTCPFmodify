%% data input
data70 = [97.22, 97.92, 99.77; 96.99, 98.84, 99.54; 98.84, 99.54, 99.31;
          97.45, 98.61, 98.61; 97.45, 98.15, 98.38; 97.45, 99.31, 99.54;
          96.06, 98.15, 98.84; 97.69, 99.07, 99.54; 98.38, 98.38, 99.07;
          96.99, 98.38, 97.69; 96.53, 98.61, 99.31; 96.76, 99.77, 99.54;
          98.15, 98.84, 99.31; 97.92, 98.38, 98.84; 96.76, 97.92, 98.84];
          
data30 = [91.46, 96.33, 96.03; 89.08, 97.02, 96.33; 90.27, 95.83, 95.93;
          84.61, 94.54, 95.33; 95.23, 95.63, 96.82; 94.24, 96.92, 97.62;
          91.16, 96.33, 97.02; 93.05, 96.62, 96.52; 92.65, 95.83, 97.72;
          90.27, 95.73, 97.02; 88.98, 95.53, 96.33; 94.14, 95.23, 95.13;
          94.34, 96.72, 96.03; 93.64, 95.73, 97.32; 92.65, 96.62, 96.92];

algorithms = {'HER', 'HFAEBF', 'HFBEBF'};   

allAcc = [data70(:); data30(:)]; 

groupTrain = [repmat({'70%'}, 45, 1); repmat({'30%'}, 45, 1)];

algoCol = [repmat(algorithms(1), 15, 1); ...
           repmat(algorithms(2), 15, 1); ...
           repmat(algorithms(3), 15, 1)];
groupAlgo = [algoCol; algoCol];

%% Plot
figure('Position', [100, 100, 900, 450]);

boxplot(allAcc, {groupTrain, groupAlgo}, ...
    'Widths', 0.6, ...
    'Symbol', 'o', ...
    'FactorSeparator', 1);   

ylabel('Classification Accuracy (%)', 'FontSize', 12);

colors = lines(3);
h = findobj(gca, 'Tag', 'Box');
h = flipud(h); 

for j = 1:length(h)
    c_idx = mod(j-1, 3) + 1; 
    patch(get(h(j), 'XData'), get(h(j), 'YData'), ...
          colors(c_idx, :), 'FaceAlpha', 0.4, 'EdgeColor', 'k');
end

hold on;
hLegend = zeros(1, 3);
for a = 1:3
    hLegend(a) = plot(NaN, NaN, 's', 'MarkerFaceColor', colors(a,:), ...
        'MarkerEdgeColor', 'k', 'MarkerSize', 10);
end
legend(hLegend, algorithms, 'Location', 'best', 'FontSize', 10);
hold off;

grid on;
set(gca, 'FontSize', 11);