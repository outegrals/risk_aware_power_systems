function plot_mg100_return_variability()
% Plot Table IV returns with the variation across paired 48-hour runs.
root = fileparts(fileparts(mfilename('fullpath')));
resultsFile = fullfile(root,'extended_validation','results','full','dynamic_microgrids.json');
report = jsondecode(fileread(resultsFile));
runs = report.runs([report.runs.n] == 100);
scales = [0 0.5 1 2];
means = zeros(numel(scales),2);
deviations = zeros(size(means));
for row = 1:numel(scales)
    group = runs([runs.uncertainty_scale] == scales(row));
    assert(numel(unique([group.replicate])) == 30 && numel(group) == 30);
    perOperator = reshape([group.realized_cash],3,[]).' / 100;
    % The saved columns are RN, fixed ERS, and ERS adjusted for delivery caps.
    returns = perOperator(:,[3 1]);
    means(row,:) = mean(returns,1);
    deviations(row,:) = std(returns,0,1);
end

fig = figure('Visible','off','Color','white','Position',[100 100 820 445]);
fig.Theme = 'light';
ax = axes(fig);
hold(ax,'on');
x = (1:numel(scales))';
colors = [0.10 0.36 0.61; 0.73 0.31 0.12];
markers = {'o','s'};
offset = [-0.09 0.09];
for strategy = 1:2
    errorbar(ax,x+offset(strategy),means(:,strategy),deviations(:,strategy), ...
        'LineStyle','none','Marker',markers{strategy},'MarkerSize',8, ...
        'Color',colors(strategy,:),'MarkerFaceColor',colors(strategy,:), ...
        'LineWidth',1.8,'CapSize',12);
end
ax.FontSize = 12;
ax.YGrid = 'on';
ax.GridAlpha = 0.15;
ax.XLim = [0.55 4.45];
ax.YLim = [1400 1850];
xticks(ax,x);
xticklabels(ax,{'0% / 0%','±15% / ±4%','±30% / ±8%','±60% / ±16%'});
xlabel(ax,'Maximum forecast deviation (generation / local demand)');
ylabel(ax,'48-hour return per operator ($)','Interpreter','none');
title(ax,'Returns under delivery caps for 100 microgrids');
subtitle(ax,'Points show the mean across 30 paired runs. Whiskers show ±1 standard deviation.');
legend(ax,{'ERS with bid limits','Risk-neutral bidding'}, ...
    'Location','southoutside','Orientation','horizontal','Box','off');
exportgraphics(fig,fullfile(root,'output','microgrid','mg100_return_variability.png'), ...
    'Resolution',180,'BackgroundColor','white');
close(fig);
end
