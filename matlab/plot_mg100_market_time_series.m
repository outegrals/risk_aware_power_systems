function plot_mg100_market_time_series(s)
% Draw market outcomes from the paired replay returned by mg100_time_series.
root = fileparts(fileparts(mfilename('fullpath')));
out = fullfile(root,'output','microgrid');
ers = [0.10 0.36 0.61];
rn = [0.73 0.31 0.12];
shared = [0.28 0.33 0.38];

fig = figure('Visible','off','Color','white','Position',[100 100 900 445]);
fig.Theme = 'light';
ax = axes(fig);
hold(ax,'on');
time = s.hourState;
cash = {s.cashERS,s.cashRN};
colors = {ers,rn};
for strategy = 1:2
    avg = mean(cash{strategy},2);
    sd = std(cash{strategy},0,2);
    fill(ax,[time;flipud(time)],[avg-sd;flipud(avg+sd)],colors{strategy}, ...
        'FaceAlpha',0.16,'EdgeColor','none','HandleVisibility','off');
end
hERS = plot(ax,time,mean(s.cashERS,2),'Color',ers,'LineWidth',2.3);
hRN = plot(ax,time,mean(s.cashRN,2),'--','Color',rn,'LineWidth',2.3);
title(ax,'Cumulative return for 100 microgrid operators');
subtitle(ax,{'Generation and demand forecast-error bounds of ±30% and ±8%', ...
    'Lines show means across 30 paired runs. Shading shows ±1 sample standard deviation.'});
ylabel(ax,'Cumulative return per operator ($)','Interpreter','none');
legend(ax,[hERS hRN],{'ERS','Risk-neutral bidding'},'Location','northwest','Box','off');
finishFigure(fig,ax,fullfile(out,'mg100_cash_over_time.png'));

fig = figure('Visible','off','Color','white','Units','inches','Position',[1 1 3.5 1.72]);
fig.Theme = 'light';
ax = axes(fig);
hold(ax,'on');
run = find(s.replicate == 0);
assert(isscalar(run),'Price series requires replicate zero.');
prices = [s.priceDAERS(:,run),s.priceDARN(:,run),s.priceRT(:,run)];
% Each price applies from the beginning to the end of its delivery interval.
prices(end+1,:) = prices(end,:);
time = [s.hourStart; s.hourEnd(end)];
hRT = stairs(ax,time,prices(:,3),':','Color',shared,'LineWidth',1.0);
hERS = stairs(ax,time,prices(:,1),'-','Color',ers,'LineWidth',1.0);
hRN = stairs(ax,time,prices(:,2),'--','Color',rn,'LineWidth',1.0);
ylabel(ax,'Price ($/MWh)','Interpreter','none');
priceFile = fullfile(root,'figures','mg100_settlement_prices.png');
export_mg100_column_figure(ax,[hERS hRN hRT],{'Day-ahead ERS','Day-ahead RN','Real-time'},priceFile);
copyfile(priceFile,fullfile(out,'mg100_prices_over_time.png'));
close(fig);
end

function finishFigure(fig,ax,path)
ax.FontSize = 12;
ax.XLim = [0 48];
xticks(ax,0:6:48);
xlabel(ax,'Elapsed time (hours)');
ax.YGrid = 'on';
ax.GridAlpha = 0.16;
ax.Box = 'off';
exportgraphics(fig,path,'Resolution',175,'BackgroundColor','white');
close(fig);
end
