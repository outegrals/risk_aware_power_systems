function summary = plot_cap_market_comparison()
% Compare the two distributed bids and their prices on the plotted 48-hour run.
[checks,series] = test_cap_allocation_consensus();
market = mg100_time_series();
run = find(market.replicate==0);
assert(isscalar(run));
assert(max(abs(series.centralCapped-market.operatorCappedBidERS(:,1))) < 1e-10);
hours = market.hourState;
starts = market.hourStart;
folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'output','microgrid');
blue = [0.12 0.36 0.58];
green = [0 0.43 0.33];
rust = [0.71 0.29 0.12];
gray = [0.31 0.34 0.38];

[f,ax] = timePlot();
central1 = intervalLine(ax,hours,series.centralUncapped,'-',blue);
central2 = intervalLine(ax,hours,series.centralCapped,'--',green);
% Stagger the hourly markers so that both are visible when the traces meet.
a1 = 1:4:numel(starts);
a2 = 3:4:numel(starts);
alg1 = plot(ax,starts(a1),series.algorithm1(a1),'o','MarkerEdgeColor',blue, ...
    'MarkerFaceColor','white','MarkerSize',4.7,'LineWidth',1.1);
alg2 = plot(ax,starts(a2),series.algorithm2(a2),'s','MarkerEdgeColor',green, ...
    'MarkerFaceColor','white','MarkerSize',4.7,'LineWidth',1.1);
ylabel(ax,'Day-ahead bid (MW)');
title(ax,'Operator 1 bids over 48 hours');
legend(ax,[central1 alg1 central2 alg2], ...
    {'Centralized, uncapped','Algorithm 1, uncapped', ...
    'Centralized, delivery-capped','Algorithm 2, delivery-capped'}, ...
    'NumColumns',2,'Location','southoutside','Box','off','FontSize',11);
savePlot(f,folder,'mg100_revised_algorithm_bid_comparison.png');

% Clear the market from the bids actually produced by each algorithm.
n = size(market.operatorForecastMW,2);
priceSlope = 2*(5/n);
dayAhead = @(scheduledMW) 20 + priceSlope*(series.loadForecastMW-scheduledMW);
daCentral = dayAhead(series.totalCentralCapped);
daAlg1 = dayAhead(series.totalAlgorithm1);
daAlg2 = dayAhead(series.totalAlgorithm2);
assert(max(abs(daCentral-market.priceDAERS(:,run))) < 1e-10);
assert(max(abs(daAlg2-daCentral)) < 1e-10);
daRN = market.priceDARN(:,run);
rt = market.priceRT(:,run);
[f,ax] = timePlot();
realtime = intervalLine(ax,hours,rt,':',gray);
rn = intervalLine(ax,hours,daRN,'--',rust);
central = intervalLine(ax,hours,daCentral,'-',green);
distributed = plot(ax,starts(a2),daAlg2(a2),'s','MarkerEdgeColor',green, ...
    'MarkerFaceColor','white','MarkerSize',4.7,'LineWidth',1.1);
ylabel(ax,'Price ($/MWh)','Interpreter','none');
title(ax,'Settlement prices for the 100-operator market');
legend(ax,[central distributed rn realtime], ...
    {'Day-ahead ERS, centralized','Day-ahead ERS, Algorithm 2', ...
    'Day-ahead risk-neutral','Real-time, both strategies'}, ...
    'NumColumns',2,'Location','southoutside','Box','off','FontSize',11);
savePlot(f,folder,'mg100_revised_algorithm_settlement_prices.png');

summary.maxUncappedIndividualErrorW = 1e6*checks.maxUncappedLocalBidErrorMW;
summary.maxCappedIndividualErrorMW = checks.deliveryCaps.maxIndividualBidErrorMW;
summary.maxPriceGapRevisedCentral = max(abs(daAlg2-daCentral));
summary.maxPriceGapUncappedCappedERS = max(abs(daAlg1-daAlg2));
summary.ersPremiumOverRiskNeutralRange = [min(daAlg2-daRN),max(daAlg2-daRN)];
k = find(starts==31.5);
summary.hour31_5 = [series.algorithm1(k),series.algorithm2(k),daAlg2(k),daRN(k),rt(k)];
end

function [f,ax] = timePlot()
f = figure('Visible','off','Color','white','Position',[100 100 900 420]);
f.Theme = 'light';
ax = axes(f);
hold(ax,'on');
ax.Box = 'off';
ax.YGrid = 'on';
ax.GridAlpha = 0.16;
ax.FontSize = 12;
xlim(ax,[0 48]);
xticks(ax,0:6:48);
xlabel(ax,'Elapsed time (hours)');
end

function h = intervalLine(ax,hours,values,style,color)
h = stairs(ax,hours,[values;values(end)],style,'Color',color,'LineWidth',1.9);
end

function savePlot(f,folder,filename)
exportgraphics(f,fullfile(folder,filename),'Resolution',160,'BackgroundColor','white');
close(f);
end
