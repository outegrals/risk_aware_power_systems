function summary = plot_cap_market_comparison(format)
% Compare the two distributed bids and their prices on the plotted 48-hour run.
arguments
    format (1,1) string {mustBeMember(format,["review","manuscript"])} = "review"
end
[checks,series] = test_cap_allocation_consensus();
market = mg100_time_series();
run = find(market.replicate==0);
assert(isscalar(run));
assert(max(abs(series.centralCapped-market.operatorCappedBidERS(:,1))) < 1e-10);
hours = market.hourState;
starts = market.hourStart;
root = fileparts(fileparts(mfilename('fullpath')));
blue = [0.12 0.36 0.58];
green = [0 0.43 0.33];
rust = [0.71 0.29 0.12];
gray = [0.31 0.34 0.38];
% Stagger the hourly review markers where the two trajectories overlap.
a1 = 1:4:numel(starts);
a2 = 3:4:numel(starts);
if format == "manuscript"
    saveBidDetail(root,hours,starts,series);
else
    ax = timePlot();
    central1 = intervalLine(ax,hours,series.centralUncapped,'-',blue);
    central2 = intervalLine(ax,hours,series.centralCapped,'--',green);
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
    exportgraphics(ax.Parent,fullfile(root,'output','microgrid','mg100_revised_algorithm_bid_comparison.png'), ...
        'Resolution',160,'BackgroundColor','white');
    close(ax.Parent);
end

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
ax = timePlot();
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
savePlot(ax,root,format,'mg100_revised_algorithm_settlement_prices.png', ...
    'mg100_cap_settlement_prices.png', ...
    {'Day-ahead ERS (central)','Algorithm 2 (ERS)','Day-ahead RN','Real-time'});

summary.maxUncappedIndividualErrorW = 1e6*checks.maxUncappedLocalBidErrorMW;
summary.maxCappedIndividualErrorMW = checks.deliveryCaps.maxIndividualBidErrorMW;
summary.maxPriceGapRevisedCentral = max(abs(daAlg2-daCentral));
summary.maxPriceGapUncappedCappedERS = max(abs(daAlg1-daAlg2));
summary.ersPremiumOverRiskNeutralRange = [min(daAlg2-daRN),max(daAlg2-daRN)];
k = find(starts==31.5);
summary.hour31_5 = [series.algorithm1(k),series.algorithm2(k),daAlg2(k),daRN(k),rt(k)];
end

function ax = timePlot()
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

function saveBidDetail(root,hours,starts,series)
f = figure('Visible','off','Color','white','Units','inches','Position',[1 1 3.55 3.12]);
f.Theme = 'light';
panels = tiledlayout(f,2,1,'TileSpacing','compact','Padding','compact');
colors = [0.08 0.27 0.48; 0.70 0.24 0.05];
for k = 1:2
    ax = nexttile(panels);
    hold(ax,'on');
    if k == 1
        window = [0 48];
        ticks = 0:12:48;
        sample1 = 1:16:numel(starts);
        sample2 = 3:16:numel(starts);
        highlight = patch(ax,[31 33 33 31],[0.2 0.2 0.9 0.9],[0.90 0.90 0.90]);
        highlight.EdgeColor = 'none';
    else
        window = [31 33];
        ticks = 31:0.5:33;
        sample1 = find(starts>=window(1) & starts<=window(2));
        sample2 = sample1;
    end
    uncapped = stairs(ax,hours,[series.centralUncapped;series.centralUncapped(end)], ...
        '-','Color',colors(1,:),'LineWidth',1.35);
    capped = stairs(ax,hours,[series.centralCapped;series.centralCapped(end)], ...
        '--','Color',colors(2,:),'LineWidth',1.4);
    alg1 = plot(ax,starts(sample1),series.algorithm1(sample1),'o','Color',colors(1,:), ...
        'MarkerFaceColor','white','MarkerSize',3.8,'LineWidth',1.0);
    alg2 = plot(ax,starts(sample2),series.algorithm2(sample2),'s','Color',colors(2,:), ...
        'MarkerFaceColor',colors(2,:),'MarkerSize',3.4,'LineWidth',0.85);
    xlim(ax,window);
    xticks(ax,ticks);
    if k == 1
        ylim(ax,[0.2 0.9]);
        yticks(ax,[0.2 0.5 0.8]);
        key = legend(ax,[uncapped capped alg1 alg2], ...
            {'Central, uncapped','Central, capped','Algorithm 1','Algorithm 2'}, ...
            'NumColumns',2,'Orientation','horizontal','FontSize',8.5,'Box','off');
        key.ItemTokenSize = [19 9];
        key.Layout.Tile = 'north';
    else
        ylim(ax,[0.3 0.9]);
        yticks(ax,[0.3 0.5 0.7 0.9]);
        xlabel(ax,'Elapsed time (h)');
    end
    ax.FontName = 'Helvetica';
    ax.FontSize = 9;
    ax.LineWidth = 0.7;
    ax.Box = 'off';
    ax.YGrid = 'on';
    ax.GridAlpha = 0.14;
    ylabel(ax,'Bid (MW)');
end
exportgraphics(f,fullfile(root,'figures','mg100_cap_bid_comparison.png'), ...
    'Resolution',450,'BackgroundColor','white');
close(f);
end

function savePlot(ax,root,format,reviewFile,manuscriptFile,labels)
f = ax.Parent;
if format == "manuscript"
    f.Units = 'inches';
    f.Position = [1 1 3.5 1.9];
    title(ax,'');
    xlabel(ax,'Elapsed time (h)');
    xticks(ax,0:12:48);
    ax.FontName = 'Helvetica';
    ax.FontSize = 8;
    ax.LineWidth = 0.55;
    for curve = ax.Children.'
        curve.LineWidth = 1;
        if ~strcmp(curve.Marker,'none')
            curve.MarkerSize = 2.8;
            curve.LineWidth = 0.65;
        end
    end
    key = ax.Legend;
    key.String = labels;
    key.Location = 'northoutside';
    key.FontSize = 7.5;
    key.ItemTokenSize = [13 8];
    exportgraphics(f,fullfile(root,'figures',manuscriptFile),'Resolution',400,'BackgroundColor','white');
else
    exportgraphics(f,fullfile(root,'output','microgrid',reviewFile),'Resolution',160,'BackgroundColor','white');
end
close(f);
end
