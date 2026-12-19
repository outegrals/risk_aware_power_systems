function plot_cap_allocation_tests()
% Plot the cap-rule tests from the same 30-run replay used for validation.
[report,data] = test_distributed_cap_allocation();
folder = fullfile(fileparts(fileparts(mfilename('fullpath'))),'output','microgrid');
rust = [0.72 0.27 0.12];
teal = [0.00 0.42 0.32];
blue = [0.15 0.38 0.62];
gray = [0.32 0.35 0.40];

snapshot = data.snapshot;
forecast = snapshot.forecast(:);
[caps,order] = sort(forecast);
rank = (1:numel(caps))';
central = min(caps,rap.level(sum(caps)/2,caps,0));
revisedBid = snapshot.forecastBid(:);
assert(max(abs(revisedBid(order)-central)) < 1e-10);
[f,ax] = plotAxes();
yline(ax,0,'-','Color',[0.55 0.55 0.55],'HandleVisibility','off');
plot(ax,rank,caps,':','Color',gray,'LineWidth',2.2);
plot(ax,rank,snapshot.midpoint(order),'o','Color',rust,'MarkerSize',4.5);
plot(ax,rank,snapshot.forecastBid(order),'-','Color',teal,'LineWidth',2.3);
samples = 1:5:numel(caps);
plot(ax,rank(samples),central(samples),'s','Color',teal,'MarkerFaceColor','white', ...
    'MarkerSize',5,'LineWidth',1.2);
xlim(ax,[0 numel(caps)+1]);
xticks(ax,[1 20 40 60 76 100]);
ylim(ax,[-0.6 2.7]);
xlabel(ax,'Operator rank, from smallest to largest forecast');
ylabel(ax,'Power (MW)');
title(ax,'Day-ahead bids at hour 31.5');
key(ax,{'Forecast cap','Original midpoint rule','Revised rule','Centralized solution'});
savePlot(f,folder,'cap_rule_bids_hour_31_5');

% Close the right edge of the final 15-minute interval.
hours = (0:report.intervalsPerRun)'/4;
counts = [data.example;data.example(end,:)];
assert(all(counts(:,2)==0 & counts(:,3)==0));
[f,ax] = plotAxes();
stairs(ax,hours,counts(:,4),':','Color',blue,'LineWidth',2.1);
stairs(ax,hours,counts(:,1),'-','Color',rust,'LineWidth',1.7);
stairs(ax,hours,counts(:,2),'--','Color',teal,'LineWidth',2.2);
xlim(ax,[0 48]);
xticks(ax,0:6:48);
ylim(ax,[-1.5 max(counts,[],'all')+3]);
xlabel(ax,'Elapsed time (hours)');
ylabel(ax,'Operators outside bid limits');
title(ax,'Bid-limit violations in one 48-hour run');
key(ax,{'Uncapped bids','Original midpoint rule','Revised rule (both cap types)'});
savePlot(f,folder,'cap_rule_violations_48h');

assert(all(sum(data.counts,1)==report.runs*report.intervalsPerRun));
passes = find(any(data.counts,2));
frequency = data.counts(passes,:);
[f,ax] = plotAxes();
bars = bar(ax,passes,frequency,'grouped','EdgeColor','none');
bars(1).FaceColor = blue;
bars(2).FaceColor = teal;
drawnow;
top = max(frequency,[],'all');
for i=1:numel(bars)
    present = frequency(:,i)>0;
    text(ax,bars(i).XEndPoints(present),frequency(present,i)+0.012*top, ...
        compose('%d',frequency(present,i)), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',11);
end
xticks(ax,passes);
ylim(ax,[0 1.14*top]);
ax.YAxis.Exponent = 0;
xlabel(ax,'Share broadcasts to allocate one interval');
ylabel(ax,'Number of intervals');
title(ax,'Cap allocation across 30 runs of 100 operators');
key(ax,{'Forecast caps','Delivery caps'});
savePlot(f,folder,'cap_rule_broadcasts_30_runs');
end

function [f,ax] = plotAxes()
f = figure('Visible','off','Color','white','Position',[100 100 840 420]);
f.Theme = 'light';
ax = axes(f);
hold(ax,'on');
ax.Box = 'off';
ax.YGrid = 'on';
ax.GridAlpha = 0.15;
ax.FontSize = 12;
end

function key(ax,labels)
legend(ax,labels,'Location','southoutside','Orientation','horizontal', ...
    'Box','off','FontSize',11);
end

function savePlot(f,folder,name)
exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',160,'BackgroundColor','white');
close(f);
end
