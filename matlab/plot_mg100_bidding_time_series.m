function plot_mg100_bidding_time_series(s)
% Plot both the uncapped Algorithm 1 benchmark and the storage study with caps.
if nargin == 0
    s = mg100_time_series();
end
root = fileparts(fileparts(mfilename('fullpath')));
out = fullfile(root,'output','microgrid');
blue = [0.10 0.36 0.61];
orange = [0.73 0.31 0.12];
gray = [0.23 0.27 0.31];

% Each row runs Algorithm 1 independently for one delivery interval. Columns
% are operators. The two cyclic shifts implement the undirected peer ring.
forecast = s.operatorForecastMW;
n = size(forecast,2);
assert(n == 100 && size(forecast,1) == 192 && all(forecast > 0,'all'));
epsilon = 1/8;
stream = RandStream('mt19937ar','Seed',865);
public = rand(stream,size(forecast));
private = 2*forecast-public;
count = 1;
target = mean(forecast,2);
initialNorm = vecnorm([public-target, private-target],2,2);
for round = 1:283
    old = public;
    peerFlow = circshift(old,1,2) + circshift(old,-1,2) - 2*old;
    public = old + epsilon*(peerFlow + mean(old,2)-old + private-old);
    private = private + epsilon*(old-private);
    count = count + epsilon*(1/(n+1)-count);
end
assert(all(vecnorm([public-target, private-target],2,2) <= 1e-6*initialNorm));
assert(abs(count-1/(n+1)) <= 1e-6*(1-1/(n+1)));
nEstimate = 1/count-1;
shareEstimate = forecast./(nEstimate*public);
bidEstimate = forecast./(2*nEstimate*shareEstimate);
central = target/2;
cappedBid = s.operatorCappedBidERS(:,1);
assert(max(abs(mean(s.operatorCappedBidERS,2)-s.bidERS(:,s.replicate==0))) < 1e-12);
maxBidError = max(abs(bidEstimate-central),[],2);
maxRelativeErrorPct = 100*maxBidError./abs(central);
fprintf('Centralized bids %.4f to %.4f MW; worst error %.6f W (max relative %.9f%%).\n', ...
    min(central),max(central),1e6*max(maxBidError),max(maxRelativeErrorPct));

fig = figure('Visible','off','Color','white','Units','inches','Position',[1 1 3.5 1.72]);
fig.Theme = 'light';
ax = axes(fig);
hold(ax,'on');
bidLine = stairs(ax,s.hourState,[central;central(end)],'-','Color',gray,'LineWidth',1.0);
cappedLine = stairs(ax,s.hourState,[cappedBid;cappedBid(end)],'--','Color',orange,'LineWidth',1.1);
markers = 1:4:numel(central);
bidPoints = plot(ax,s.hourStart(markers),bidEstimate(markers,1),'o','Color',blue, ...
    'MarkerFaceColor','white','MarkerSize',2.8,'LineWidth',0.65);
ylabel(ax,'Bid (MW)');
bidFile = fullfile(root,'figures','mg100_algorithm_tracking.png');
export_mg100_column_figure(ax,[bidLine cappedLine bidPoints], ...
    {'Uncapped','Delivery-capped','Algorithm 1'},bidFile);
copyfile(bidFile,fullfile(out,'mg100_algorithm_over_time.png'));
close(fig);

fig = figure('Visible','off','Color','white','Position',[80 80 900 410]);
fig.Theme = 'light';
ax = axes(fig);
intervalStairs(ax,s.hourState,maxRelativeErrorPct,'-','Color',blue,'LineWidth',1.7);
ylabel(ax,'Largest relative bid error (%)');
xlabel(ax,'Elapsed time (hours)');
title(ax,'Relative bid error over 48 hours');
subtitle(ax,'Largest error among 100 operators, relative to the centralized bid for each interval');
ylim(ax,[0 1.15*max(maxRelativeErrorPct)]);
ax.YAxis.Exponent = 0;
ytickformat(ax,'%.6f');
formatTimeAxis(ax);
exportgraphics(fig,fullfile(out,'mg100_algorithm_relative_error_over_time.png'),'Resolution',170,'BackgroundColor','white');
close(fig);

rep = find(s.replicate == 0);
assert(isscalar(rep));
fig = figure('Visible','off','Color','white','Position',[80 80 980 570]);
fig.Theme = 'light';
tiles = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
title(tiles,'Microgrid storage and day-ahead commitments','FontSize',17);
subtitle(tiles,'Mean across 100 operators in one 48-hour run  |  Generation ±30%, local demand ±8%');
ax = nexttile(tiles);
plot(ax,s.hourState,s.storagePct(:,rep),'Color',[0.12 0.43 0.36],'LineWidth',2);
ylabel(ax,'Stored energy (% capacity)');
ylim(ax,[0 100]);
yline(ax,90,':','90% limit','Color',gray);
yline(ax,10,':','10% limit','Color',gray);
formatTimeAxis(ax);
ax = nexttile(tiles);
hold(ax,'on');
intervalStairs(ax,s.hourState,s.exportRealizedMW(:,rep),'-','Color',[0.60 0.65 0.68],'LineWidth',1.2);
intervalStairs(ax,s.hourState,s.bidRN(:,rep),'-','Color',orange,'LineWidth',1.5);
intervalStairs(ax,s.hourState,s.exportCapMW(:,rep),':','Color',gray,'LineWidth',1.6);
intervalStairs(ax,s.hourState,s.bidERS(:,rep),'-','Color',blue,'LineWidth',2);
ylabel(ax,'Power per operator (MW)');
xlabel(ax,'Elapsed time (hours)');
legend(ax,{'Actual export','RN bid','Bid cap','ERS bid'}, ...
    'Location','southoutside','Orientation','horizontal','Box','off');
formatTimeAxis(ax);
exportgraphics(fig,fullfile(out,'mg100_storage_bids_over_time.png'),'Resolution',170,'BackgroundColor','white');
close(fig);
end

function intervalStairs(ax,edges,data,varargin)
stairs(ax,edges,[data;data(end)],varargin{:});
end

function formatTimeAxis(ax)
ax.XLim = [0 48];
ax.XTick = 0:6:48;
ax.YGrid = 'on';
ax.Box = 'off';
ax.FontSize = 11;
end
