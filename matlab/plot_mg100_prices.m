function metrics = plot_mg100_prices()
% Price statistics for the same paired 100-operator trajectories as Table IV.
root = fileparts(fileparts(mfilename('fullpath')));
fixtures = jsondecode(fileread(fullfile(root,'matlab','fixtures','microgrid_inputs.json')));
fixtures = fixtures([fixtures.n] == 100);
saved = jsondecode(fileread(fullfile(root,'extended_validation','results','full','dynamic_microgrids.json')));
scales = [0; 0.5; 1; 2];
stats = zeros(numel(scales),3);
assert(isequal(sort([fixtures.rep]),0:29));

for level = 1:numel(scales)
    realTime = zeros(192,numel(fixtures));
    spreads = zeros(192,numel(fixtures),2);
    for run = 1:numel(fixtures)
        fixture = fixtures(run);
        [rt,da,cash] = replay(fixture,scales(level));
        record = saved.runs([saved.runs.n] == 100 & ...
            [saved.runs.uncertainty_scale] == scales(level) & ...
            [saved.runs.replicate] == fixture.rep);
        assert(isscalar(record) && max(abs(cash - reshape(record.realized_cash([3,1]),1,2))) < 1e-6, ...
            'Replayed ERS or RN settlements differ from the saved trajectory.');
        realTime(:,run) = rt;
        spreads(:,run,:) = reshape(da - rt,192,1,2);
    end
    % Population moments over the 5,760 equally weighted realized intervals.
    stats(level,1) = var(realTime(:),1);
    stats(level,2:3) = mean(reshape(spreads.^2,[],2),1);
end
metrics = array2table([30*scales,8*scales,stats], 'VariableNames', ...
    {'GenerationBound_pct','DemandBound_pct','RTVariance','ERSSpreadMS','RNSpreadMS'});

fig = figure('Visible','off','Color','white','Position',[100 100 1150 465]);
fig.Theme = 'light';
tiles = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
title(tiles,'Settlement prices for 100 microgrid operators','FontSize',18);
subtitle(tiles,'30 paired runs per setting  |  192 quarter-hour intervals per run','FontSize',12);
ax1 = nexttile(tiles);
shared = bar(ax1,1:4,metrics.RTVariance,0.55,'FaceColor',[0.32 0.41 0.47],'EdgeColor','none');
title(ax1,'Real-time price variance');
subtitle(ax1,'Shared by both strategies and pooled across runs and time','FontSize',10);
ax2 = nexttile(tiles);
bars = bar(ax2,1:4,stats(:,2:3),'grouped','EdgeColor','none');
bars(1).FaceColor = [0.10 0.36 0.61];
bars(2).FaceColor = [0.73 0.31 0.12];
title(ax2,'Mean squared day-ahead–real-time price spread');
legend(ax2,bars,{'ERS','RN'},'Location','northwest','Box','off');
labels = ["0 / 0","±15 / ±4","±30 / ±8","±60 / ±16"];
for ax = [ax1,ax2]
    ax.XTick = 1:4;
    ax.XTickLabel = labels;
    xlabel(ax,'Generation / local-demand forecast-error bounds (%)');
    ylabel(ax,'($/MWh)^2');
    ax.FontSize = 11;
    ax.YGrid = 'on';
    ax.Box = 'off';
    ax.Color = 'white';
end
ylim(ax1,[0 1.18*max(metrics.RTVariance)]);
ylim(ax2,[0 1.3*max(stats(:,2:3),[],'all')]);
for b = [shared bars(:).']
    text(b.Parent,b.XEndPoints,b.YEndPoints,compose('%.2f',b.YData), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',10);
end
exportgraphics(fig,fullfile(root,'output','microgrid','mg100_price_comparison.png'), ...
    'Resolution',160,'BackgroundColor','white');
close(fig);
end

function [rt,da,cash] = replay(fixture,scale)
assets = rap.assets(fixture);
energy = 0.5*assets.capacity;
a2 = 5/fixture.n;
externalShock = [-1,0,1];
rt = zeros(192,1);
da = zeros(192,2);
cash = zeros(1,2);
for step = 1:192
    state = rap.physics(assets,energy,step-1,scale);
    [meanExport,cap,~,loadForecast] = rap.inputs(state,a2);
    bids = rap.strategies(meanExport,cap);
    scheduled = sum(bids([3,1],:),2).';  % ERS with delivery caps, then RN.
    draw = double(fixture.draws_zero_based(step,:)) + 1;
    netExport = sum(rap.draw(state,'export',draw) - rap.draw(state,'import',draw));
    externalLoad = state.external_cond_mean(draw(1)) + ...
        0.02*scale*state.external_base*externalShock(draw(end));
    rt(step) = 20 + 2*a2*(externalLoad-netExport);
    da(step,:) = 20 + 2*a2*(loadForecast-scheduled);
    throughput = sum(rap.draw(state,'charge',draw) + rap.draw(state,'discharge',draw));
    cash = cash + 0.25*(da(step,:).*scheduled + rt(step)*(netExport-scheduled) - 5*throughput);
    energy = rap.draw(state,'next_energy',draw);
end
end
