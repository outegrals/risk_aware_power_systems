function plot_algorithm_bid_convergence()
% Figure 4 experiment: compare each current bid estimate with centralized ERS.
n = 100;
[results,~,history] = validate_operator_disconnection(n);
caseNames = ["Peer ring intact", "Two peer chains", "Utility links only"];
colors = [0.08 0.36 0.57; 0.72 0.32 0.12; 0.16 0.47 0.40];

f = figure('Visible','off','Color','white','Position',[100 100 1080 410]);
f.Theme = 'light';
layout = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
title(layout,'Convergence to the centralized ERS bid','FontSize',17);
subtitle(layout,sprintf(['%d operators  |  Centralized bid: %.2f MW per operator' ...
    '  |  Peer links retained or removed after round 20'],n,history.centralizedBidMW), ...
    'FontSize',11);
ylabel(layout,'Largest absolute bid error across operators (MW)');
xlabel(layout,'Consensus round');

for k = 1:height(results)
    ax = nexttile(layout);
    errorMW = history.maxErrorMW{k};
    rounds = 0:results.Rounds(k);
    semilogy(ax,rounds,errorMW,'Color',colors(k,:),'LineWidth',2.3);
    hold(ax,'on');
    plot(ax,rounds(end),errorMW(end),'o','MarkerSize',6, ...
        'MarkerEdgeColor',colors(k,:),'MarkerFaceColor',colors(k,:));
    xline(ax,20,':','Color',[0.44 0.47 0.50],'LineWidth',1);
    title(ax,caseNames(k),'FontSize',13);
    subtitle(ax,sprintf('%d rounds',results.Rounds(k)),'FontSize',11);
    xlim(ax,[0 300]);
    ylim(ax,[1e-6 1e2]);
    xticks(ax,0:100:300);
    yticks(ax,10.^(-6:2:2));
    ax.FontSize = 11;
    ax.YMinorGrid = 'off';
    ax.YGrid = 'on';
    ax.Box = 'off';
end

root = fileparts(fileparts(mfilename('fullpath')));
output = fullfile(root,'output','microgrid','algorithm_bid_convergence.png');
exportgraphics(f,output,'Resolution',180,'BackgroundColor','white');
close(f);
end
