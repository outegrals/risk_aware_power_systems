function export_mg100_column_figure(ax,curves,names,path)
% Single-column figures for the 48-hour bidding example.
ax.FontName = 'Helvetica';
ax.FontSize = 8;
ax.LineWidth = 0.55;
ax.Box = 'off';
ax.XLim = [0 48];
ax.XTick = 0:12:48;
ax.YGrid = 'on';
ax.GridAlpha = 0.13;
xlabel(ax,'Elapsed time (h)');
key = legend(ax,curves,names,'Location','northoutside', ...
    'Orientation','horizontal','FontSize',7.5,'Box','off');
key.ItemTokenSize = [13 8];
exportgraphics(ax.Parent,path,'Resolution',400,'BackgroundColor','white');
end
