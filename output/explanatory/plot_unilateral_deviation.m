% Explanatory figures only; does not modify the manuscript.
% All other bids stay at 50 MW. Bid-independent covariance offsets omitted.
outDir = fileparts(mfilename('fullpath'));
blue=[0.16 .38 .68]; orange=[.88 .39 .15]; green=[.10 .50 .30];
f=figure('Theme','light','Color','w','Position',[80 80 1200 470]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; b=bar([50 100;50 50;50 50],'grouped'); b(1).FaceColor=blue;b(2).FaceColor=orange;
xticklabels({'Operator 1','Operator 2','Operator 3'});ylabel('Day-ahead bid (MW)');ylim([0 120]);grid on;
title('Only operator 1 changes its bid');legend('Agreed ERS','Unilateral deviation','Location','northwest');
for k=1:2,text(b(k).XEndPoints,b(k).YEndPoints+3,string(b(k).YData),'HorizontalAlignment','center');end
nexttile; vals=[500 -500 -500 -500];bar(vals,'FaceColor',orange);xticklabels({'Operator 1','Operator 2','Operator 3','Group total'});ylabel('Change in expected profit ($/h)');ylim([-700 750]);grid on;
text(1:4,vals+sign(vals)*60,compose('%+d',vals),'HorizontalAlignment','center');title('One gains; the other two lose');
sgtitle({'Deviation: bids (50, 50, 50) become (100, 50, 50) MW','Day-ahead price falls from $51 to $41/MWh; other bids remain fixed'},'FontWeight','bold');
set(findall(f,'Type','axes'),'Color','w','XColor',[.15 .15 .15],'YColor',[.15 .15 .15]);
set(findall(f,'Type','text'),'Color',[.15 .15 .15]);
set(findall(f,'Type','legend'),'Color','w','TextColor',[.15 .15 .15]);
exportgraphics(f,fullfile(outDir,'unilateral_who_gains.png'),'Resolution',160);
q=linspace(0,120,601); pi1=21*120+.2*q.*(200-q); basePi=4020;
% Expected squared spread's bid-dependent term: [.2*(300-total bids)]^2.
j1=pi1+(5/3)*(.2*(200-q)).^2; baseJ=4020+(5/3)*30^2;
assert(abs((21*120+.2*100*100)-basePi-500)<1e-9);
assert(abs((21*120+.2*100*100+(5/3)*20^2)-baseJ+1000/3)<1e-9);
groupChange=(pi1-basePi)-20*(q-50);
assert(max(abs(groupChange+.2*(q-50).^2))<1e-9);
assert(abs(groupChange(q==100)+500)<1e-9);
f=figure('Theme','light','Color','w','Position',[80 80 1100 620]);
plot(q,pi1-basePi,'Color',orange,'LineWidth',2.8);hold on;plot(q,j1-baseJ,'Color',blue,'LineWidth',2.8);
plot(q,groupChange,'--','Color',green,'LineWidth',2.8);
xline(50,'--','Agreed ERS: 50 MW','LabelVerticalAlignment','bottom');xline(100,'--','Op. 1 profit optimum: 100 MW','LabelVerticalAlignment','bottom');yline(0,':');
plot([50 100],[0 500],'o','Color',orange,'MarkerFaceColor',orange);plot([50 100],[0 -1000/3],'o','Color',blue,'MarkerFaceColor',blue);
plot(100,-500,'o','Color',green,'MarkerFaceColor',green);
text(101,-620,'  -$500/h group','Color',green);
text(101,600,'  +$500/h profit','Color',orange);text(101,-230,'  -$333.33/h J_1','Color',blue);
xlim([0 130]);ylim([-1700 800]);grid on;xlabel('Operator 1 bid \alpha_1 x_1^o (MW); other bids fixed at 50 MW each');ylabel('Change from agreed ERS ($/h)');
legend('Operator 1 profit \Pi_1','Operator 1 original ERS objective J_1','Group total profit \Sigma_i \Pi_i','Location','south');
title({'Why deviation can pay despite the Nash result','50 MW maximizes original J_1 and group profit; 100 MW maximizes operator 1 profit'});
set(findall(f,'Type','axes'),'Color','w','XColor',[.15 .15 .15],'YColor',[.15 .15 .15]);
set(findall(f,'Type','text'),'Color',[.15 .15 .15]);
set(findall(f,'Type','legend'),'Color','w','TextColor',[.15 .15 .15]);
exportgraphics(f,fullfile(outDir,'unilateral_profit_vs_objective.png'),'Resolution',160);
fprintf('Saved two explanatory PNGs. Verified profit change +500 and original objective change -333.333333.\n');
