% Fixed original ERS coefficients; only operator 1 varies its bid.
outDir='/Users/tommyt20/PhD_stuff/risk_aware_power_systems/output/explanatory';
q=linspace(0,120,601);
dProfit=[500-.2*(q-100).^2;-10*(q-50);-10*(q-50)];
dSpread=(5/3)*(.04*(200-q).^2-900);
dObjective=dProfit+dSpread;
assert(max(abs(dObjective(1,:)+(2/15)*(q-50).^2))<1e-9);
assert(max(abs(dObjective(:,q==100)-[-1000/3;-4000/3;-4000/3]))<1e-9);
f=figure('Theme','light','Color','w','Position',[40 40 1500 620]);
tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
for i=1:3
 nexttile;
 a=plot(q,dProfit(i,:),'Color',[.88 .39 .15],'LineWidth',2.3);hold on;
 b=plot(q,dSpread,'--','Color',[.50 .27 .65],'LineWidth',2.3);
 c=plot(q,dObjective(i,:),'Color',[.14 .37 .66],'LineWidth',2.8);
 xline(50,':','ERS','LabelVerticalAlignment','top');xline(100,':','Deviation','LabelVerticalAlignment','top');yline(0,':');
 xlabel('Operator 1 bid \alpha_1 x_1^o (MW)');ylabel('Change from ERS ($/h)');grid on;ylim([-1900 2100]);xlim([0 120]);
 title(sprintf('Operator %d',i));
 legend([a b c],{'Profit change','Price-spread contribution change','Their sum: original objective change'},'Location','southoutside','FontSize',10);
end
sgtitle({'What makes the objective differ from profit?  J_i = profit + (5/3) E[price spread squared]', 'All original beta coefficients remain -5/3; operators 2 and 3 keep bids at 50 MW'},'FontSize',15);
set(findall(f,'Type','axes'),'Color','w','XColor',[.15 .15 .15],'YColor',[.15 .15 .15]);
set(findall(f,'Type','text'),'Color',[.15 .15 .15]);
set(findall(f,'Type','legend'),'Color','w','TextColor',[.15 .15 .15]);
exportgraphics(f,fullfile(outDir,'all_operator_components.png'),'Resolution',180);
f=figure('Theme','light','Color','w','Position',[40 40 1500 510]);tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
for i=1:3
 nexttile; vals=[dProfit(i,q==100), dSpread(q==100), dObjective(i,q==100)];
 b=bar(vals,'FaceColor','flat');b.CData=[.88 .39 .15;.50 .27 .65;.14 .37 .66];
 xticklabels({'Profit','Spread term','Sum = objective'});ylabel('Change from ERS ($/h)');ylim([-1700 900]);grid on;
 text(1:3,vals+sign(vals)*90,compose('%+.2f',vals),'HorizontalAlignment','center','FontWeight','bold');
 title(sprintf('Operator %d: %.0f %+.2f = %+.2f',i,vals));
end
sgtitle({'Operator 1 switches from 50 to 100 MW; the other bids stay at 50 MW','The price-spread contribution drops by $833.33/h for EVERY operator'},'FontSize',15);
set(findall(f,'Type','axes'),'Color','w','XColor',[.15 .15 .15],'YColor',[.15 .15 .15]);set(findall(f,'Type','text'),'Color',[.15 .15 .15]);
exportgraphics(f,fullfile(outDir,'all_operator_change_breakdown.png'),'Resolution',180);
fprintf('Verified changes: profit [500,-500,-500], spread term -833.333 each, objectives [-333.333,-1333.333,-1333.333].\n');
