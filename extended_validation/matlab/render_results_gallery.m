function render_results_gallery(out)
% Figure-first summaries from completed validation runs.
d=jsondecode(fileread(fullfile(out,'dynamic_microgrids.json')));
s=d.summary; sizes=unique([s.n]); colors=lines(3);
f=figure('Visible','off','Color','w','Position',[100 100 1350 440]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
for j=1:numel(sizes)
 a=s([s.n]==sizes(j)); [sc,ix]=sort([a.scale]); a=a(ix);
 cash=reshape([a.cash_per_operator],3,[])'; nexttile; hold on
 for k=1:3,plot(sc,cash(:,k),'-o','LineWidth',1.8,'Color',colors(k,:));end
 title(sprintf('%d operators',sizes(j)));xlabel('Forecast-error amplitude relative to baseline');xticks([0 .5 1 2]);xticklabels({'None','0.5x','1x','2x'});ylabel('Mean cash per operator ($ / 48 h)');grid on
end
legend({'RN with caps','Fixed ERS with caps','Retuned ERS with bid limits'},'Location','best');
sgtitle('48-hour simulations with 15-minute updates; 30 repetitions per setting','Color','k');
savepng(f,out,'large_system_cash');
f=figure('Visible','off','Color','w','Position',[100 100 1450 540]);tiledlayout(1,2,'Padding','compact');
nexttile;hold on
for j=1:numel(sizes)
 a=s([s.n]==sizes(j));[sc,ix]=sort([a.scale]);a=a(ix);cash=reshape([a.cash_per_operator],3,[])';v=cash(:,3)-cash(:,1);ci=reshape([a.paired_95pct_t_interval],2,[])';
 errorbar(sc,v,v-ci(:,1),ci(:,2)-v,'-o','LineWidth',1.5,'DisplayName',sprintf('n = %d',sizes(j)));
end
xlabel('Forecast-error amplitude relative to baseline');xticks([0 .5 1 2]);xticklabels({'None','0.5x','1x','2x'});ylabel({'Retuned ERS with bid limits minus RN','($ / operator / 48 h)'});title('Mean gain and paired 95% intervals');legend('Location','best');grid on
nexttile;hold on
for j=1:numel(sizes)
 a=s([s.n]==sizes(j));[sc,ix]=sort([a.scale]);a=a(ix);v=reshape([a.shortfall_kWh_per_operator],3,[])';
 plot(sc,v(:,2),'--s','Color',colors(j,:),'LineWidth',1.5,'DisplayName',sprintf('Fixed ERS, n = %d',sizes(j)));
 plot(sc,v(:,3),'-o','Color',colors(j,:),'LineWidth',1.5,'DisplayName',sprintf('Retuned ERS, n = %d',sizes(j)));
end
xlabel('Forecast-error amplitude relative to baseline');xticks([0 .5 1 2]);xticklabels({'None','0.5x','1x','2x'});ylabel('Shortfall (kWh / operator / 48 h)');title({'Fixed ERS vs. retuned ERS with bid limits','Lower shortfall is better'});legend('Location','best');grid on
sgtitle('Uncertainty sensitivity across system sizes','Color','k');savepng(f,out,'uncertainty_sensitivity');
b=jsondecode(fileread(fullfile(out,'dispatch_feasibility.json')));a=b.bounded_baseline;
f=figure('Visible','off','Color','w','Position',[100 100 1450 540]);tiledlayout(1,2,'Padding','compact');
nexttile;hold on;sc=[a.scale];lo=[a.min_pg];hi=[a.max_pg];
fill([sc fliplr(sc)],[lo fliplr(hi)],[.75 .85 1],'EdgeColor','none');plot(sc,lo,'b-o',sc,hi,'b-o');yline(0,'r--');yline(500,'r--');ylim([-25 525]);grid on
xlabel('Forecast-error amplitude relative to baseline');xticks([0 .5 1 2]);xticklabels({'None','0.5x','1x','2x'});ylabel('Conventional generation (MW)');title('Bounded baseline: full support vs. 0–500 MW limits');
nexttile;hold on
for j=1:numel(sizes)
 a=d.runs([d.runs.n]==sizes(j));ranges=reshape([a.soc_range],2,[])';low=min(ranges(:,1));high=max(ranges(:,2));
 plot([sizes(j) sizes(j)],[low high],'-o','LineWidth',3,'Color',colors(j,:));
end
yline(.1,'r--');yline(.9,'r--');ylim([0 1]);xticks(sizes);grid on
xlabel('Operators');ylabel('Battery state of charge');title('Observed ranges across all dynamic trajectories');
sgtitle('Physical feasibility within the simulated model','Color','k');savepng(f,out,'physical_feasibility');
end
function savepng(f,out,name)
set(findall(f,'Type','axes'),'Color','w','XColor','k','YColor','k','FontSize',11);
set(findall(f,'Type','text'),'Color','k');
set(findall(f,'Type','legend'),'Color','w','TextColor','k');
sg=findall(f,'Type','subplottext');if ~isempty(sg),set(sg,'Color','k');end
exportgraphics(f,fullfile(out,[name '.png']),'Resolution',180);close(f);
end
