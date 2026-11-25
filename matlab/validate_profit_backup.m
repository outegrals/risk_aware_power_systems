% Standalone forecast and contingency-bid analysis; no manuscript edits.
% All best responses maximize expected monetary profit (beta=0).
backupRoot='/Users/tommyt20/PhD_stuff/risk_aware_power_systems';
backupOut=fullfile(backupRoot,'output','profit_backup');if ~exist(backupOut,'dir'),mkdir(backupOut);end
mu=[120 100 80]; caps=mu; totalForecast=sum(mu); a2=.1; meanRT=21;
ers=ones(1,3)*totalForecast/6;
% Conditional prediction: each possible deviator faces unchanged ERS bids.
predicted=min(caps,max(0,(totalForecast-(sum(ers)-ers))/2));
% Row i = responding operator; column j = predicted deviator. Diagonal unused.
backup=nan(3);
for i=1:3
 for j=1:3
  if i~=j
   assumed=ers;assumed(j)=predicted(j);
   backup(i,j)=min(caps(i),max(0,(totalForecast-sum(assumed)+assumed(i))/2));
  end
 end
end
addpath(fullfile(backupRoot,'matlab'));
plan=rap.profit_backup(totalForecast,3,caps);
assert(max(abs(plan.predictedDeviationQuantity-predicted))<1e-10);
assert(max(abs(plan.backupRowsRespondersColumnsDeviators-backup),[],'all','omitnan')<1e-10);
names=["Agreed ERS";"Op1 deviates";"Only op2 responds";"Both respond independently";"Backups account for each other";"All profit-maximize"];
bids=[ers;100 50 50;100 backup(2,1) 50;100 backup(2,1) backup(3,1);100 200/3 200/3;75 75 75];
profit=meanRT*mu+2*a2*bids.*(totalForecast-sum(bids,2));
priceDA=meanRT+2*a2*(totalForecast-sum(bids,2));
residual=zeros(size(bids));
for k=1:size(bids,1)
 residual(k,:)=min(caps,max(0,(totalForecast-sum(bids(k,:))+bids(k,:))/2))-bids(k,:);
end
assert(max(abs(backup(:,1)-[nan;75;75]),[],'omitnan')<1e-10);
assert(max(abs(residual(5,2:3)))<1e-10);
assert(max(abs(residual(6,:)))<1e-10);
% Validate unconstrained/capped best responses over diverse inputs.
rng(24);
for k=1:300
 R=10+1000*rand; u=R*rand; others=1.5*R*rand;
 best=min(u,max(0,(R-others)/2)); candidates=linspace(0,u,1001);
 f=@(z) 2*a2*z.*(R-others-z);
 assert(f(best)>=max(f(candidates))-1e-8);
end
T=table(names,bids(:,1),bids(:,2),bids(:,3),priceDA,profit(:,1),profit(:,2),profit(:,3),sum(profit,2),...
 'VariableNames',{'Scenario','Bid1','Bid2','Bid3','DayAheadPrice','Profit1','Profit2','Profit3','GroupProfit'});
writetable(T,fullfile(backupOut,'backup_scenarios.csv'));
fid=fopen(fullfile(backupOut,'backup_results.json'),'w');fprintf(fid,'%s',jsonencode(struct('predictedDeviatorBids',predicted,'backupRowsRespondersColumnsDeviators',backup,'scenarioBids',bids,'profits',profit,'profitBestResponseResidual',residual)));fclose(fid);
f=figure('Theme','light','Color','w','Position',[50 50 1400 700]);tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
nexttile;bar(bids,'grouped');xticklabels(names);ylabel('Bid quantity (MW)');legend('Operator 1','Operator 2','Operator 3','Location','eastoutside');grid on;title('Backup bids depend on which other bids are held fixed');
nexttile;bar(profit-profit(1,:),'grouped');xticklabels(names);ylabel('Profit change from ERS ($/h)');legend('Operator 1','Operator 2','Operator 3','Location','eastoutside');grid on;title('Profit-maximizing responses do not preserve the ERS group outcome');
set(findall(f,'Type','axes'),'Color','w','XColor',[.15 .15 .15],'YColor',[.15 .15 .15]);set(findall(f,'Type','text'),'Color',[.15 .15 .15]);set(findall(f,'Type','legend'),'Color','w','TextColor',[.15 .15 .15]);
exportgraphics(f,fullfile(backupOut,'backup_comparison.png'),'Resolution',180);
disp(T);disp('Backup matrix (rows: responder; columns: predicted deviator):');disp(backup);
disp('Passed 300 capped best-response checks.');
