% Belief-based deterrence: deviator commits; all other operators may respond.
root='/Users/tommyt20/PhD_stuff/risk_aware_power_systems';addpath(fullfile(root,'matlab'));
out=fullfile(root,'output','profit_backup');if ~exist(out,'dir'),mkdir(out);end
R=300;n=3;a=.1;caps=[120 100 80];p=linspace(0,1,1001);base=R/(2*n);
threshold=zeros(1,n);maxGain=zeros(numel(p),n);bestQuantity=maxGain;
for i=1:n
 u=caps(i); x=linspace(0,u,12001);other=caps;other(i)=[];
 t=arrayfun(@(z)rap.level(R-z,other,1),x);
 responseTotal=arrayfun(@(z)sum(min(other,z)),t);
 gainNo=2*a*x.*(R-(n-1)*base-x)-a*R^2/(2*n);
 gainYes=2*a*x.*(R-x-responseTotal)-a*R^2/(2*n);
 for k=1:numel(p)
  [maxGain(k,i),index]=max((1-p(k))*gainNo+p(k)*gainYes);bestQuantity(k,i)=x(index);
 end
 threshold(i)=interp1(maxGain(:,i),p,0);
end
assert(max(abs(threshold-[.875 .75 .5625]))<2e-5);
% Verify all-response continuation is a Nash equilibrium for the followers.
for i=1:n
 other=caps;other(i)=[];
 for x=linspace(0,caps(i),51)
  t=rap.level(R-x,other,1);b=min(other,t);
  br=min(other,max(0,(R-x-sum(b)+b)/2));assert(max(abs(br-b))<1e-9);
 end
end
writetable(table(p',maxGain(:,1),maxGain(:,2),maxGain(:,3),bestQuantity(:,1),bestQuantity(:,2),bestQuantity(:,3),...
'VariableNames',{'ResponseProbability','MaxDeviationGain1','MaxDeviationGain2','MaxDeviationGain3','BestDeviationBid1','BestDeviationBid2','BestDeviationBid3'}),fullfile(out,'deterrence_sweep.csv'));
f=figure('Theme','light','Color','w','Position',[40 40 1200 550]);tiledlayout(1,2,'TileSpacing','compact');
nexttile;plot(p,maxGain,'LineWidth',2);hold on;yline(0,':');grid on;xlabel('Probability all other operators respond');ylabel('Best deviation gain over ERS ($/h)');legend('Operator 1: cap 120','Operator 2: cap 100','Operator 3: cap 80','Location','northeast','AutoUpdate','off');title('Every feasible deviation is checked');
for i=1:n,xline(threshold(i),'--',sprintf('%.2f%%',threshold(i)*100),'LabelVerticalAlignment','bottom');end
nexttile;plot(p,bestQuantity,'LineWidth',2);grid on;xlabel('Probability all other operators respond');ylabel('Profit-maximizing deviation bid (MW)');title('The deviator adapts its bid to the expected response');
sgtitle('Conditional deterrence with forecast caps; others respond after the deviator commits');
set(findall(f,'Type','axes'),'Color','w','XColor',[.15 .15 .15],'YColor',[.15 .15 .15]);set(findall(f,'Type','text'),'Color',[.15 .15 .15]);set(findall(f,'Type','legend'),'Color','w','TextColor',[.15 .15 .15]);
exportgraphics(f,fullfile(out,'deterrence_thresholds.png'),'Resolution',180);
disp(table((1:3)',caps',threshold','VariableNames',{'Operator','Cap','CriticalProbability'}));disp('Follower best-response residual checks passed. Negative gains mean keeping ERS is preferable.');
