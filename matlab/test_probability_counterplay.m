function report=test_probability_counterplay()
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'matlab'));
mu=[120;100;80];counts=3*ones(3,1);totals=300*ones(3,1);
s=struct('operator',1,'beliefProbability',.8,'actualProbability',.8,'uniformDraw',.1);
o=rap.probability_counterplay(counts,totals,mu,mu,.1,s);
assert(o.probabilityDecision.deviates && o.probabilityDecision.responseOccurred);
assert(max(abs(o.executedQuantity-[120;60;60]))<1e-7);
assert(abs(o.probabilityDecision.bestDeviationExpectedGain-36)<1e-7);
assert(abs(o.probabilityDecision.realizedGain+60)<1e-7);
s.uniformDraw=.95;o=rap.probability_counterplay(counts,totals,mu,mu,.1,s);
assert(max(abs(o.executedQuantity-[120;50;50]))<1e-7);assert(abs(o.probabilityDecision.realizedGain-420)<1e-7);
s.beliefProbability=.9;o=rap.probability_counterplay(counts,totals,mu,mu,.1,s);
assert(~o.probabilityDecision.deviates && max(abs(o.executedQuantity-50))<1e-7);
s.beliefProbability=.875;o=rap.probability_counterplay(counts,totals,mu,mu,.1,s);assert(~o.probabilityDecision.deviates);
s.beliefProbability=.5;o=rap.probability_counterplay(counts,totals,mu,mu,.1,s);assert(abs(o.probabilityDecision.bestDeviationQuantity-112.5)<1e-7);
for p=[0 1]
 s.beliefProbability=.8;s.actualProbability=p;s.uniformDraw=0;
 o=rap.probability_counterplay(counts,totals,mu,mu,.1,s);assert(o.probabilityDecision.responseOccurred==logical(p));
end
% Compare exact piecewise optimization to a separate dense quantity sweep.
rng(25);worst=0;
for trial=1:30
 n=randi([2 8]);R=100*n;u=50+150*rand(n,1);i=randi(n);p=rand;
 s=struct('operator',i,'beliefProbability',p,'actualProbability',.7,'uniformDraw',.3);
 o=rap.probability_counterplay(n*ones(n,1),R*ones(n,1),100*ones(n,1),u,.1,s);
 grid=linspace(0,u(i),2001);uc=u;uc(i)=[];
 G=zeros(size(grid));
 for k=1:numel(grid)
  b=grid(k);if b>=R,t=0;else,t=rap.level(R-b,uc',1);end
  G(k)=.2*b*((1-p)*(R-(n-1)*50-b)+p*(R-b-sum(min(uc,t))))-.1*R^2/(2*n);
 end
 gap=o.probabilityDecision.bestDeviationExpectedGain-max(G);assert(gap>=-1e-7);worst=max(worst,gap);
end
% Existing root algorithm: belief selects bid before sampled event execution.
for belief=[.8 .9]
 cfg=struct('stageOnly',true,'plotFigures',false,'saveFigures',false, ...
  'probability',struct('operator',1,'beliefProbability',belief,'actualProbability',.8,'uniformDraw',.1));
 assignin('base','prediction_config',cfg);
 evalin('base',sprintf('evalc(''run(''''%s'''')'');',fullfile(root,'distributed_risk_aware_nash.m')));
 runResult=evalin('base','counterplay_result');
 if belief==.8,expected=[120;60;60];else,expected=[50;50;50];end
 assert(max(abs(runResult.executedQuantity-expected))<1e-7);
end
% Monte Carlo: realized profit averaging, with actual probability != belief allowed.
stream=RandStream('mt19937ar','Seed',24);draws=rand(stream,20000,1);
s=struct('operator',1,'beliefProbability',.8,'actualProbability',.8,'uniformDraw',.1);
o=rap.probability_counterplay(counts,totals,mu,mu,.1,s);d=o.probabilityDecision;
gains=d.noResponseGain*ones(size(draws));gains(draws<.8)=d.responseGain;
meanGain=mean(gains);se=std(gains)/sqrt(numel(gains));assert(abs(meanGain-36)<5*se);
report=struct('status','passed','randomOptimizationCases',30,'integratedRuns',2, ...
 'denseGridMaxGap',worst,'monteCarloEpisodes',numel(gains),'meanGain',meanGain,'standardError',se,'theoreticalGain',36);
fid=fopen(fullfile(root,'output','profit_backup','probability_test_results.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
disp(report);
end
