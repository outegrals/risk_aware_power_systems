function report=test_counterplay_integration()
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'matlab'));
mu=[120;100;80];nHat=3*ones(3,1);R=300*ones(3,1);
e=struct('operator',1,'quantity',100,'verified',true,'observedAt',1,'revisionDeadline',2,'responders',[false;true;true]);
cases={struct(),e,e,e,e,e};
cases{3}.responders=[false;true;false];cases{4}.verified=false;
cases{5}.observedAt=2;cases{6}.quantity=50;
expected={[50;50;50],[100;200/3;200/3],[100;75;50],[50;50;50],[100;50;50],[50;50;50]};
statuses={'adherence','counterplay_executed','counterplay_executed','unverified_no_action','deadline_closed','observed_adherence'};
for k=1:numel(cases)
 o=rap.counterplay_stage(nHat,R,mu,mu,cases{k});
 assert(max(abs(o.executedQuantity-expected{k}))<1e-7);assert(strcmp(o.status,statuses{k}));
end
% No response opportunity; capped predicted deviation; invalid data guards.
e.responders=false(3,1);o=rap.counterplay_stage(nHat,R,mu,mu,e);assert(strcmp(o.status,'no_responders'));
o=rap.counterplay_stage(nHat,R,mu,mu);assert(max(abs(o.predictedQuantityRowsObservers(1,:)-[100 100 80]))<1e-7);
e.quantity=121;mustFail(@()rap.counterplay_stage(nHat,R,mu,mu,e),'rap:eventQuantity');
mustFail(@()rap.counterplay_stage([3;3;3.01],R,mu,mu),'rap:consensusNotReady');
mustFail(@()rap.counterplay_stage(nHat,R,mu,[120;100;30]),'rap:baselineInfeasible');
e.quantity=100;e.responders=[true;false;false];mustFail(@()rap.counterplay_stage(nHat,R,mu,mu,e),'rap:lockedBid');
% Integrated runs invoke the existing algorithm's actual consensus loop.
integrated=cell(3,1);
for k=1:3
 cfg=struct('stageOnly',true,'plotFigures',false,'saveFigures',false,'event',cases{k});
 assignin('base','prediction_config',cfg);
 evalin('base',sprintf('evalc(''run(''''%s'''')'');',fullfile(root,'distributed_risk_aware_nash.m')));
 integrated{k}=evalin('base','counterplay_result');
 assert(max(abs(integrated{k}.executedQuantity-expected{k}))<1e-7);
end
% Larger networks: execute ordinary complete-graph consensus before the stage.
% This is a functional scaling check, not privacy or network timing validation.
sizes=[10 50 200];times=zeros(size(sizes));
for k=1:numel(sizes)
 n=sizes(k);forecast=100*ones(n,1);m=n+1;
 W=eye(m)-.5/m*(m*eye(m)-ones(m));xi=[zeros(n,1);1];psi=[forecast;0];
 for it=1:100,xi=W*xi;psi=W*psi;end
 count=1./xi(1:n)-1;total=psi(1:n)./xi(1:n);
 e=struct('operator',1,'quantity',90,'verified',true,'observedAt',1,'revisionDeadline',2,'responders',[false;true(n-1,1)]);
 tic;o=rap.counterplay_stage(count,total,forecast,forecast,e);times(k)=toc;
 assert(o.followerBestResponseResidual<1e-7);assert(all(o.executedQuantity>=0 & o.executedQuantity<=forecast));
 assert(abs(o.executedQuantity(1)-90)<1e-10);
end
report=struct('status','passed','directScenarios',7,'invalidInputChecks',4, ...
 'integratedConsensusRuns',3,'sizes',sizes,'stageSeconds',times, ...
 'adherence',integrated{1},'twoResponders',integrated{2},'oneResponder',integrated{3});
out=fullfile(root,'output','profit_backup');if ~exist(out,'dir'),mkdir(out);end
fid=fopen(fullfile(out,'integration_test_results.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
disp('PASS: scenario/guard checks, 3 existing-algorithm consensus runs, and sizes 10/50/200.');
disp(table(sizes',times','VariableNames',{'Operators','CounterplayStageSeconds'}));
end
function mustFail(fun,id)
try,fun();catch err,assert(strcmp(err.identifier,id),err.message);return;end
error('Expected error %s',id);
end
