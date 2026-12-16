function report=validate_state_communication(out,mode)
% Execute the manuscript star update from the same saved initial state at each gain.
if nargin<2, mode='full'; end
folder=fileparts(mfilename('fullpath'));
initial=readmatrix(fullfile(folder,'fixtures','star100_initial.csv'));
n=size(initial,1)-1;
target=mean(initial(:,1));
assert(n==100 && max(abs(initial(:,2)+initial(:,3)-2*initial(:,1)))<1e-10);
tol=1e-6;
denominators=[808 404 202 101];
records=struct([]);
for denominator=denominators
    gain=1/denominator;
    shared=initial(:,2);
    hidden=initial(:,3);
    initialError=norm([shared;hidden]-target);
    relativeError=1;
    rounds=0;
    while relativeError>tol && rounds<50000
        old=shared;
        edgeDifference=old(end)-old(1:n);
        flow=[edgeDifference;-sum(edgeDifference)];
        shared=old+gain*(flow+hidden-old);
        hidden=hidden+gain*(old-hidden);
        rounds=rounds+1;
        relativeError=norm([shared;hidden]-target)/initialError;
    end
    assert(relativeError<=tol && abs(sum(shared+hidden)-2*sum(initial(:,1)))<1e-7);
    records=rap.append(records,struct('denominator',denominator,'rounds',rounds,'relative_error',relativeError));
end
assert(records(3).rounds==7109 && records(4).rounds==3552);
report=struct('status','passed','mode',mode,'operators',n,'tolerance',tol,'records',records);
rap.save_report(out,'state_communication',report);
f=figure('Visible','off','Color','w');
bar([records.rounds]); xticks(1:4); xticklabels({'1/808','1/404','1/202','1/101'});
xlabel('Consensus step size'); ylabel('Rounds to relative error 10^{-6}'); grid on
exportgraphics(f,fullfile(out,'state_communication.png'),'Resolution',180);close(f);
end
