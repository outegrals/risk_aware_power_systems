function report=test_state_decomposition()
root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'matlab'));
% Same six-node graph, initial values, gain and perturbation as supplied sim.py.
m=6;edges=[1 2;2 3;3 4;4 5;5 6;6 1;2 5];A=zeros(m);
for k=1:size(edges,1),i=edges(k,1);j=edges(k,2);A(i,j)=1;A(j,i)=1;end
x=[3;-1;4;1;-5;9];eps=.2;K=500;
r=rap.state_decomposition_consensus(x,A,eps,K,4);
assert(r.simulationAverageError<1e-9&&r.massResidual<1e-9);
% Independent literal edge-sum recursion, corresponding to Python sd_dt.
p=r.transmittedInitial;h=2*x-p;ref=p;
for k=1:K
 if k==1,W=r.firstWeights;b=r.firstInternal;else,W=A;b=r.internal;end
 pn=p;hn=h;
 for i=1:m
  flow=0;for j=1:m,flow=flow+W(i,j)*(p(j)-p(i));end
  pn(i)=p(i)+eps*(flow+b(i)*(h(i)-p(i)));
  hn(i)=h(i)+eps*b(i)*(p(i)-h(i));
 end
 p=pn;h=hn;ref(:,k+1)=p; %#ok<AGROW>
end
parity=max(abs(ref-r.transmittedHistory),[],'all');assert(parity<1e-10);
% Construct two different private inputs with identical transmitted trajectories.
i=1;j=6;delta=2.5;xh=x;xh(i)=xh(i)+delta;xh(j)=xh(j)-delta;
h0=2*x-r.transmittedInitial;hh0=2*xh-r.transmittedInitial;bh=r.firstInternal;
for k=[i j]
 bh(k)=(r.hiddenHistory(k,2)-hh0(k))/(eps*(r.transmittedInitial(k)-hh0(k)));
end
ah=r.firstWeights;
ah(i,j)=ah(i,j)+(r.firstInternal(i)*(h0(i)-r.transmittedInitial(i))-bh(i)*(hh0(i)-r.transmittedInitial(i)))/(r.transmittedInitial(j)-r.transmittedInitial(i));ah(j,i)=ah(i,j);
opts=struct('firstWeights',ah,'firstInternal',bh,'internal',r.internal,'transmittedInitial',r.transmittedInitial);
rh=rap.state_decomposition_consensus(xh,A,eps,K,4,opts);
privacyError=max(abs(r.transmittedHistory-rh.transmittedHistory),[],'all');assert(privacyError<1e-9);
% Negative control: if all incident weights and messages are observed, reconstruct.
flow=zeros(m,1);
for k=1:K
 if k==1,W=r.firstWeights;else,W=A;end
 p=r.transmittedHistory(:,k);flow=flow+eps*(W*p-sum(W,2).*p);
end
reconstructed=mean(x)-flow/2;reconstructionError=max(abs(reconstructed-x));assert(reconstructionError<1e-9);
% Root algorithm now uses this kernel; prior integration tests must still pass.
integration=test_counterplay_integration();probability=test_probability_counterplay();
out=fullfile(root,'output','privacy_state_decomposition');if ~exist(out,'dir'),mkdir(out);end
f=figure('Theme','light','Color','w','Position',[50 50 1100 450]);tiledlayout(1,2,'TileSpacing','compact');
nexttile;plot(0:K,r.transmittedHistory','LineWidth',1.2);yline(mean(x),'k--');xlim([0 150]);grid on;xlabel('Round');ylabel('Transmitted state');title('Convergence to the exact input average');
nexttile;plot(0:40,r.transmittedHistory(1,1:41),'o-');hold on;plot(0:40,rh.transmittedHistory(1,1:41),'x--');grid on;xlabel('Round');ylabel('Operator 1 transmitted state');legend('Input 3','Input 5.5','Location','best');title('Different private inputs, identical transmitted states');
set(findall(f,'Type','axes'),'Color','w','XColor',[.15 .15 .15],'YColor',[.15 .15 .15]);set(findall(f,'Type','text'),'Color',[.15 .15 .15]);set(findall(f,'Type','legend'),'Color','w','TextColor',[.15 .15 .15]);
exportgraphics(f,fullfile(out,'state_decomposition_checks.png'),'Resolution',180);
report=struct('status','passed','averageError',r.simulationAverageError,'massResidual',r.massResidual, ...
 'scalarReferenceError',parity,'indistinguishableTrajectoryError',privacyError, ...
 'allNeighborsObservedReconstructionError',reconstructionError, ...
 'counterplayTests',integration.status,'probabilityTests',probability.status);
fid=fopen(fullfile(out,'test_results.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);disp(report);
end
