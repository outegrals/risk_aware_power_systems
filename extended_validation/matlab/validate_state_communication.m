function report=validate_state_communication(out,mode)
% Actual state updates; synthetic reliable-retry link timings, not hardware.
if nargin<2,mode='full';end
sizes=[3 10 50 100 200];if strcmp(mode,'smoke'),sizes=[3 10];end
rng(20261129,'twister');tol=1e-6;records=struct([]);lossRecords=struct([]);
for n=sizes
 m=n+1;A=sparse([1:n repmat(m,1,n)],[repmat(m,1,n) 1:n],1,m,m);degree=full(sum(A,2));eps=1/(2*m);
 initial=[80+40*rand(n,1);0];shared=initial+20*(rand(m,1)-.5);shared(end)=0;hidden=2*initial-shared;
 xi=[zeros(n,1);1];y0=[shared;hidden];target=mean(initial);base=norm(y0-target);W=speye(m)-eps*(spdiags(degree,0,m,m)-A);
 for variant=1:2
  p=shared;h=hidden;z=xi;k=0;err=1;trace=[0 1];t=tic;
  while err>tol && k<50000
   old=p;
   if k==0 && variant==2
    edge=-3+6*rand(n,1);F=sparse([1:n repmat(m,1,n)],[repmat(m,1,n) 1:n],[edge;edge],m,m);b=-3+6*rand(m,1);bFirst=b;
    flow=F*p-full(sum(F,2)).*p;
   else,b=ones(m,1);flow=A*p-degree.*p;end
   p=p+eps*(flow+b.*(h-p));h=h+eps*b.*(old-h);z=W*z;k=k+1;
   err=norm([p;h]-target)/base;
   if mod(k,25)==0 || err<=tol,trace(end+1,:)=[k err];end %#ok<AGROW>
  end
  elapsed=toc(t);assert(err<=tol);
  assert(abs(sum(p+h)-sum(y0))<1e-7);
  bid=1./(2*(1./z(1:n)-1).*(initial(1:n).*z(1:n)./p(1:n)));
  exact=sum(initial)./(2*n*initial(1:n));
  % Measure actual update-loop runtime separately (five complete replays).
  times=zeros(5,1);
  for trial=1:5
   pp=shared;hh=hidden;zz=xi;t=tic;
   for step=1:k
    old=pp;
    if step==1 && variant==2,flow=F*pp-full(sum(F,2)).*pp;bb=bFirst;else,flow=A*pp-degree.*pp;bb=ones(m,1);end
    pp=pp+eps*(flow+bb.*(hh-pp));hh=hh+eps*bb.*(old-hh);zz=W*zz;
   end
   times(trial)=toc(t);
   assert(max(abs([pp;hh;zz]-[p;h;z]))<1e-10);
  end
  records=rap.append(records,struct('n',n,'variant',variant,'rounds',k,'relative_error',err,'alpha_error',max(abs(bid-exact)), 'loop_median_seconds',median(times),'trace',trace,'measured_run_seconds',elapsed));
  for loss=[0 .1 .2 .4]
   % Parallel links: a round waits for every directed packet to succeed.
   % Inverse CDF of max of 2n independent geometric retry counts.
   if loss==0,slots=k*ones(200,1);else
    u=rand(k,200);waits=ceil(log(-expm1(log(u)/(2*n)))/log(loss));slots=sum(waits,1)';
   end
   lossRecords=rap.append(lossRecords,struct('n',n,'variant',variant,'loss',loss,'parallel_mean_seconds',mean(slots)*.001,'parallel_p95_seconds',prctile(slots,95)*.001,'one_peer_expected_seconds',2*n*k/(1-loss)*.001,'expected_attempts',2*n*k/(1-loss)));
  end
 end
end
% Packet-by-packet buffering test: all directed messages arrive before update.
n=10;m=n+1;eps=1/(2*m);A=sparse([1:n repmat(m,1,n)],[repmat(m,1,n) 1:n],1,m,m);degree=full(sum(A,2));[src,dst]=find(A);x=[100*ones(n,1);0];p=x+rand(m,1);h=2*x-p;plain=p;plainH=h;attempts=0;slots=0;
for k=1:120
 pending=true(numel(src),1);received=zeros(numel(src),1);
 while any(pending)
  active=find(pending);attempts=attempts+numel(active);slots=slots+1;ok=active(rand(numel(active),1)>=.2);received(ok)=p(src(ok));pending(ok)=false;
 end
 old=p;p=p+eps*(accumarray(dst,received,[m 1])-degree.*p+h-p);h=h+eps*(old-h);
 old=plain;plain=plain+eps*(A*plain-degree.*plain+plainH-plain);plainH=plainH+eps*(old-plainH);
end
replay=max(abs([p;h]-[plain;plainH]));assert(replay<1e-10);
report=struct('status','passed','relative_tolerance',tol,'records',records,'loss_records',lossRecords,'replay_error',replay,'replay_attempts',attempts,'replay_slots',slots,'scope','Star; 1 ms attempt/ack slots; independent loss; buffered reliable retries; synchronous barriers; initial private-weight exchange excluded; host loop runtime separate from modeled network latency. Variant 1 manuscript constant weights, variant 2 supplied-code private first-round weights.');
rap.save_report(out,'state_communication',report);
f=figure('Visible','off','Color','w','Position',[50 50 1250 850]);tiledlayout(2,2,'Padding','compact');
nexttile;hold on
for v=1:2,r=records([records.variant]==v);plot([r.n],[r.rounds],'-o','LineWidth',1.5);end
xlabel('Operators');ylabel('Executed consensus rounds');title('Relative state error <= 10^{-6}');legend('Manuscript update','Private first-round weights','Location','best');grid on
nexttile;hold on
for loss=[0 .1 .2 .4],r=lossRecords([lossRecords.variant]==1 & [lossRecords.loss]==loss);plot([r.n],[r.parallel_mean_seconds],'-o','LineWidth',1.5,'DisplayName',sprintf('%d%% loss',round(100*loss)));end
xlabel('Operators');ylabel('Modeled mean completion time (s)');title('Parallel links; reliable retries; 1 ms slots');legend('Location','best');grid on
nexttile;hold on
for v=1:2,r=records([records.variant]==v);plot([r.n],1000*[r.loop_median_seconds],'-o','LineWidth',1.5);end
xlabel('Operators');ylabel('Measured loop runtime (ms)');title('One MATLAB host; median of 5 runs');grid on
nexttile;hold on
for loss=[0 .1 .2 .4],r=lossRecords([lossRecords.variant]==1 & [lossRecords.loss]==loss);plot([r.n],[r.one_peer_expected_seconds]/60,'-o','LineWidth',1.5,'DisplayName',sprintf('%d%% loss',round(100*loss)));end
xlabel('Operators');ylabel('Expected completion time (minutes)');title('Serial directed packets; 1 ms slots');legend('Location','best');grid on
set(findall(f,'Type','axes'),'Color','w','XColor','k','YColor','k');set(findall(f,'Type','text'),'Color','k');set(findall(f,'Type','legend'),'Color','w','TextColor','k');exportgraphics(f,fullfile(out,'state_communication.png'),'Resolution',180);close(f);
end
