function results = validate_utility_packet_loss()
% Independent per-recipient losses, parallel links, reliable acknowledged retries.
rng(20261215,'twister');
n=100; episodes=200; losses=[0 .1 .2 .4];
id=(0:n-1)'; forecast=80+.4*mod(id,100); target=mean(forecast);
results=zeros(numel(losses),4);
for j=1:numel(losses)
    slots=zeros(episodes,1);
    for run=1:episodes
        public=forecast+10*sin(id+1); hidden=2*forecast-public;
        count=1; reference=1/(n+1); rounds=0; err=1;
        base=norm([public;hidden]-target);
        while err>1e-6 && rounds<1000
            [received,up]=deliver(public,losses(j));
            [broadcast,down]=deliver(repmat(mean(received),n,1),losses(j));
            slots(run)=slots(run)+up+down;
            old=public;
            public=old+.25*(broadcast-old+hidden-old);
            hidden=hidden+.25*(old-hidden);
            count=count+.25*(reference-count);
            err=max(norm([public;hidden]-target)/base,abs(count-reference)/(1-reference));
            rounds=rounds+1;
        end
        assert(rounds==136 && err<=1e-6);
        bids=public./(2*forecast);
        if j==1 && run==1, expected=[public;hidden;bids]; end
        assert(isequal([public;hidden;bids],expected));
    end
    results(j,:)=[losses(j) rounds mean(slots) median(slots)];
end
disp(array2table(results,'VariableNames',{'Loss','Rounds','Mean_ms','Median_ms'}));
end

function [received,slots]=deliver(values,loss)
% Keep each successful packet and retry only missing recipients.
received=zeros(size(values)); pending=(1:numel(values))'; slots=0;
while ~isempty(pending)
    ok=rand(size(pending))>=loss;
    received(pending(ok))=values(pending(ok));
    pending=pending(~ok); slots=slots+1;
end
end
