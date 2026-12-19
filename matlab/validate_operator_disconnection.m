function [results,traces,bidHistory] = validate_operator_disconnection(n)
% Connected ring for 20 updates; all utility links stay active thereafter.
if nargin==0, n=100; end
assert(n>=4 && mod(n,2)==0);
id = (1:n)';
forecast = 80 + 0.4*(id-1);
target = mean(forecast);
gain = 1/8; % Maximum initial peer degree is two; same gain in every case.
reference = 1/(n+1);
names = ["Ring retained"; "Two paths"; "All peers isolated"];
results = table(names,zeros(3,1),zeros(3,1),zeros(3,1),zeros(3,1), ...
    'VariableNames',{'Case','PeerComponents','Rounds','MaxBidErrorMW','RuntimeSeconds'});
traces=cell(1,3);
if nargout >= 3
    bidHistory.centralizedBidMW = target/2;
    bidHistory.maxErrorMW = cell(1,3);
end
for scenario = 1:3
    scenarioTimer = tic;
    left = id; right = circshift(id,-1);
    public = forecast + 10*sin(id);
    hidden = 2*forecast-public;
    count = 1;
    initialError = norm([public;hidden]-target);
    spread=zeros(2001,1);
    spread(1)=(max(public)-min(public))/2;
    if nargout >= 3
        maxBidError = zeros(size(spread));
        maxBidError(1) = max(abs(public/2 - bidHistory.centralizedBidMW));
    end
    for round = 1:2000
        if round==21
            active = true(n,1);
            if scenario==2, active([n/2 n])=false; end
            if scenario==3, active(:)=false; end
            left=left(active); right=right(active);
        end
        graphNow = sparse([left;right],[right;left],ones(2*numel(left),1),n,n);
        old = public;
        peerFlow = graphNow*old-full(sum(graphNow,2)).*old;
        public = old+gain*(peerFlow+mean(old)-old+hidden-old);
        hidden = hidden+gain*(old-hidden);
        spread(round+1)=(max(public)-min(public))/2;
        if nargout >= 3
            maxBidError(round+1) = max(abs(public/2 - bidHistory.centralizedBidMW));
        end
        count = count+gain*(reference-count);
        err = max(norm([public;hidden]-target)/initialError,abs(count-reference)/(1-reference));
        if err<=1e-6, break; end
    end
    traces{scenario}=spread(1:round+1);
    bidError=max(abs(public/2-target/2));
    results.RuntimeSeconds(scenario)=toc(scenarioTimer);
    if nargout >= 3
        bidHistory.maxErrorMW{scenario} = maxBidError(1:round+1);
        assert(maxBidError(round+1) == bidError);
    end
    components=max(conncomp(graph(graphNow)));
    assert(round>20 && err<=1e-6 && bidError<1e-4);
    assert(abs(sum(public+hidden)-2*sum(forecast))<1e-7);
    results{scenario,2:4}=[components round bidError];
end
assert(isequal(results.PeerComponents,[1;2;n]));
disp(results)
end
