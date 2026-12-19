function report = test_cap_allocation_limits()
% Check individual bids, feasible group totals, and finite termination.
% Columns are nominal half-forecast target, local caps, and expected bids.
cases = {
    0, [1 2 3], [0 0 0]
    5, [0 0], [0 0]
    2, 5, 2
    5, 2, 2
    6, [4; 4; 4], [2; 2; 2]
    6, [1 3 4], [1 2.5 2.5]
    6, [1 2.5 2.5], [1 2.5 2.5]
    6, [2 2 9], [2 2 2]
    9, [0; 1; 2], [0; 1; 2]
    16, [1 4.5 5.125 12], [1 4.5 5.125 5.375]
};
worst = zeros(1,3);
for k = 1:size(cases,1)
    worst = max(worst,checkAllocation(cases{k,:}));
end

% The reference bisects the feasible common bid level. It does not repeat
% the distributed algorithm's decisions about which operators leave a pass.
stream = RandStream('mt19937ar','Seed',3241);
sizes = [1 2 3 10 100 1000];
drawsPerSize = 20;
for n = sizes
    for draw = 1:drawsPerSize
        caps = round(80*rand(stream,n,1))/8;
        caps(rand(stream,n,1)<0.15) = 0;
        halfForecast = 1.25*rand(stream)*sum(caps);
        if mod(draw,2)==0
            caps = caps.';
        end
        target = min(halfForecast,sum(caps));
        if target == sum(caps)
            expected = caps;
        else
            low = 0;
            high = max(caps);
            for step = 1:64
                level = (low+high)/2;
                if sum(min(caps,level)) < target
                    low = level;
                else
                    high = level;
                end
            end
            expected = min(caps,(low+high)/2);
        end
        worst = max(worst,checkAllocation(halfForecast,caps,expected));
    end
end
report = struct('handCalculatedCases',size(cases,1), ...
    'randomCases',numel(sizes)*drawsPerSize,'largestOperatorCount',max(sizes), ...
    'maximumBidErrorMW',worst(1),'maximumTotalErrorMW',worst(2), ...
    'maximumPasses',worst(3));
end

function metrics = checkAllocation(halfForecast,caps,expected)
[bid,passes] = rap.distributed_cap_allocation(halfForecast,caps);
assert(isvector(bid) && numel(bid)==numel(caps) && all(isfinite(bid)));
bid = bid(:);
caps = caps(:);
target = min(halfForecast,sum(caps));
bidError = max(abs(bid-expected(:)));
totalError = abs(sum(bid)-target);
localTolerance = 1e-11 * max(1,max(expected));
assert(all(bid>=-localTolerance & bid<=caps+localTolerance), ...
    'An operator bid outside its feasible range.');
assert(bidError<=localTolerance && totalError<=1e-11*max(1,target), ...
    'Per-operator allocation or feasible total disagrees with the reference.');
assert(isscalar(passes) && passes==fix(passes) && passes>=0 && passes<=numel(caps), ...
    'The allocation must terminate in at most one share pass per operator.');
metrics = [bidError totalError passes];
end
