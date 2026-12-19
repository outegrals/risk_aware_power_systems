function [result,series] = test_cap_allocation_consensus()
% Run Algorithm 1, then allocate the utility's estimated group target.
% Each row is one independent 15-minute interval in the plotted trajectory.
% The optional series gives operator 1's bids and the group totals in MW.
folder = fileparts(mfilename('fullpath'));
fixtures = jsondecode(fileread(fullfile(folder,'fixtures','microgrid_inputs.json')));
n = 100;
fixture = fixtures([fixtures.n] == n & [fixtures.rep] == 0);
assets = rap.assets(fixture);
energy = 0.5*assets.capacity;
steps = size(fixture.draws_zero_based,1);
assert(steps == 192);
forecast = zeros(steps,n);
deliveryCap = zeros(steps,n);
loadForecast = zeros(steps,1);
for step = 1:steps
    state = rap.physics(assets,energy,step-1,1);
    [forecast(step,:),deliveryCap(step,:),~,loadForecast(step)] = rap.inputs(state,5/n);
    draw = double(fixture.draws_zero_based(step,:)) + 1;
    energy = rap.draw(state,'next_energy',draw);
end

% Synchronous utility star plus the two operator-ring neighbors of each node.
% Initialization, seed and ordering match plot_mg100_bidding_time_series.
rounds = 283;
gain = 1/8;
stream = RandStream('mt19937ar','Seed',865);
public = rand(stream,size(forecast));
hidden = 2*forecast - public;
countReference = 1/(n+1);
count = 1;
meanForecast = mean(forecast,2);
initialError = vecnorm([public-meanForecast, hidden-meanForecast],2,2);
for k = 1:rounds
    old = public;
    peerFlow = circshift(old,1,2) + circshift(old,-1,2) - 2*old;
    public = old + gain*(peerFlow + mean(old,2)-old + hidden-old);
    hidden = hidden + gain*(old-hidden);
    count = count + gain*(countReference-count);
end
assert(all(vecnorm([public-meanForecast, hidden-meanForecast],2,2) <= 1e-6*initialError));
assert(abs(count-countReference) <= 1e-6*(1-countReference));

% The utility knows n and collects the final public messages after round 283.
% The cap-stage sum/count reports and common share broadcasts are reliable.
estimatedTarget = n*mean(public,2)/2;
exactTarget = sum(forecast,2)/2;
result.rounds = rounds;
result.intervals = steps;
result.maxUtilityTargetErrorMW = max(abs(estimatedTarget-exactTarget));
result.maxUncappedLocalBidErrorMW = max(abs(public/2-exactTarget/n),[],'all');
assert(result.maxUtilityTargetErrorMW < 1e-9);
result.forecastCaps = compareAllocation(estimatedTarget,exactTarget,forecast);
[result.deliveryCaps,series] = compareAllocation(estimatedTarget,exactTarget,deliveryCap);
series.centralUncapped = exactTarget/n;
% The uncapped ERS bid MW at each operator is half its final public state.
series.algorithm1 = public(:,1)/2;
series.totalAlgorithm1 = sum(public/2,2);
series.loadForecastMW = loadForecast;
end

function [result,series] = compareAllocation(estimatedTarget,exactTarget,caps)
steps = numel(estimatedTarget);
passes = zeros(steps,1);
bidError = zeros(steps,1);
targetError = zeros(steps,1);
capViolation = zeros(steps,1);
series.centralCapped = zeros(steps,1);
series.algorithm2 = zeros(steps,1);
series.totalCentralCapped = zeros(steps,1);
series.totalAlgorithm2 = zeros(steps,1);
for step = 1:steps
    localCaps = caps(step,:);
    [bid,passes(step)] = rap.distributed_cap_allocation(estimatedTarget(step),localCaps);
    feasibleTarget = min(exactTarget(step),sum(localCaps));
    benchmark = min(localCaps,rap.level(feasibleTarget,localCaps,0));
    series.centralCapped(step) = benchmark(1);
    series.algorithm2(step) = bid(1);
    series.totalCentralCapped(step) = sum(benchmark);
    series.totalAlgorithm2(step) = sum(bid);
    bidError(step) = max(abs(bid-benchmark));
    targetError(step) = abs(sum(bid)-feasibleTarget);
    capViolation(step) = max([0, -bid, bid-localCaps]);
end
result.maxIndividualBidErrorMW = max(bidError);
result.maxAggregateTargetErrorMW = max(targetError);
result.maxCapViolationMW = max(capViolation);
result.shareBroadcastRange = [min(passes),max(passes)];
assert(all([max(bidError), max(targetError), max(capViolation)] < 1e-9));
end
