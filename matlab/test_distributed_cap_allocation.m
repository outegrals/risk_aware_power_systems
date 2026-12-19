function [results,data] = test_distributed_cap_allocation()
% Replay the 100-operator study with exact, synchronous allocation messages.
% data.counts(p,:) counts intervals requiring p share broadcasts under
% forecast and delivery caps. data.example holds the four violation counts
% per interval of replicate 0: midpoint, revised forecast, revised delivery,
% and uncapped over forecast. data.snapshot is in the original operator order.
root = fileparts(mfilename('fullpath'));
fixtures = jsondecode(fileread(fullfile(root,'fixtures','microgrid_inputs.json')));
n = 100;
steps = 192;
fixtures = fixtures([fixtures.n] == n);
assert(isequal(sort([fixtures.rep]),0:29));
stats = struct('allocationCount',0,'maxBidErrorMW',0,'maxTargetErrorMW',0, ...
    'maxLimitViolationMW',0,'minPasses',inf,'maxPasses',0);
results = struct('operators',n,'runs',numel(fixtures),'intervalsPerRun',steps, ...
    'forecastCaps',stats,'deliveryCaps',stats);
results.rep0MidpointIntervalsWithNegativeBids = 0;
data.counts = zeros(n,2);
data.example = zeros(steps,4);
tol = 1e-10;

for run = 1:numel(fixtures)
    fixture = fixtures(run);
    assert(size(fixture.draws_zero_based,1) == steps);
    assets = rap.assets(fixture);
    energy = 0.5*assets.capacity;
    for k = 1:steps
        state = rap.physics(assets,energy,k-1,1);
        [forecast,cap] = rap.inputs(state,5/n);
        halfForecast = sum(forecast)/2;
        [results.forecastCaps,forecastBid,forecastPasses] = checkAllocation( ...
            results.forecastCaps,halfForecast,forecast);
        [results.deliveryCaps,deliveryBid,deliveryPasses] = checkAllocation( ...
            results.deliveryCaps,halfForecast,cap);
        data.counts(forecastPasses,1) = data.counts(forecastPasses,1)+1;
        data.counts(deliveryPasses,2) = data.counts(deliveryPasses,2)+1;

        if fixture.rep == 0
            uncapped = halfForecast/n;
            midpoint = repmat(uncapped,size(forecast));
            fixed = false(size(forecast));
            if min(forecast) < uncapped
                fixed = forecast < (min(forecast)+max(forecast))/2;
                midpoint(fixed) = forecast(fixed);
                midpoint(~fixed) = (halfForecast-sum(forecast(fixed)))/nnz(~fixed);
            end
            assert(abs(sum(midpoint)-halfForecast) < tol);
            negative = midpoint < -tol;
            data.example(k,:) = [nnz(negative | midpoint > forecast+tol), ...
                nnz(forecastBid < -tol | forecastBid > forecast+tol), ...
                nnz(deliveryBid < -tol | deliveryBid > cap+tol), ...
                nnz(uncapped > forecast+tol)];
            results.rep0MidpointIntervalsWithNegativeBids = ...
                results.rep0MidpointIntervalsWithNegativeBids+any(negative);
            if k == 127
                data.snapshot = struct('forecast',forecast,'cap',cap, ...
                    'midpoint',midpoint,'forecastBid',forecastBid,'deliveryBid',deliveryBid);
                results.hour31_5 = struct('halfForecastMW',halfForecast, ...
                    'midpointOperatorsFixed',nnz(fixed), ...
                    'midpointNegativeOperators',nnz(negative), ...
                    'midpointRemainingBidMW',midpoint(find(~fixed,1)), ...
                    'forecastCaps',snapshot(forecastBid,forecast,halfForecast), ...
                    'deliveryCaps',snapshot(deliveryBid,cap,halfForecast));
            end
        end
        draw = double(fixture.draws_zero_based(k,:))+1;
        energy = rap.draw(state,'next_energy',draw);
    end
end
assert(results.rep0MidpointIntervalsWithNegativeBids == 190);
assert(results.hour31_5.midpointNegativeOperators == 24);
assert(results.hour31_5.forecastCaps.operatorsAtCap == 20);
assert(results.hour31_5.deliveryCaps.operatorsAtCap == 43);
assert(results.forecastCaps.allocationCount == steps*numel(fixtures));
assert(results.deliveryCaps.allocationCount == steps*numel(fixtures));
assert(all(sum(data.counts,1) == steps*numel(fixtures)));
end

function [stats,bid,passes] = checkAllocation(stats,halfForecast,caps)
target = min(halfForecast,sum(caps));
[bid,passes] = rap.distributed_cap_allocation(halfForecast,caps);
assert(isequal(size(bid),size(caps)) && all(isfinite(bid)));
% The centralized solver sorts the caps and uses prefix sums.
reference = min(caps,rap.level(target,caps,0));
bidError = max(abs(bid-reference));
targetError = abs(sum(bid)-target);
violation = max([0; -bid(:); bid(:)-caps(:)]);
assert(bidError < 1e-10 && targetError < 1e-10 && violation < 1e-10, ...
    'The allocation differs from the centralized result or violates a limit.');
assert(isfinite(passes) && passes == floor(passes) && passes >= 1 && passes <= numel(caps));
stats.allocationCount = stats.allocationCount+1;
stats.maxBidErrorMW = max(stats.maxBidErrorMW,bidError);
stats.maxTargetErrorMW = max(stats.maxTargetErrorMW,targetError);
stats.maxLimitViolationMW = max(stats.maxLimitViolationMW,violation);
stats.minPasses = min(stats.minPasses,passes);
stats.maxPasses = max(stats.maxPasses,passes);
end

function summary = snapshot(bid,caps,halfForecast)
summary = struct('targetMW',min(halfForecast,sum(caps)),'totalMW',sum(bid), ...
    'operatorsAtCap',nnz(abs(bid-caps) < 1e-10), ...
    'minimumBidMW',min(bid),'maximumBidMW',max(bid));
end
