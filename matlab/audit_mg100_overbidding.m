function result = audit_mg100_overbidding()
% Check the plotted 48-hour trajectory against forecast and delivery caps.
root = fileparts(mfilename('fullpath'));
fixtures = jsondecode(fileread(fullfile(root,'fixtures','microgrid_inputs.json')));
fixture = fixtures([fixtures.n] == 100 & [fixtures.rep] == 0);
assert(isscalar(fixture));
assets = rap.assets(fixture);
energy = 0.5*assets.capacity;
n = fixture.n;
steps = size(fixture.draws_zero_based,1);
uncappedExcess = zeros(steps,n);
midrangeBid = zeros(steps,n);
deliveryExcess = zeros(steps,n);
for k = 1:steps
    state = rap.physics(assets,energy,k-1,1);
    [forecast,cap] = rap.inputs(state,5/n);
    target = sum(forecast)/2;
    uncapped = target/n;
    uncappedExcess(k,:) = uncapped - forecast;

    % Exact-input limit of the marked manuscript's Algorithm 2. Dividing
    % forecasts by a common total gives the same midpoint partition.
    if min(forecast) >= uncapped
        midrangeBid(k,:) = uncapped;
    else
        fixed = forecast < (min(forecast)+max(forecast))/2;
        midrangeBid(k,fixed) = forecast(fixed);
        midrangeBid(k,~fixed) = (target-sum(forecast(fixed)))/nnz(~fixed);
    end
    assert(abs(sum(midrangeBid(k,:))-target) < 1e-10);

    bids = rap.strategies(forecast,cap);
    assert(all(cap <= forecast+1e-12) && all(bids(3,:) >= -1e-12));
    deliveryExcess(k,:) = bids(3,:) - cap;
    draw = double(fixture.draws_zero_based(k,:)) + 1;
    energy = rap.draw(state,'next_energy',draw);
end

overbid = uncappedExcess > 1e-12;
result.intervals = steps;
result.uncappedIntervalsOverForecast = nnz(any(overbid,2));
result.uncappedBidsOverForecast = nnz(overbid);
result.operatorsEverOverForecast = nnz(any(overbid,1));
result.operator1IntervalsOverForecast = nnz(overbid(:,1));
result.maxUncappedExcessMW = max(uncappedExcess,[],'all');
result.midrangeIntervalsWithNegativeBids = nnz(any(midrangeBid < -1e-12,2));
result.lowestMidrangeBidMW = min(midrangeBid,[],'all');
result.tableIVBidsOverDeliveryCap = nnz(deliveryExcess > 1e-12);
end
