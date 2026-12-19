function s = mg100_time_series()
% Replay the Table IV case with generation/demand deviations up to 30%/8%.
% Rows are quarter-hour intervals; columns are the 30 recorded replicates.
% Storage percentages and cumulative per-operator returns include time zero.
root = fileparts(fileparts(mfilename('fullpath')));
fixtures = jsondecode(fileread(fullfile(root,'matlab','fixtures','microgrid_inputs.json')));
saved = jsondecode(fileread(fullfile(root,'extended_validation','results','full','dynamic_microgrids.json')));
n = 100;
scale = 1;
fixtures = fixtures([fixtures.n] == n);
runs = saved.runs([saved.runs.n] == n & [saved.runs.uncertainty_scale] == scale);
[s.replicate,order] = sort([fixtures.rep]);
fixtures = fixtures(order);
assert(isequal(s.replicate,0:29) && isequal(sort([runs.replicate]),s.replicate));

dt = 0.25;
steps = 192;
s.hourState = (0:steps)' * dt;
s.hourStart = s.hourState(1:end-1);
s.hourEnd = s.hourState(2:end);
stateSeries = zeros(steps+1,numel(fixtures));
intervalSeries = zeros(steps,numel(fixtures));
s.storagePct = stateSeries;
s.cashERS = stateSeries;
s.cashRN = stateSeries;
s.exportForecastMW = intervalSeries;
% Individual forecasts and delivery-capped ERS bids for the plotted replicate.
s.operatorForecastMW = zeros(steps,n);
s.operatorCappedBidERS = zeros(steps,n);
s.exportCapMW = intervalSeries;
s.exportRealizedMW = intervalSeries;
s.bidERS = intervalSeries;
s.bidRN = intervalSeries;
s.priceDAERS = intervalSeries;
s.priceDARN = intervalSeries;
s.priceRT = intervalSeries;

a2 = 5/n;
shocks = [-1 0 1];
for run = 1:numel(fixtures)
    fixture = fixtures(run);
    assets = rap.assets(fixture);
    energy = 0.5*assets.capacity;
    s.storagePct(1,run) = 100*mean(energy./assets.capacity);
    for step = 1:steps
        state = rap.physics(assets,energy,step-1,scale);
        [forecast,cap,~,loadForecast] = rap.inputs(state,a2);
        bids = rap.strategies(forecast,cap);
        % Column order below is delivery-capped ERS and RN, as in Table IV.
        scheduled = sum(bids([3 1],:),2).';
        da = 20 + 2*a2*(loadForecast-scheduled);
        draw = double(fixture.draws_zero_based(step,:)) + 1;
        export = rap.draw(state,'export',draw);
        netExport = sum(export-rap.draw(state,'import',draw));
        externalLoad = state.external_cond_mean(draw(1)) + ...
            0.02*scale*state.external_base*shocks(draw(end));
        rt = 20 + 2*a2*(externalLoad-netExport);
        throughput = sum(rap.draw(state,'charge',draw) + rap.draw(state,'discharge',draw));
        cash = dt*(da.*scheduled + rt*(netExport-scheduled) - 5*throughput)/n;
        energy = rap.draw(state,'next_energy',draw);

        s.storagePct(step+1,run) = 100*mean(energy./assets.capacity);
        s.cashERS(step+1,run) = s.cashERS(step,run) + cash(1);
        s.cashRN(step+1,run) = s.cashRN(step,run) + cash(2);
        s.exportForecastMW(step,run) = mean(forecast);
        if fixture.rep == 0
            s.operatorForecastMW(step,:) = forecast;
            s.operatorCappedBidERS(step,:) = bids(3,:);
        end
        s.exportCapMW(step,run) = mean(cap);
        s.exportRealizedMW(step,run) = mean(export);
        s.bidERS(step,run) = scheduled(1)/n;
        s.bidRN(step,run) = scheduled(2)/n;
        s.priceDAERS(step,run) = da(1);
        s.priceDARN(step,run) = da(2);
        s.priceRT(step,run) = rt;
    end
    record = runs([runs.replicate] == fixture.rep);
    finalCash = [s.cashERS(end,run) s.cashRN(end,run)];
    assert(max(abs(finalCash - reshape(record.realized_cash([3 1]),1,2)/n)) < 1e-8, ...
        'Final returns differ from the recorded 100-operator trajectory.');
    assert(abs(sum(energy)-record.terminal_energy_MWh) < 1e-8, ...
        'Terminal stored energy differs from the recorded 100-operator trajectory.');
end
end
