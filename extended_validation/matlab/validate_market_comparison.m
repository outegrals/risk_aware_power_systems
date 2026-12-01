function report = validate_market_comparison(out)
% Compare mean-variance profit bidding with RN, ERS and forecast bidding.
% One-hour settlement, fixed inelastic demand, zero renewable marginal cost.
% See MARKET_COMPARISON.md for literature, adaptation and interpretation.
if nargin < 1
    out = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'output/matlab/full');
end
x = [120 100 80];
covariance = rap.covariance();
factor = chol(covariance, 'lower');
scales = [0 .5 1 2];
gammas = [0 1e-4 1e-3 1e-2 1e-1];
records = struct([]);
maxAccountingError = 0;
maxBestResponseError = 0;
for distribution = ["bounded", "Gaussian"]
    if distribution == "bounded"
        shocks = 2*rap.product_states(2,4)-1;
        weights = ones(16,1)/16;
    else
        indices = rap.product_states(3,4)+1;
        nodes = [-sqrt(3) 0 sqrt(3)];
        nodeWeights = [1/6 2/3 1/6];
        shocks = nodes(indices);
        weights = prod(nodeWeights(indices),2);
    end
    for scale = scales
        states = [x 400]+scale*shocks*factor';
        generation = states(:,4)-sum(states(:,1:3),2);
        rt = 1+.2*generation;
        meanPrice = weights'*rt;
        priceVariance = weights'*(rt-meanPrice).^2;
        % Cov(rt, rt*x_i) determines the bid-dependent revenue variance.
        baseRevenue = rt.*states(:,1:3);
        meanBaseRevenue = weights'*baseRevenue;
        covarianceExposure = weights'*((rt-meanPrice).*(baseRevenue-meanBaseRevenue));
        names = ["RN", "ERS", "Forecast", repmat("MeanVariance",1,numel(gammas))];
        for strategy = 1:numel(names)
            gamma = 0;
            switch names(strategy)
                case "RN"
                    q = rap.equilibrium(sum(x),x,1);
                case "ERS"
                    q = rap.equilibrium(sum(x),x,1/3);
                case "Forecast"
                    q = x;
                otherwise
                    gamma = gammas(strategy-3);
                    q = mean_variance_equilibrium(x, gamma, priceVariance, covarianceExposure);
                    % Independent quadratic fit from direct settlement evaluations.
                    for i = 1:3
                        values = zeros(1,3);
                        trialPoints = [0 x(i)/2 x(i)];
                        for point = 1:3
                            trial = q;
                            trial(i) = trialPoints(point);
                            revenue = (1+.2*(400-sum(trial)))*trial(i) ...
                                +rt.*(states(:,i)-trial(i));
                            meanRevenue = weights'*revenue;
                            values(point) = meanRevenue-gamma*(weights'*(revenue-meanRevenue).^2);
                        end
                        h = x(i)/2;
                        quadratic = (values(3)-2*values(2)+values(1))/(2*h*h);
                        linear = (values(2)-values(1)-quadratic*h*h)/h;
                        assert(quadratic < 0);
                        bestResponse = min(x(i),max(0,-linear/(2*quadratic)));
                        maxBestResponseError = max(maxBestResponseError,abs(bestResponse-q(i)));
                    end
                    if gamma == 0 || scale == 0
                        assert(max(abs(q-rap.equilibrium(sum(x),x,1))) < 1e-9);
                    end
            end
            da = 1+.2*(400-sum(q));
            renewableRevenue = da*q+rt.*(states(:,1:3)-q);
            consumerPayment = da*400+rt.*(states(:,4)-400);
            conventionalRevenue = da*(400-sum(q))+rt.*(generation-(400-sum(q)));
            cost = .1*generation.^2+generation;
            conventionalProfit = conventionalRevenue-cost;
            accountingError = max(abs(consumerPayment-sum(renewableRevenue,2)-conventionalRevenue));
            maxAccountingError = max(maxAccountingError,accountingError);
            assert(max(abs(sum(renewableRevenue,2)+conventionalProfit-consumerPayment+cost)) < 1e-8);
            expectedRevenue = weights'*renewableRevenue;
            revenueVariance = weights'*(renewableRevenue-expectedRevenue).^2;
            if distribution == "Gaussian"
                analytical = rap.moments(x,q,scale^2*covariance);
                assert(max(abs(expectedRevenue-analytical.mean)) < 1e-8);
                assert(max(abs(revenueVariance-analytical.variance)) < 1e-7);
            else
                assert(all(generation >= 0 & generation <= 500));
                assert(min(states,[],'all') >= 0);
            end
            row = struct('distribution',char(distribution),'scale',scale, ...
                'strategy',char(names(strategy)),'gamma',gamma,'q',q,'total_bid',sum(q), ...
                'day_ahead_price',da,'mean_real_time_price',meanPrice, ...
                'renewable_expected_profit',expectedRevenue, ...
                'renewable_profit_sd',sqrt(max(0,revenueVariance)), ...
                'renewable_total_profit',sum(expectedRevenue), ...
                'consumer_expected_payment',weights'*consumerPayment, ...
                'conventional_expected_profit',weights'*conventionalProfit, ...
                'expected_generation_cost',weights'*cost, ...
                'welfare_excluding_fixed_consumer_utility',-weights'*cost);
            records = rap.append(records,row);
        end
    end
end
assert(maxBestResponseError < 1e-7 && maxAccountingError < 1e-8);
report = struct('status','passed','records',records, ...
    'max_accounting_error',maxAccountingError,'max_best_response_error_MW',maxBestResponseError, ...
    'source_doi','10.1109/TPWRS.2006.882455', ...
    'scope','Mean-variance criterion adapted to endogenous prices and forecast caps; synthetic three-operator study. Fixed inelastic load and bid-independent real-time dispatch. Gaussian quadrature is exact for evaluated moments, not bounded-support feasibility evidence.');
rap.save_report(out,'market_comparison',report);
writetable(struct2table(records),fullfile(out,'market_comparison.csv'));
render_comparison(records,out);
fprintf('Market comparison passed: %d cases; BR error %.3g MW; accounting error %.3g\n', ...
    numel(records),maxBestResponseError,maxAccountingError);
end

function q = mean_variance_equilibrium(x,gamma,priceVariance,covarianceExposure)
% Each best response is strictly concave. At equilibrium q_i is a
% decreasing function of total Q, making the aggregate root unique.
lo = 0;
hi = sum(x);
for iteration = 1:100
    total = (lo+hi)/2;
    q = min(x,max(0,(.2*(sum(x)-total)+2*gamma*covarianceExposure) ...
        /(.2+2*gamma*priceVariance)));
    if sum(q) > total
        lo = total;
    else
        hi = total;
    end
end
end

function render_comparison(records,out)
bounded = records(strcmp({records.distribution},'bounded'));
baseline = bounded([bounded.scale]==1);
rn = baseline(strcmp({baseline.strategy},'RN'));
ers = baseline(strcmp({baseline.strategy},'ERS'));
delta = [ers.consumer_expected_payment-rn.consumer_expected_payment, ...
    ers.renewable_total_profit-rn.renewable_total_profit, ...
    ers.conventional_expected_profit-rn.conventional_expected_profit, ...
    ers.expected_generation_cost-rn.expected_generation_cost];
assert(max(abs(delta-[6000 1125 4875 0])) < 1e-8);
fig = figure('Visible','off','Theme','light','Color','w','Position',[100 100 850 430]);
bar(delta);
xticklabels({'Consumer payment','Renewable profit','Conventional profit','Generation cost'});
xtickangle(30);
ylabel('ERS minus RN ($ over one hour)');
title('Settlement impact under baseline forecast uncertainty');
grid on;
print_style(fig);
exportgraphics(fig,fullfile(out,'consumer_impact.png'),'Resolution',180);
close(fig);

fig = figure('Visible','off','Theme','light','Color','w','Position',[100 100 1000 420]);
tiledlayout(1,2);
nexttile;
hold on;
for name = ["RN","ERS","MeanVariance"]
    chosen = bounded(strcmp({bounded.strategy},name));
    if name == "MeanVariance"
        chosen = chosen([chosen.gamma]==.01);
    end
    plot([chosen.scale],[chosen.total_bid],'-o','DisplayName',char(name));
end
xlabel('Forecast-error amplitude relative to baseline');xticks([0 .5 1 2]);xticklabels({'None','0.5x','1x','2x'});
ylabel('Total day-ahead bid (MW)');
legend('Location','best');
title('Mean-variance coefficient = 0.01 per dollar');
grid on;
nexttile;
mv = baseline(strcmp({baseline.strategy},'MeanVariance'));
plot(arrayfun(@(r)mean(r.renewable_profit_sd),mv), ...
    [mv.renewable_total_profit],'-o','DisplayName','Mean-variance sweep');
hold on;
scatter(mean(rn.renewable_profit_sd),rn.renewable_total_profit,65,'filled','DisplayName','RN');
scatter(mean(ers.renewable_profit_sd),ers.renewable_total_profit,65,'filled','DisplayName','ERS');
xlabel('Mean individual profit standard deviation ($)');
ylabel('Aggregate expected renewable profit ($)');
title('Baseline forecast uncertainty; bounded distribution');
legend('Location','best');
grid on;
print_style(fig);
exportgraphics(fig,fullfile(out,'bidding_benchmark.png'),'Resolution',180);
close(fig);
end

function print_style(fig)
set(findall(fig,'Type','axes'),'Color','w','XColor','k','YColor','k', ...
    'GridColor',[.65 .65 .65],'FontSize',11);
set(findall(fig,'Type','text'),'Color','k');
set(findall(fig,'Type','legend'),'Color','w','TextColor','k','EdgeColor',[.5 .5 .5]);
set(fig,'Color','w');
end
