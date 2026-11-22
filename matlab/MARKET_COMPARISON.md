# Consumer impacts and mean–variance bidding

Run addpath('matlab'); validate_market_comparison('output/matlab/full') from the repository root. The module is also included in run_validation('full') and run_validation('smoke').

## Benchmark and source

The benchmark maximizes E[profit_i] - gamma Var(profit_i), with gamma in inverse dollars for a one-hour settlement. Mean–variance electricity trading is established in Min Liu and Felix F. Wu, “Managing Price Risk in a Multimarket Environment,” IEEE Transactions on Power Systems, 21(4), 2006, DOI [10.1109/TPWRS.2006.882455](https://doi.org/10.1109/TPWRS.2006.882455). The [institutional paper copy](https://hub.hku.hk/bitstream/10722/44793/1/121846.pdf) describes the expected-profit/variance criterion.

Here that criterion is adapted to this repository's endogenous two-settlement prices, renewable quantities, and forecast-based bid caps. The original paper's multimarket allocation algorithm, fuel model and calibration are outside this implementation. This compares an established risk criterion within a common market model. It does not reproduce the cited paper's complete method or establish superiority over all existing methods.

The common gamma sweep is 0, 0.0001, 0.001, 0.01 and 0.1 per dollar. These illustrative sensitivity settings are not calibrated preferences or numerically equated to beta. The sweep includes risk neutrality. At zero uncertainty every gamma gives the risk-neutral equilibrium.

## Design and independent checks

Forecasts are [120,100,80] MW, load forecast is 400 MW, conventional cost is 0.1 P² + P, and covariance comes from rap.covariance. All methods face identical forecast caps and full-information benchmark inputs. Strategies comprise RN, fixed ERS, forecast bidding, and five mean–variance settings.

Uncertainty scales are 0, 0.5, 1 and 2. Main figures use the existing 16-state bounded symmetric distribution. Its entire support satisfies generation and conventional-capacity checks at these settings. An additional 81-node Gaussian product quadrature evaluates the same comparisons. It integrates the required fourth-degree polynomials exactly up to floating-point error, but does not establish physical feasibility of unbounded Gaussian support. The distributions share first and second moments; profit variances can differ because fourth moments differ.

The mean–variance equilibrium is computed through a unique scalar aggregate root. Independent direct settlement evaluations at three unilateral quantities recover each player's quadratic objective and constrained best response. Gaussian revenue moments are checked against rap.moments. All settlements use one-hour intervals, so dollar amounts numerically equal hourly rates.

## Consumer and conventional-generator accounting

Consumers procure forecast load day ahead and settle load deviations in real time. Conventional generation is residual load after actual renewable production. Its day-ahead schedule is forecast load minus renewable bids, and its physical deviation is settled at the real-time price.

Every scenario checks that consumer payments equal renewable plus conventional revenues and that aggregate producer profits minus consumer payments equal negative conventional cost. Renewable marginal cost is zero, as in the manuscript.

Demand is fixed and inelastic. Physical real-time dispatch and cost are independent of bids. The welfare measure excludes fixed consumer utility, so welfare differences equal negative cost differences. This study establishes payment transfers and consumer-payment burdens. It does not measure demand-response losses, congestion, commitment, ramping costs or welfare effects under altered physical dispatch.

## Generated evidence

- market_comparison.json contains all 64 distribution/scale/strategy settings, individual bids and profit moments, payments, conventional profits, costs, and check residuals.
- market_comparison.csv provides these observations for plotting.
- consumer_impact.png show bounded-distribution ERS-minus-RN changes at scale 1.
- bidding_benchmark.png show uncertainty sensitivity and the mean–variance sweep.

ERS versus RN increases consumer payments by $6,000 per one-hour interval, renewable aggregate profit by $1,125, and conventional profit by $4,875. Generation-cost and welfare differences are zero. These identities are asserted by the figure generator and are conditional on the stated inelastic-demand settlement model.
