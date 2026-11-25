# Integrated prediction and counterplay

Run `run_counterplay_demo` from the repository root. It executes the existing
`distributed_risk_aware_nash.m` consensus loop, computes predictions from each
operator's local estimates, and processes a simulated verified bid event.
The example leaves operator 1 committed at 100 MW and produces 66.6667 MW each
for operators 2 and 3. Setting `prediction_config.event=struct()` gives ERS.

The original algorithm now always calculates `counterplay_result` after its
local ERS computation. Its ordinary Run behavior has no event, so the ERS
quantities remain unchanged. Original study variables remain separate from
`counterplay_result.executedQuantity` and `executedAlpha`. Use `stageOnly=true`
to stop after the integrated stage without rerunning the legacy studies.

## Information contract

- Inputs are the actual consensus estimates, the operator forecasts for local
  alpha conversion, and an explicitly disclosed vector of quantity caps.
  The demonstration supplies forecast caps from its synthetic configuration;
  it does not claim those private caps were inferred by consensus.
- Predictions assume one profit-maximizing deviator and other ERS bids.
- An event supplies one committed operator/quantity, verification flag,
  observation time, revision deadline, and a logical responder mask.
- Unverified events cause no action. A verified event at or after the deadline
  records the committed bid but does not permit counterplay. A verified ERS
  bid does not trigger counterplay.
- Selected responders compute a mutual profit-maximizing continuation against
  fixed outside bids, using disclosed caps and their own aggregate estimates.
  The initial deviator's quantity stays locked.
- Multiple simultaneous initial deviators, real authentication/detection,
  transport latency, market submission, and endogenous response probabilities
  are not implemented. This is a simulated observation interface.
- An infeasible uncapped ERS baseline is rejected rather than silently clipped
  into a different controller design.
- The root algorithm now uses the supplied state-decomposition protocol for
  forecasts; see STATE_DECOMPOSITION.md. The shared cap/bid inputs used by
  counterplay have separate disclosure assumptions. Private aggregation does
  not provide private counterplay computation.

## Tests

```matlab
addpath('matlab');
report = test_counterplay_integration();
```

Tests cover adherence, verified deviations with one/two/no responders, exact
revision-deadline closure, unverified input, cap violations, unsettled consensus,
infeasible ERS, and attempts to revise the locked bid. Three scenarios execute
the root algorithm's actual consensus loop. Larger complete-graph checks use
10, 50 and 200 operators and verify follower best-response residuals and caps.
Timing covers the prediction/response stage only, not communications.
Results: `output/profit_backup/integration_test_results.json`.

## Probability-driven decision and execution

`run_counterplay_demo` now uses probability mode. The root algorithm first
computes consensus and local predictions, then calls `rap.probability_counterplay`.
The decision stage maximizes expected deviation profit over every feasible bid
using the piecewise quadratic continuation payoff, including follower cap changes.
It compares this maximum with adherence and retains ERS at equality.

```matlab
prediction_config = struct('stageOnly',true,'plotFigures',false,'saveFigures',false);
prediction_config.probability = struct('operator',1, ...
    'beliefProbability',0.8,'actualProbability',0.8,'seed',24);
run('distributed_risk_aware_nash.m');
```

- `beliefProbability`: the prospective deviator's belief that all others respond.
- `actualProbability`: the simulation's actual chance of that joint response.
- `seed`: reproducible random realization using a local random stream.
  Alternatively supply `uniformDraw` in `[0,1)` for a deterministic test.
- The initial bid is selected using belief alone. If it deviates, the actual
  draw determines whether all followers respond before the deadline; their
  mutual best responses are executed with the deviator's bid locked.
- The model allows one prospective deviator at a time. Response probability
  is all-or-none for the remaining operators, not independent per operator.
- `probability` mode and a nonempty explicit `event` are mutually exclusive.
- Actual observations/detection are still simulated, not inferred from consensus.
- `probabilityDecision` reports the best alternative bid, predicted gain,
  adherence/deviation decision, draw, response outcome, and realized gain.
  `actualExpectedGainIfDeviating` is conditional on taking the best alternative;
  if the operator adheres, its realized gain is zero.

For the default example, belief 0.8 chooses 120 MW; if response occurs, the
executed bids are `[120;60;60]` and operator 1 loses $60/h relative to ERS.
Without response, `[120;50;50]` gives it $420/h more. Their 80/20 weighted gain
is $36/h. Belief 0.9 chooses adherence instead. Other simulation parameters
remain unchanged; the code does not hard-code the 87.5% threshold.

Run `test_probability_counterplay` for probability endpoints, tie/adherence,
response/no-response branches, exact-versus-grid optimization on 30 random
systems, two root algorithm runs, and a 20,000-episode sampling check of the
computed continuation payoffs. The Monte Carlo check samples those two computed
payoffs; it does not rerun consensus 20,000 times. Results are saved in
`output/profit_backup/probability_test_results.json`.
