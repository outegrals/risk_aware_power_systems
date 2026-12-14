# Extended validation of risk-aware bidding

[View the figures and numerical findings](RESULTS.md).

Supplementary MATLAB experiments for risk-aware bidding in two-settlement electricity markets. The archived full study used MATLAB R2025b.

## Run

Open this folder in MATLAB and run `main`. This runs the smoke suite and writes `results/smoke/`.

For the larger study:

```matlab
validation_mode = 'full';
main
```

Full mode uses 30 paired trajectory replicates for each of 10, 50 and 100 operators and uncertainty scales 0, 0.5, 1 and 2. Smoke mode uses one replicate per setting and is a functional check, not a statistical study. Figures are PNG; numerical results are JSON/CSV. `validation_summary.json` records the completed run status and MATLAB version.

## Experiments

| Reviewer issue | Experiment | Main outputs |
|---|---|---|
| R1.7: larger systems, uncertainty sensitivity and convergence | Large-system sequential study; risk/cap sensitivity; consensus step-size study | `dynamic_microgrids.json`, `risk_and_caps.json` |
| R2.5: bounded dispatch and infeasible Gaussian realizations | Bounded uncertainty support and conventional dispatch checks | `dispatch_feasibility.json` |
| R3.3: consumer impact and market efficiency | Two-settlement accounting for load, renewables and conventional generation | Market-comparison JSON/CSV and PNG figures |
| R3.5: microgrid dynamics, network constraints and existing-method comparison | Battery-state trajectories, export limits, and adapted mean–variance bidding benchmark | Trajectory and benchmark figures |
| R4.6: larger systems and dynamic microgrid models | 10/50/100-operator sequential simulations | Dynamic results and trajectory figure |

## What these experiments establish

The dynamic model tracks battery energy and grid exchange with 15-minute updates. Export limits and aggregate dispatch checks do not constitute an electrical network power-flow model. The benchmark adapts an established mean–variance objective to the same market; it is not a reproduction of a complete published algorithm. See `matlab/MARKET_COMPARISON.md` for the criterion and settlement assumptions.

## Step size and convergence

On the 100-operator star, step sizes 1/808, 1/404 and 1/202 took 28,456, 14,225 and 7,109 synchronous rounds, respectively, to reach relative combined-state error below 1e-6. All runs start from the same archived forecast, shared and hidden states.

## Gaussian evaluation

The market comparison includes 81-node Gaussian product quadrature (three nodes for each of four variables), which evaluates the required polynomial moments. No random Gaussian trajectory study was performed. Sequential microgrid trajectories use bounded discrete shocks. Gaussian quadrature does not establish bounded physical feasibility.
