# Extended validation of risk-aware bidding

**View results:** open [the figure gallery](results.html) or [the illustrated results summary](RESULTS.md).

A standalone MATLAB experiment package for the additional reviewer studies. It can be copied into its own repository; it does not read or edit the manuscript. No remote repository has been created.

## Run

Open this folder in MATLAB and run `main`. This runs the smoke suite and writes `results/smoke/`.

For the larger study:

```matlab
validation_mode = 'full';
main
```

Full mode uses 30 paired trajectory replicates for each of 10, 50 and 100 operators and uncertainty scales 0, 0.5, 1 and 2. Smoke mode uses one replicate per setting and is a functional check, not a statistical study. Figures are PNG; numerical results are JSON/CSV. `validation_summary.json` records the completed run status and MATLAB version.

## Reviewer issues and experiments

| Reviewer issue | Experiment | Main outputs |
|---|---|---|
| R1.7: larger systems, uncertainty sensitivity and convergence | Large-system sequential study; risk/cap sensitivity; state-decomposition loss and timing study | `dynamic_microgrids.json`, `risk_and_caps.json` |
| R2.5: bounded dispatch and infeasible Gaussian realizations | Bounded uncertainty support and conventional dispatch checks | `dispatch_feasibility.json` |
| R3.3: consumer impact and market efficiency | Two-settlement accounting for load, renewables and conventional generation | Market-comparison JSON/CSV and PNG figures |
| R3.5: microgrid dynamics, network constraints and existing-method comparison | Battery-state trajectories, export limits, and adapted mean–variance bidding benchmark | Trajectory and benchmark figures |
| R4.6: larger systems and dynamic microgrid models | 10/50/100-operator sequential simulations | Dynamic results and trajectory figure |

## What these experiments establish

The dynamic model tracks battery energy and grid exchange with 15-minute updates. Export limits and aggregate dispatch checks do not constitute an electrical network power-flow model. The benchmark adapts an established mean–variance objective to the same market; it is not a reproduction of a complete published algorithm. See `matlab/MARKET_COMPARISON.md` for the criterion and settlement assumptions.

## Additional studies needed for a fuller system model

1. AC or DC network constraints: line loading, congestion, nodal balance and prices, with a feasible constrained benchmark.
2. Physical microgrid dynamics: inverter/frequency/voltage response if claiming fast electrical performance; supervisory battery trajectories alone do not establish stability.
3. Hardware communication and disconnection recovery: the current study executes consensus but models link timing and independent packet losses; it is not a hardware network test.
4. Physically bounded dispatch: binding limits require re-solving prices and bids, not clipping the unconstrained closed form.

These are separate extensions, not completed results. Existing scripts and reference fixtures were copied into this package; reported new results must come from `results/`. Source provenance is recorded in `provenance.json`. The frozen file in `reference/` is used only for replay checks.

## Presenting results

For each issue, report the question, assumptions, numerical result, and one PNG figure or table. Keep the manuscript summary short and use this package for full data and reproduction commands. Add a GitHub URL after publication; do not cite a nonexistent repository.

## Communication-loss and timing study

`validate_state_communication` runs 3/10/50/100/200-operator stars to relative combined-state error 1e-6. It compares the manuscript constant-weight update with the supplied-code variant using private first-round weights. All state iterations execute; none are replaced by spectral evaluation. Five complete replays measure MATLAB loop runtime separately from network latency. Timing replays are checked against the original final states.

Network times assume independent 0/10/20/40% packet loss, reliable buffered retransmissions, synchronous barriers and 1 ms attempt/acknowledgment slots. Parallel-link times use 200 simulated episodes; serial directed-packet times are expectations. A 120-round packet-by-packet replay at 20% loss matches lossless states exactly. Weight exchange, encryption, authentication, barrier overhead and permanent disconnections are excluded. Relative state tolerance is a study stopping criterion, not the manuscript's xi-only stopping test.

At 100 operators, the manuscript update takes 7,109 rounds: 7.109 s without loss and about 29.51 s at 20% loss under parallel links. Serial directed packets instead require an expected 29.62 minutes at 20% loss. The benchmark does not establish a privacy guarantee.

## Gaussian evaluation

The market comparison includes 81-node Gaussian product quadrature (three nodes for each of four variables), which evaluates the required polynomial moments. No random Gaussian trajectory study was performed. Sequential microgrid trajectories use bounded discrete shocks. Gaussian quadrature does not establish bounded physical feasibility.
