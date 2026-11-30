# State-decomposition consensus integration

The discrete-time `sd_dt` protocol from the user-supplied `sim.py` is ported to
`+rap/state_decomposition_consensus.m` and used in Phase 1 of
`distributed_risk_aware_nash.m`. The original Python file is preserved unchanged
in `archive/python_reference/privacy_consensus/sim.py`.

Only the discrete-time state-decomposition approach is integrated. The source's
continuous-time and zero-sum-obfuscation examples are alternative protocols,
not additional stages of the bidding algorithm.

## Protocol

- The public count state uses ordinary common-gain consensus.
- Each forecast input splits into a random transmitted state and a hidden state
  whose sum is twice the input. The utility also has two states, with zero sum.
- The first round uses private symmetric edge weights and private local weights.
  These may be negative, as in the supplied code. Edge weights must be shared
  confidentially only between their endpoints.
- Subsequent rounds use the original graph weights and positive local weights.
  The kernel supports the source's random positive weights; the bidding driver
  uses unit local weights. The common gain is checked against augmented degrees.
- All configured rounds execute. Small changes in the count state alone do not
  terminate forecast consensus. Recorded convergence indices are diagnostics.
- Local count/aggregate estimates then feed the existing ERS, prediction,
  probability-decision, and counterplay stages.

The simulation seed is reproducible and is NOT cryptographically secure key
material. Hidden histories and first-round weights returned by the kernel are
central simulation diagnostics; production nodes must not broadcast them or
share a publicly known seed for private random initialization.

## Privacy scope and manuscript relationship

A protected node needs a neighbor outside the observing coalition, private
initial weights, and the nondegenerate initialization conditions of the supplied
proof. A utility-only star does not protect forecasts from the utility. The
current complete-graph demonstration includes operator-to-operator edges.

This code follows the supplied `sim.py`, including its private first round.
The professor's simplified manuscript recurrence uses constant unit weights
from the beginning; it is not identical to this protocol. No manuscript or
response-file changes were made during this integration.

## Verification

```matlab
addpath('matlab');
report = test_state_decomposition();
```

Checks use the supplied six-node topology, input vector, gain, and paired-input
perturbation. MATLAB and NumPy random generators differ; this is not a claim of
identical seed-4 random samples. An independent scalar edge-sum recurrence checks
update parity. Conservation, final averaging, indistinguishable transmitted
trajectories, and an all-neighbors-observed reconstruction negative control are
verified. Existing consensus-to-counterplay and probability integration tests
are rerun. Outputs are PNG and JSON in `output/privacy_state_decomposition`.
The older larger-system counterplay tests still use ordinary consensus fixtures;
they are not a large-scale privacy-performance benchmark.
