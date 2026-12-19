# A sharp three-orbit bound for long radial periods

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solver contributions, 19 December 2026. Partial answer for [PC-90350 / #3252](https://github.com/OpenRSI-Foundation/physics-commons/issues/3252).

[Paper](proof.pdf) · [Source](submission/proof.md) · [Check outputs](check_output.txt) · [Work log](log.md) · [Selected technical events](trace/actions.jsonl)

For each positive lower bound on the scale ratio β, at sufficiently large τ√(1+μ) there are at most three orbits for any frequency pair, uniformly over all positive mass ratios μ. Critical levels are included. For every fixed q strictly between 1/2 and 1, some fixed galaxy has exactly three orbits at that q for **every sufficiently long period**. Theorem 2 gives a separate mass and scale condition implying uniqueness at **all** periods. No uniform three-orbit bound is claimed outside the proved regimes.

The argument uses an inverse of the parabolic turning map. Its boundary argument gives a signed measure whose changes of sign control stationary points with multiplicities. Uniform exclusion at both ends and convergence of three derivatives transfer the count to bound orbits.

The proof is analytic. To reproduce the supporting diagnostics in a Python 3.12 environment with SymPy 1.14.0 and mpmath 1.3.0, run from this directory with assertions enabled:

```sh
python -I -B submission/algebra.py
python -I -B submission/phase_test.py
python -I -B submission/bound_test.py
```

1. Symbolic verification of the four-term expression, the boundary curve, the slope threshold and repeated-node determinants.
2. Real parabolic integral versus a phase calculation on each active interval, using 32 and 55 decimal digits. Each row gives precision, β, μ, number of active intervals and the five advances at y = 0.001, 0.03, 0.2, 2, 30.
3. Turning-point integration versus the two anomalies at finite periods. Input tuples are (β, μ, R, y), and the time column uses total mass one. The diagnostic deliberately checks for a lost mass normalization.

None of the decimal discrepancies is an interval bound. The numerical scripts are for the listed inputs, not arbitrary root topologies or a decision procedure. See the paper for references and the log for checks. Text and data CC BY 4.0; code Apache-2.0.
