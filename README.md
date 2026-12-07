# Coupling Desk

Compare exact miscoverage of Gaffke’s lower bound under different joint laws with the same two Bernoulli marginals. Based on George Bissias and Erik Learned-Miller, *On the Order-Conditional Optimality of Gaffke’s Bound*, arXiv2607.22971v2 (2026).

The baseline uses independent nonnegative observations and the maximum marginal mean, as in the paper’s application. The extension computes an exact sensitivity range over all couplings preserving the marginals. It is a standard affine coupling calculation, not a new confidence-bound algorithm or contradiction of the source theorem.

## Saved result

225 ordered marginal configurations at three alpha levels give 675 complete cells. All independent maximum-target cells meet risk ≤ alpha. In 31 cells a feasible dependent coupling can exceed alpha;92 cells have coupling-dependent maximum-target risk. The separately labelled average-mean diagnostic has zero independent and 41 dependence-permitting breaches in this finite cohort. Zero observed finite-cohort breaches do not prove an average-mean theorem.

For the default cell, both marginal means are 1/10 and alpha = 1/20. Product coupling has risk 1/100; upper-endpoint coupling has risk 1/10. The strongest saved maximum-target excess is 3/20 in cell 325: marginal probabilities 1/5, scales 1, alpha 1/20, worst-coupling risk 1/5. These are known authored probabilities, not empirical estimates.

## Reproduce

Python 3.12 or later; standard library only. No model or GPU.

```sh
python 3 check.py
python 3 run.py
python 3 check.py
python 3 build.py
python 3 -m http.server 8000 --directory website
```

PROTOCOL.md and inputs.json were sealed before scoring. run.py uses exact piecewise completion CDFs; check.py independently clips a uniform triangle and computes exact rational areas. It validates 5400 CDF decisions,14850 interior coupling checks, joint marginals, strict thresholds and three rejected corruptions. Same-environment replay is byte-identical. No fresh-environment or external-review claim.

The app opens actual saved cells, compares three couplings, changes the target, shows all four possible observation states and exports complete exact evidence with source/hash identifiers. Square-root quantiles are approximate display; saved miscoverage decisions use rational comparisons. The constant-zero lower bound is a transparent conservative control. See SOURCES.md and QUALITY.md.
