# Prospective protocol: Coupling Desk

Frozen before outcome evaluation on 7December2026. Based on Bissias and Learned-Miller, arXiv2607.22971v2. The paper proves Gaffke validity for independent nonnegative observations and the maximum marginal mean. It explicitly does not claim arbitrary-dependence validity or automatically an average-mean target. This study illustrates those boundaries; no theorem contradiction or new bound is proposed.

## Question and cohort

For two observations X1=s1*I1, X2=s2*I2 with Bernoulli marginals, how does exact miscoverage of the n=2 Gaffke score change under all joint couplings preserving these marginals? Also tabulate the average marginal mean as a separately labelled target outside the general heterogeneous-mean guarantee; no counterexample is assumed.

All ordered probabilities p1,p2 in {0,1/10,1/5,1/2,1}, ordered scales s1,s2 in {1,2,4}, and alpha in {1/20,1/10,1/4}. This is225ordered marginal configurations and675configuration/alpha cells. Retain symmetric and degenerate duplicates explicitly. Four possible observation states per cell; zero-probability states remain in records but contribute no mass.

## Baseline, control and extension

Baseline: product coupling t=p1*p2, faithful to the paper’s independence assumption. Write t=P(I1=1,I2=1); all feasible couplings satisfy L=max(0,p1+p2−1) <=t<=U=min(p1,p2). Joint masses ordered00,01,10,11 are [1−p1−p2+t,p2−t,p1−t,t]. Extension: exact minimum/maximum miscoverage over the entire feasible t interval, attained at endpoints because risk is affine in t. Retain lower, product and upper coupling records even if identical. This is a standard coupling sensitivity calculation, not a new statistical method. Strong simple control: the zero lower bound, with zero miscoverage for nonnegative targets.

For sorted observations 0<=a<=b, define C as the uniform-simplex combination of vertices0,a,b. For b=0 the score is0. Otherwise K_z=0 if z<=0, K_z=1 if z>=b; K_z=z²/(a*b) when0<z<a, and K_z=1−(b−z)²/[b*(b−a)] when a<=z<b. Degenerate a=0 and a=b use their continuous triangular limits. G_alpha is the alpha quantile (inf{z:K_z>alpha}). Exact event G_alpha>target is K_target<alpha, with allzero sample handled explicitly. Equality never counts as miscoverage. Quantile square roots shown to visitors are approximate display only; exact decisions use rational CDF values.

Targets: mu_max=max(p1*s1,p2*s2) and mu_avg=(p1*s1+p2*s2)/2. Primary endpoint: count product-baseline cells violating risk<=alpha for mu_max. Secondary: count cells where some feasible dependence yields risk>alpha; report exact extrema, worst excess and a reproducible saved witness. Separately report average-target outcomes without interpreting absence/presence of finite violations as a general theorem. Fullcohort denominators remain explicit.

Hypothesis: all independent mu_max cells satisfy the source guarantee; dependence can breach nominal miscoverage at fixed marginals. A failed baseline validation is preserved and investigated before any publication; dependence outside the theorem is not treated as a source defect. No empirical probability estimation or confidence interval is appropriate because the finite authored joint laws are enumerated exactly.

## Validation, budget and freeze

Python standard library only; exact Fraction arithmetic. No stochastic seeds, data collection, tokenizer/model/GPU/network inference. Enumerate all675cells, fourstates, threecouplings and twotargets without adaptive stopping. Independently verify the CDF by exact triangle clipping and shoelace area, rather than reuse its piecewise expression. Verify joint marginals, risk totals, interval extrema at interior coupling gridpoints, strict equality boundaries and summary counts. Reject planted probability/risk/missing-cell corruptions. Same-environment replay must match saved study bytes; no fresh-environment or external-review claim. Preserve failures/deviations in analysis. Hash this protocol and inputs before running outcomes.
