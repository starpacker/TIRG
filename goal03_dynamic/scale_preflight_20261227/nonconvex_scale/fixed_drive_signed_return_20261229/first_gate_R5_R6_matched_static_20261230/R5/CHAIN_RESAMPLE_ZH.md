# Whole-chain resampling audit of R4→R5 matched development
2026-12-30, no new physical integrations. Exact enumeration of 4^4=256 whole-trajectory resamples per size. Cluster (chain) labels, not time frames, resampled; common random numbers across mass and paired step size remain linked. R4/R5 seeds independent, exact all 256² pairwise ratio values. Four chains are too few for formal population 95% intervals, and finite-burn/discretization remain; these are explicitly descriptive 2.5–97.5% **resampling** ranges.

Fine step:

| τ | χ5/χ4 nominal | whole-chain ratio 2.5–97.5% | nominal ξ5/ξ4 | whole-chain ratio range | R5 loop gain range |
|---|---:|---:|---:|---:|---:|
| −.234 | 1.2018 | .901–1.645 | 1.1692 | .950–1.454 | .089–.133 |
| −.15625 | 1.2133 | .869–1.755 | 1.1675 | .937–1.489 | .076–.112 |

The point estimate scales increase, but even direction of increase is not secure to the observed chain variability. The naive R² benchmark 1.5625 falls inside both ratio resampling ranges; cannot present its exclusion as evidence. Nevertheless observed loop gain robustly remains far from 1 across these same whole-chain draws. This strengthens the direct finite-size mechanism and cautions against overinterpreting sizes. R6 interrupted with no valid data and is not included. No new physical steps or gate acceptance. First gate remains INCONCLUSIVE.
