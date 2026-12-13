# Phase 03 fixed-drive recovery closeout

**Decision: INCONCLUSIVE under the original Phase 03 stopping rule. Gate D not passed, confirmation remains sealed, Phase 04 not started.** Neither the earlier near-four-dimensional prediction nor the general two-clock hypothesis is disproved. A pass on an estimator-development screen is not a physical result.

## First-split experiment

Replay the exact original first eight noisy development films with the fixed eight-rung paired direction bridge, two MH moves per nonterminal rung and original two descendant seeds. The immediate comparator is the same coupled bridge without first-split weighting; direct scores reassembled to absolute tolerance 1e−12 (non-bitwise only because the score is accumulated in a different arithmetic order). The common neutral proposal is generated once, probabilities are evaluated for each rung direction, and preserving branch and first-split branch masses telescope to one on every movie. Exactly one weighted split continuation per nonzero-hazard movie; no fresh outer path or measurement. The null gives identically zero scores and no selected split; p=0/1 and intermediate forced-branch logic were checked. The exact finite-law recursion is in SPLIT_CONTROL.json.

| Descendant seed | Paired direct nominal SE | First-split nominal SE | Full evaluation count (baseline 224) | Cost-adjusted SE ratio | First-split point (nats) |
|---|---:|---:|---:|---:|---:|
| 96370815 | .003419 | .002272 | 232 | .676 | .002063 |
| 1409178 | .003487 | .001656 | 220 | .471 | .003438 |

Both pass the frozen .8-ratio engineering screen. The first-split means are noisy upper-estimator points, **not** estimates of the true observed KL. The paired two-seed changes from direct are +.004354 ±.003380 and −.005271 ±.004341, nominal SE; branch conditioning does not demonstrate a tighter expectation upper. One exact split decomposition improves variance, not the AIS expectation bias. Per-seed nominal SEs of the weighted shared-path component alone are .001352 and .001604. Dropping the continuation would change the mean and is not a valid upper; this comparison only shows that residual variation isn't solely Monte Carlo noise in the split continuation.

For scale only, if the eight-movie variability extrapolated exactly and tails/systematics did not matter, the first-split per-seed nominal SEs suggest roughly 8.4k–15.9k independent movies for a normal-approximation 95% half-width of .0001 nats (about 2.3e5–4.6e5 whole-path evaluations at current per-movie work). This is an illustrative engineering calculation, not a lower bound on sample complexity or an official acceptance threshold. It does not cover the remaining Jensen gap, numerical step, active stationarity, or critical-compensation errors.

## Why end the recovery here

- Prior-point weighting, shared posterior and unconstrained transport failed exact controls or could not achieve the correct upper-bound scale. The affine direction bridge is correctly assembled on development data; unpaired, paired and split versions show progressively lower *engineering* variance, but still supply no useful population upper or tight joint lower/upper gap.
- Physical-skeleton projection is valid per leaf but the same-camera four-leaf replay did not reduce tail points. Raw importance tilts and tail/clock envelopes didn't give usable confidence at the frozen budget. Changing the camera or opening confirmation is not a remedy.
- Burn-in, time step and active compensation have not been qualified for production. There are no three-dimensional exponent or fixed-error detection-time results. No need to buy more movies with any audited estimator on current evidence.

**Reopen narrowly:** on the same frozen interacting development configuration, a new estimator or demonstrably new error certificate should first give independently verified two-sided bounds narrow enough for the preregistered contrast, with controlled sampling, truncation and time-step/initial-law errors. Only after that reopen active compensation, the original confirmation grid, or Phase 04. Preserve Phase 02's scope as one-loop theory near four dimensions.

Reproduction: TIRG_PARITY_CONFIG=CONFIG_PARITY_LONG_BURN_FOLLOWUP.json OPENBLAS_NUM_THREADS=1 python src/direction_split_field.py. Check SPLIT_FIELD_SHA256; archived finite-state and field receipts are development only.
