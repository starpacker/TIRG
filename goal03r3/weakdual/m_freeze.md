# Separate static likelihood-transport calibration

This third independent experiment refines the scalar likelihood
transport available in the second envelope of `freeze.md`. It leaves
that experiment and `supplement.md` unchanged. No row or bound from
the present independent sample has been observed before this freeze.
A coarse reading of the first experiment's first completed tail blocks
motivated this separate need for the bulk distribution of m.

Sample $2^{20}$ ideal independent static centers from
$\gamma=N(0,(K+2)^{-1})$ in batches of 128. No second block,
proposals, dynamic states or trajectories are generated. PCG64DXSM seed
30960373506303941261849771. Estimate upper tails of
$m=\sqrt{.0005}\|(1-a)X/h-G(X)\|$, $a=\sqrt{1-.002(K+2)}$,
by exceedance counts for thresholds $k/100$, k=4,...,35, with numerical
upper guard $10^{-8}$. Each threshold uses a simultaneous one-sided
binomial inversion risk $\exp(-13)$. Thus the combined risk of all
three independent or supplementary tests is bounded by
$8008e^{-17}+2e^{-9}+7616e^{-18}+32e^{-13}<.000768$.
The new estimate may be used by monotone transport together with
previous scalar tail bounds. No recalibration of the main caps,
test factors, sample sizes or tail order statistics.

