# Static subset fixed before reading the rebate counts

Replay only the first 16 archived accepted Gibbs blocks in goal03r3/gibbs_fix, 16384 fields per block, indexed 0 through 15. This reuses the same passive static source as gate_moment. The two cameras use one common hidden subspace after removing ±(1,0,0), ±(1,1,0), ±(1,2,0), ±(2,1,0). The last four signs correspond to the two possible third legs. No physical proposal or time evolution will be sampled.

Use the existing gate_moment pointwise T with its original endpoints. Divide 10⁶ T into open intervals between consecutive numbers

    500 550 600 625 675 725 784 875 961 1120 1296 1450

For each interval count fields also satisfying B≤2·10⁻⁸ and A_hidden≥.75 T for every feasible shift in [1.48,2.28]. Certify the first condition using .092⁴‖X‖²/16000, the second using the minimum of the projected affine squared norm in r followed by subtracting .092³/.12 before squaring. Skip any rows within 10⁻⁹ of a T threshold or either side of the hidden-energy test, and require extra margin 10⁻¹¹ for B. Check two rows per block with independent Fourier multiplication. Reproduce archive identifiers.

For a cell count k in N samples use the lower binomial Chernoff bound from N·KL(k/N||p)=32 on 0<p≤k/N, or zero if k=0. Total new failure probability ≤11 exp(−32). This covers all deterministic later choices of rebate constants on these 11 events, including replacing a price by zero. The conditioning is the prior ideal static-source and floating-point protection convention. It gives no new independent confirmation.
