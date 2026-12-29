# True Gaussian detector expansion: explicit tail/degree requirement for whole movie H, and why TV plus moments are insufficient

Original actual detector has finite coordinate dimension d (common two complex modes × five frames in whitening, d fixed), independent unit Gaussian noise N after whitening. Latent movie X actual, observation y=X+N. This analytical note specifies a sufficient approximation cost from finitely many signed moments to full posterior squared norm; no detector/protocol change. Let μ be actual mixed latent law and signed measure ν(A)=E[ε 1_{X∈A}], so |ν|≤μ. m=φ*μ, p=φ*ν, w=p/m, H=∫p²/m. Same analysis for actual sign-marked source where signed latent measure dominated by actual path law. This is not the hidden state sign inversion.

## 1. Truncate latent tails with actual probability, then exact Hermite expansion
Let ν_M=ν restricted ||X||≤M. By conditional Jensen,
  ||(φ*(ν−ν_M))/sqrt(m)||₂≤Pr(||X||>M)^1/2.
This bound uses original actual mixture, even when latent tail has large likelihood ratio relative to a Gaussian reference.

For the compactly supported part, polar Gaussian generating identity
 φ(y−x)=φ(y) Σ_α He_α(y) x^α/α!
gives exact polynomial expansion p_{M,N}(y)=φ(y) Σ_{|α|≤N} He_α(y)∫x^α dν_M/α!. Orthogonality under standard Gaussian gives
  ||(φ*ν_M−p_{M,N})/sqrt(φ)||₂²
    = Σ_{|α|>N} (∫x^α dν_M)^2/α!
    ≤ Σ_{k>N} M^(2k)/k!,
since |ν_M| mass≤1 and multinomial. No Gaussian latent dynamics.

To pass to true detector relative norm, choose actual latent ball radius M0 with μ(B_{M0})≥c>0. On observed core ||y||≤L,
  m(y)≥ c φ(y) exp(−M0 L−M0²/2).
Thus
  ||(p−p_{M,N})/sqrt(m)||_{core}
  ≤Pr(||X||>M)^1/2 + c^−1/2 exp((M0 L+M0²/2)/2) [Σ_{k>N} M^(2k)/k!]^.5.
Outside core true posterior itself costs ≤Pr(||Y||>L)^1/2 in L²(m), since |w|≤1. The above yields a concrete finite-dimensional approximation to w on core by a rational observable p_{M,N}/m. Clipped latent moments are not directly observed; using full moments requires exact tail correction ∫_{||X||>M} x^α ν, bounded separately, and dividing by actual m is not a polynomial detector statistic. No claim earlier degree4 finite-basis projection covers this full estimate. At actual critical matched SNR, the necessary M,L,N and relative Gram/derivative prices must be controlled at the scale p_B J_B, not just at fixed R.

## 2. Rigorous general limitation of generic TV-to-H based only on fixed moments
Even with original Gaussian smoothing in fixed dimension, all fixed-order moments subpower, and signed TV as small as a polynomial pJ, one cannot in general conclude H=(pJ)^2 times subpower. Consider auxiliary observed two-time law with ε+ latent mean vector 0 with prob 1−δ, and (a,0) with prob δ; ε− obtained by swapping coordinates, rare (0,a); detector noise independent unit normal. Let δ=R^−α, a=√(C log R) with C chosen sufficiently larger than α. This is an operator counterexample, not original M1.

Total signed variation of (f_+−f_-)/2≤δ. Yet on fixed-radius ball around (a,0), rare positive-direction component contributes cδ probability and the stationary common bulk density is o(δ) for C sufficiently large, as is opposite rare component; hence |w|≥1/2 there for large R, so H≥c'δ. Upper H≤TV≤δ, giving H~δ not δ². All fixed-order moments are bounded uniformly (δ a^k→0) and reversal of the two observations is exact. Thus Gaussian smoothing and polynomially small TV alone, even with fixed-order subpower moments, cannot deliver quadratic H. Need actual relative detector density/source estimates excluding rare distinguishable blobs, or measured marked projection that bounds L² directly. This is a precise mathematical limitation alongside collaborator's warning on rare outputs, not a counterexample to original physical critical Jp.

No new physical data, no protocol changes and no Gate D PASS.
