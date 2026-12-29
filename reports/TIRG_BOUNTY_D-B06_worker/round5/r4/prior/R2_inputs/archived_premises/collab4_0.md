# Actual A hidden static Hodge rows: a precisely paid common-film component and parity-resolved residual

This follows the exact camera row table. It identifies one actual part for which the true measured B sign norm p_B can be used, and isolates the residual that cannot be replaced by it. It also shows why drive-dependent even-coordinate fits can create a competing unmarked term. No original camera change or additional measurements.

## 1. Transfer a genuinely B-visible hidden third leg to the common camera film

Use the actual equal original drive-sign mixture sigma=±1 under the original stationary continuous protocol (if grouping playback arms, use the same convention through the calculation). Let Y_B be the true original B five-frame noisy movie and p_B=||E[sigma|Y_B]||²-root under this mixture. For the A trial Hodge row (a,b) with q=−c_B, the hidden Fourier mode is directly visible in B. At a frozen exposure let X_q^phys=X_q^eng/sqrt(R) in the physical normalization already used by the true radial moment bound.

For a real component j of this original B-visible latent signal, write Y_j^white=X_j^white+N_j, X_j^phys=s_j X_j^white where s_j is the *actual physical detector noise scale*, and m,n the B full-movie positive/sigma-marked density. The exact Gaussian derivative identity is

E[sigma X_j^phys|Y_B=y]=s_j[y_j n/m + partial_j n/m].

Use the already proved actual relative Gaussian derivative bound (560ea0b): for arbitrary fixed epsilon>0, ||partial_j n/m||_{2,m}<=C_epsilon p_B^{1-epsilon}. (If absolute p_B=0 then n=0 and the identity vanishes.) Also for any fixed k>1,
||s_j y_j n/m||_2 <= ||s_j Y_j^white||_{2k} p_B^{1-1/k}
by |n/m|<=1 and Holder. Actual physical radial moments imply ||X_j^phys||_{2k}<=C_k; adding detector noise gives the factor C_k(1+|s_j|). Thus

||E[sigma X_j^phys|Y_B]||_2 <= C_{epsilon,k}(1+|s_j|) p_B^{1-epsilon-1/k}.

The displayed power is a convenient weaker bound combining the two terms; one may retain max/min exponent separately. If actual s_j and independent p_B finite-power lower are subpower/polynomial as required, this becomes p_B xi^{o(1)}. No detector gain is invented: the formula carries the actual s_j, and the physical calibration must verify its scaling. Complex components are the fixed pair of real coordinates. The full original mixture and its observed p_B are used; no conditioning on an extra hidden object.

Now suppose the original common a,b channels have matching actual signal gains and noise (verify original configuration; otherwise use an independently justified common degraded channel, not the entire original shared movie). Couple their common detector draws identically in the mathematical joint A/B observation of the same original path, with separate noise for respective third legs. Let Y_S be the true shared-film observations. Marginalization gives exactly

||E[sigma X_q^phys|Y_S]||_2 <= ||E[sigma X_q^phys|Y_B]||_2.

For F_A=E[sigma X_q^phys|Y_A], write F_S=E[sigma X_q^phys|Y_S], R_A=F_A-F_S. The orthogonal partition is

||F_A||²=||F_S||²+||R_A||².

Thus the actual shared projection of this A hidden row is priced by p_B (with detector scale factor above). This uses no assertion that p_B remains equal after adding latent A information. All extra A-leg conditional information is in R_A.

### Exact residual = an actual third-leg conditional covariance

Let G=sigma X_q^phys (a square-integrable actual latent signed signal), V the original whitened A-only third leg signals over the relevant exposure(s), conditioned on the true common noisy Y_S. The A-only readout is V+N; use the ancillary Gaussian bridge U_lambda=lambda V+B_lambda. Exact innovation/martingale isometry gives

||R_A||² = integral_0^1 E_M || Cov_M(G,V|Y_S,U_lambda)||² d lambda.

This is the genuine extra A-leg covariance under original detector smoothing; no latent full-state conditioning, no product baseline. A proof of the RHS at most p_B² xi^{o(1)} (with true physical factors) would close the hidden c_B row at the observed mark level. The static conditional Hodge coefficient bar N(Z_A) is an instantaneous conditional mean and cannot automatically be identified with the full-FILM conditional mean; for a same-time noisy A frame the usual tower identity does apply to that static mean, because detector noise is independent given the selected latent frame. For full movie there is a further temporal conditional residual unless it proves zero. Do not silently drop it.

## 2. Exact minimal charge/parity table for the remaining A hidden rows

All A hidden q have even x charge, so their true fields are odd under the original R=-half-x-translation. In original B, a and b are R-even and c_B is R-odd. A translation-equivariant monomial in the B-visible complex signals has signed exponent triple (i,j,k) (negative exponents in this notation mean complex conjugate powers, not reciprocals) and charge i a+j b+k c_B. Because c_B=a+b, for q=(q_x,q_y) the possible triples are

i=q_x-q_y-k, j=q_y-k, k integer,

with total lowest monomial degree |i|+|j|+|k|. Additional neutral amplitude pairs increase degree by even numbers. The R parity is (-1)^k. Minimize the piecewise-linear convex sum over even/odd k; it is enough to check the allowed integers nearest the median of {q_x-q_y,q_y,0}, giving the exact table (positive representatives; conjugate for opposite charges):

| hidden q of A | minimal R-even B-visible monomial degree and exponents | minimal R-odd B-visible monomial degree and exponents |
|---|---|---|
| (2,1) | 2: (1,1,0) | 1: (0,0,1) |
| (0,1) | 2: (-1,1,0) | 3: (0,2,-1) / (-2,0,1) |
| (2,2) | 2: (0,2,0) | 3: (-1,1,1) |
| (0,2) | 4: (-2,2,0) | 5: (-1,3,-1) / (-3,1,1) |
| (2,3) | 4: (-1,3,0) | 5: (0,4,-1) / (-2,2,1) |

Thus *every* drive-independent parity-compatible B-visible polynomial proxy for an A hidden q must involve an odd number of c_B factors. The other four charges cannot be treated as linear observed B modes: the minimal compatible degrees are 3,3,5,5. This reflects the real camera geometry, not a learned formula or an inference from an orthogonal Gaussian approximation.

If one independently proves an actual proxy X_q^phys=P_q(X_B^phys)+e_q with P_q a fixed parity-compatible polynomial, the genuine observed sign-marked projection of P_q is bounded by prior actual Gaussian polynomial derivative results with its own physical scaling/coefficient norm. Transfer only to true common observations; keep both actual proxy residual e_q and actual A-only covariance. No such proxy accuracy is assumed in the table.

## 3. Drive-dependent proxy warning (J² competition)

An equivariant drive-dependent proxy can also have the form P_odd(X_B)+sigma P_even(X_B), since R simultaneously flips drive sign and c_B. Its target is a field odd under R. Multiplying by sigma to form the hidden row mark gives

sigma X_q^phys ≈ sigma P_odd(X_B)+P_even(X_B).

The first term is a true marked quantity and can carry the measured p_B estimate. The second is *unmarked*, with no p_B factor; it may contain only shared a,b fields (the even column of the table). It therefore needs independent physical smallness or a genuine signed cancellation with the rest of the returned current/noise/dynamics. This is precisely why a parity-only argument cannot rule out an even J² competition: it permits the drive-odd coefficient multiplying an R-even shared-axis polynomial. No claim that this contribution is nonzero or dominant for actual M1. Same original fixed drive, camera and budget; no Gate D pass.

