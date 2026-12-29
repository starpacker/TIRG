# Actual A/B stationary trial Hodge rows: A has no directly visible third leg

Apply the exact low-low marginal Hodge projection from STATIC_MARGINAL_HODGE.md to the existing full explicit reference two-form, without changing its convention:

M_{ki}=-2 a_drive (K_i-K_k)/(K_i+K_k+K_{-k-i}+3) X_{-k-i},
K_k=9|k|².

Only retained triplets in the real original Fourier UV ball are used. This is a complex bilinear Fourier component (with conjugates and antisymmetry supplying the others); transformation to real orthonormal coordinates preserves the operator. The table uses selected nonnegative representatives a=(1,0,0), b=(1,1,0), c_A=(1,2,0), c_B=(2,1,0), in that order. The coefficient is M/(a_drive X_q), q=-k-i. Equal K terms vanish identically.

| Camera | k, i indices | q | coefficient | third leg in same camera? | retained R3 | parity under original R=-half x translation |
|---|---|---|---|---|---|---|
| A | 1,+2 | (-2,-1,0) | -6/25 | 隐藏条件均值 | yes | odd |
| A | 1,-2 | (0,1,0) | -6/13 | 隐藏条件均值 | yes | odd |
| A | 1,+3 | (-2,-2,0) | -24/43 | 隐藏条件均值 | yes | odd |
| A | 1,-3 | (0,2,0) | -24/31 | 隐藏条件均值 | yes | odd |
| A | 2,+3 | (-2,-3,0) | -18/61 | 隐藏条件均值 | no | odd |
| A | 2,-3 | (0,1,0) | -18/25 | 隐藏条件均值 | yes | odd |
| B | 1,+2 | (-2,-1,0) | -6/25 | 直接可见 | yes | odd |
| B | 1,-2 | (0,1,0) | -6/13 | 隐藏条件均值 | yes | odd |
| B | 1,+3 | (-3,-1,0) | -24/49 | 隐藏条件均值 | no | even |
| B | 1,-3 | (1,1,0) | -24/25 | 直接可见 | yes | even |
| B | 2,+3 | (-3,-2,0) | -18/61 | 隐藏条件均值 | no | even |
| B | 2,-3 | (1,0,0) | -18/25 | 直接可见 | yes | even |

All listed nonzero triples are retained for R>=4. All opposite/conjugate low pairs are accounted by index exchange, sign conjugation and the six rows per camera. No physical dynamic measurement or protected sample used.

Under the true stationary low marginal, multiply these coefficients by E_mu[X_q|Z_C=z] rather than X_q if it is hidden. A direct visible q needs no such conditional estimate; product with a bounded radial cutoff can introduce a conditional cutoff factor, so the direct/unhidden statement here is for the original uncut trial.

**Physical structural difference:** A has zero direct visible third legs, while B has three (the a+b=c_B triad and pair differences). Moreover every A trial hidden third leg is R-odd; all A selected legs are R-even. Under original zero-field pair of drive signs the involution R exchanges the true stationary sign-arm laws and fixes each A reading. Therefore E_-[X_q|Z_A=z]=-E_+[X_q|Z_A=z] for these q, exactly. The A projected trial coefficient a_drive E_sigma[X_q|Z_A] is drive-even. At zero drive the conditional odd mean is zero. The trial B direct visible terms do not require that hidden mean. Neither result implies a critical exponent at fixed nonzero drive; do not replace this static latent A conditional mean with the measured noisy p_B.

Translation covariance gives another exact local statement. Conditional mean of a hidden charge q transforms with Fourier charge q. If it is differentiable at z=0 for each fixed finite box (requiring actual conditional density differentiability), its value and all first derivatives vanish when q is neither zero nor any selected ± camera charge. For A all six q qualify. The lowest allowed monomials are quadratic, e.g. a+b from a*b, b-a from b*conj(a) or c_A*conj(b), a+c_A from a*c_A or b², c_A-a from c_A*conj(a), b+c_A from b*c_A; conjugate as necessary for q with opposite sign. This is a local smoothness/selection statement, not a uniform Taylor bound for actual critical amplitudes. B direct triad terms are linear in an observed latent mode. The projected full true current still includes bar r_L (actual trial residual), causal memory and the reached readout test; this table isolates a specific exact reference current contribution rather than proving physical Jp dominance.

R3 rule uses K(q)<=81 and excludes q=(-2,-3,0),(-3,-1,0),(-3,-2,0) as shown. It cannot be replaced by the R>=4 full rows in finite R3 proof. No gate change or new data.

