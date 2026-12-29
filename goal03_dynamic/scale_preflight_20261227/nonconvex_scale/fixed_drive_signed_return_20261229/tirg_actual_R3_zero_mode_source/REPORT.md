# Actual original R3 zero-field fixed-drive source and mean-feedback certificate

This complements B06's large-box zero-mode obstruction (af4825a276b2c36bd67735ffb626cfead43b0048). The current actual original R3 positive-drive stationary density comparison is inherited: full noncentral reference Gaussian gamma has zero mode mean b=.824, precisions q_k=9|k|²+2.974, and true density ratio ||dmu/dgamma-1||₂<=.4251917227372341. See original R3 comparison source and the identical inherited input in tirg_actual_R3_union_sign_gap_20261229/raw/mass_checked.json. This is a conditional analytic consequence of that true original stationarity certificate, not a new stationary simulation or separately field-calibrated dataset.

Original engineering R3 r_R=1,u_R=1, g_R=.02; normalized field psi=X/sqrt(R), physical scaled time s=R²t_eng, V=R³, tau=1/9, a=9*.02 sqrt(3). Exactly the worker's SCALE_ZH variables q=∫psi, eta=psi-q, A=∫eta², G=∫|D eta|² (D=grad/R), C=∫eta³, B=a EG, lambda=tau+EA/6, Fbar=-Cov(q,A)/6-EC/18. The true stationary mean equation is B+Fbar=lambda E q+E q³/18. No detector/time-arrow information used.

## Exact comparator moments and transfer

In normalized field gamma, nonzero Fourier modes have v_k=1/(R q_k) and complex conjugate pairing; q has variance v_0 and is independent of all nonzero modes. In real orthonormal dimension:
gamma A=sum_{k!=0} v_k, Var_gamma A=2 sum v_k²;
gamma G=sum (|k|²/R²)v_k, Var_gamma G=2 sum (|k|²/R²)^2 v_k².
gamma C=0 and Var_gamma C=6 sum_{k+l+m=0, all nonzero retained} v_k v_l v_m. There are no internal contractions within eta³, because all three legs are nonzero. All lattice sums finite exact rational, with outward rational square roots (no floating-error assumptions).

For any integrable test f in L²(gamma), |mu f-gamma f|<=sigma sd_gamma f. For covariance of q and A, gamma independence gives
Cov_mu(q,A)=mu[(q-gamma q)(A-gamma A)]-(mu q-gamma q)(mu A-gamma A).
Consequently |Cov_mu(q,A)|<=(sigma+sigma²) sqrt(Var_gamma q Var_gamma A). These true-state bounds do not assume nonzero-mode mean-field decoupling under mu.

Results (outward values in RESULT.json):

| Original R3 actual quantity | rigorous inherited-conditional interval / bound |
|---|---:|
| EA | [.9123148395,1.0429478683] |
| EG | [.4407467951,.4915789091] |
| B=a EG | [.1374112516,.1532591364] |
| |Cov(q,A)| | <=.0311648602 |
| |EC| | <=.0800838341 |
| |Fbar| | <=.0096432453 |
| B+Fbar | [.1277680063,.1629023817] |
| m=Eq | [.3333878606,.6180853831] |
| lambda | >=.2631635843 |

In particular **at actual original small box R3, the mean nonzero-mode compensation does not cancel the positive active source**, and the true normalized zero-mode mean is positive, with certified margins. This is a direct actual fixed-drive result, not merely a hypothetical condition Fbar>=-.010. It is consistent with the B06 large-R necessary condition, but the numerical result is for R3 only. The comparator zero mean b=.824 is not the actual mean; the interval above rigorously transfers it.

## Physical limits

A positive mean at finite R cannot rule out a critical point with shifted critical magnetization (e.g. a nonsymmetric critical endpoint). The actual full linear, quadratic and cubic conditional feedback, the first-shell mass difference, and the physical large-volume limits still need proof. Do not extrapolate the R3 density radius or finite source interval to the critical family. This is evidence that the zero-field active source is a real issue for independent mass-only matching, not proof that xi remains finite.

Reproduce exact integers/rational arithmetic (Node) with `node check.mjs`. No original trajectory acquisition, no confirmation, no separate conjugate field use, no Gate D PASS.
