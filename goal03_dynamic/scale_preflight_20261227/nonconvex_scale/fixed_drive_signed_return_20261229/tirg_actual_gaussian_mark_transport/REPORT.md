# Actual Gaussian detector: marked transport without a product-baseline density ratio

## Status and purpose

Analytic lemma, not a new physical acquisition, not a Gate D pass. The actual five-frame whitened Gaussian readout can be regarded as one vector. The lemma controls a *coupled* change of its latent means under the same detector, using the actual baseline on each side. This is a possible alternative to the invalid independent-product-to-joint denominator transfer identified in 0faf13b85a63a90048e8613751ae0b34da7d0832.

## Statement

On one common probability space let X_t in R^d and g_t in [-1,1] be latent variables, 0<=t<=1, differentiable in t with V_t=dX_t/dt. N is independent standard d-dimensional Gaussian. Set Y_t=X_t+N, m_t(y)=E phi(y-X_t), n_t(y)=E[g_t phi(y-X_t)], q_t=n_t/m_t, H_t=integral n_t^2/m_t. The density is everywhere positive. Assume for now bounded X,V,g,dg on the common path, permitting differentiation and dominated convergence; the proof bound uses only the essential velocity cap |V_t|<=L_t and the displayed L2 moments.

a_t = ||dg_t/dt||_2 + ||g_t V_t||_2.

At almost every t with H_t>0,

|dH_t/dt| <= 2 sqrt(H_t) a_t + L_t H_t sqrt(2 log(2/H_t)).  (1)

Consequently for any 0<delta<1,

sqrt(H_1) <= exp[(1/2) sqrt(2 log(2/delta^2)) integral L_t dt]
             (sqrt(H_0)+delta+integral a_t dt).  (2)

The same estimate holds backward on the common path. Dimension does not enter the bound. The whitened displacement and velocity are measured in actual detector-noise units.

## Proof

Differentiate under the mixture integral:

n'_t/m_t = E[dg_t/dt + g_t V_t dot N | Y_t=y],
m'_t/m_t = E[V_t dot N | Y_t=y].

Thus H' = 2 E[q_t(Y_t)(dg_t/dt+g_t V_t dot N)] - E[q_t(Y_t)^2 V_t dot N]. The first term is bounded by 2 sqrt(H) a_t using Cauchy-Schwarz and E[(g V dot N)^2]=E[g^2|V|^2]; the detector noise is independent of the latent pair. Do not project V into the observed posterior before applying this identity.

For the second term let W=q_t(Y_t)^2 in [0,1], E W=H. If L>0, conditional on the latent V, Z=V dot N/L is centered Gaussian with variance at most 1. E exp(s |Z|)<=2 exp(s^2/2). The reweighted density W/H relative to the original joint probability has entropy at most log(1/H). By the entropy variational inequality, s E[W |Z|]/H <= log(2/H) + s^2/2. Optimize s=sqrt(2 log(2/H)). L=0 is trivial. This proves (1). It does not use any lower bound on m or a reverse Renyi ratio comparing two different m.

For y=sqrt(H), y'<=a+(L/2)y sqrt(2 log(2/y^2)) wherever y>0. Set y_delta=max(y,delta), use the same inequality for y_delta with the logarithm bounded above by log(2/delta^2). The truncation keeps the argument well-defined at H=0; ordinary local absolute continuity away from zero and Gronwall prove (2). Reversing t proves the backward bound.

## Scaling corollary

Let s_R=p_B J_B be a positive target scale with s_R>=xi^{-M} for fixed M and xi->infinity. If the *actual* common latent coupling has

sqrt(H_0)+integral a_t dt <= s_R xi^{o(1)},
integral L_t dt = o(sqrt(log xi)),

then using delta=xi^{-M-1}, sqrt(H_1)<=s_R xi^{o(1)}, i.e. H_1<=p_B^2 J_B^2 xi^{o(1)}. This pays a squared joint output norm in the true detector density. A bounded total cap is sufficient; no product density comparison needed. The conclusion is one-sided unless the reverse hypothesis also holds.

For unbounded velocities one can instead use the entropy envelope with log E exp(s|V dot N|) in place of log2+s²L²/2. This version requires actual exponential moments of V, not just fixed polynomial moments, and has no claimed critical exponent here.

## Application boundary

This is a transport lemma, not an assertion that the original M1 cut already supplies the required common latent coupling. In particular g_t is the **same signed latent mark on the coupled probability space** or must pay its derivative cost. A hidden ±1 mark cannot be replaced with an observed small posterior inside ||g_t V_t||_2 without proving a conditional-expectation identity. For an actual Jp cut use the true marked source and prove the weighted velocity integral independently; a bound on an unrelated source or on individual marginal baselines does not suffice. One must also prove a whitened velocity cap or a genuine moment replacement along the coupling; M1 quartic tails do not produce an essential uniform cap. Truncating requires explicitly pricing the discarded signed path mass, not changing the detector.

The value here is that genuine coupled cut transport now has a sufficient relative-L2 criterion which bypasses the failed reverse-Renyi product comparison, with small logarithmic baseline penalty. It does not pay B03 yet, nor J² competition, nor the independent physical p_B, J_B, xi clock calibration. No new roots, no confirmation access, no new physical data.
