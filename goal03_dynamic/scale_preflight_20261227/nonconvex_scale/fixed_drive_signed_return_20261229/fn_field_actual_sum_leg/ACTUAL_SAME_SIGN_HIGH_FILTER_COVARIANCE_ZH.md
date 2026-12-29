# Actual same-sign active low-history filter: high covariance and innovation gain bound

Original fixed-drive M1, one actual stationary arm σ fixed; state decomposed L (all coordinates outside outer shell H) and H. Actual physical drift b=(b_L,b_H), engineering diffusion D=1; independent Brownian components. Use recovered original true pointwise outer-shell contraction Λ=.1R² from `shell/theorem.md` only under stated r_R/R²≥−1 and sufficiently thin fixed proportional shell. No active conditional Gibbs, no new sampling. This is an analytic revealing of true low physical path, not a change to actual noisy B cut or measured p_B. Addresses hidden covariance debts in `fn_history_joint_hidden_return_projection`, `fn_history_augmented_hidden_block`.

## 1. Conditional high state trace and actual high-to-low drift covariance

Reveal full low continuous history up to playback physical-forward time t, filtration ℱ_t^L, same physical sign throughout. Let π_t conditional law of H_t given ℱ_t^L. Actual filtering with observed process dL=b_L(L,H)dt+√2 dB_L and independent hidden noise dH=b_H(L,H)dt+√2 dB_H. Normalized innovation dI=(dL−π b_L dt)/√2. For smooth high-state-only f, Kushner–Stratonovich weak equation
 dπ f=π(Δ_H f+b_H·∇_H f)dt+(1/√2) Cov_π(f,b_L)·dI.
Coefficients depend on observed L path; no conditioning on its future. Can localize polynomial drifts/tests, fixed-R moments and nondegenerate noise justify actual conditional martingale equation and squared testing. This follows by martingale projection onto the low observation filtration/innovation representation; conditional independence of hidden/observed noises removes cross-gradient term for high-only f.

Let V_t=π_t|H|²−|π_t H|². Ito for π H and π|H|² then gives exact expected trace evolution
 d E V_t/dt =2 m_H+2 E Cov_π(H,b_H)−(1/2) E ||Cov_π(H,b_L)||_HS²,
where Cov(H,b_H) denotes scalar trace and m_H real dimension. At same low state L_t, independent copies H,H' under π, pointwise drift contraction implies
 Cov_π(H,b_H)=.5 E_{π⊗π}[(H−H')·(b_H(L,H)−b_H(L,H'))]≤−Λ V_t.
Thus E V_t≤e^−2Λt E V_0 +m_H/Λ. This uses true active drift pointwise, not invariant law of clamped high process. For actual stationary two-sided infinite-past low-history filter, expectation of V_t constant, giving

**Λ E V + (1/4) E||Cov_π(H,b_L)||_HS² ≤ m_H.**

Therefore true conditional high-to-low innovation covariance ||Cov_π(H,b_L)||_{L²(HS)}≤2√m_H=O(R^{3/2}) for fixed proportional shell, and trace variance ≤m_H/Λ=O(R). In particular each fixed low output drift column has ≤2√m_H cost; naive high amplitude √R times actual low force L4 O(R^{5/2}) would give O(R³) from existing stationary moments. This is a genuine absolute positive-power improvement for this particular actual same-sign conditional covariance. It is not a p_B J_B or arbitrary hidden field/operator covariance bound. Gain identity: conditional low innovation covariance with high deviation is Cov_π(H,b_L)dt; this is exact physical low feedback, not passive high Poincare.

For finite past interval τ, integrate Riccati inequality: ∫₀^τ (Λ E V+(1/4) E||Cov||²)dt≤m_H τ+(1/2)E V_0. Infinite-past stationary interpretation follows from two-sided stationary extension and monotone conditional variance as t0→−∞, using actual finite moments. No assertion pointwise conditional V bound or samplewise gain.

## 2. Actual reached prediction innovation: joint observed derivative cannot be dropped

For a future terminal prediction F_t(x)=P_{T−t}g(x) (same actual arm, on a gap without detector multiplication), F_t(X_t) is full-filtration martingale, diffusion gradient √2∇F_t. Low conditional mean π_t F_t is innovation martingale with gain

( Cov_π(F_t,b_L)+2π_t ∇_L F_t )/√2.

The additional gradient term is compulsory because F_t depends on observed low coordinates and their Brownian noise. For two such reached predictions F_t,G_t (possibly different terminal tests, common valid interval), exact expected conditional covariance evolution
 d_t E Cov_π(F_t,G_t) =2 E Γ(F_t,G_t) −(1/2) E[(Cov_π(F_t,b_L)+2π∇_L F_t)·(Cov_π(G_t,b_L)+2π∇_L G_t)].
Proof subtract quadratic variation of conditional martingales from full martingale product. In particular variance formula with F=G pays actual joint hidden covariance+observed derivative gain, not each separately; they may cancel. Detector likelihood updates at actual visible exposure require explicit jump/multiplication terms, not included in free interval formula. A reverse prediction from past is not simultaneously a forward martingale, must use its actual drift/reverse filter, so formula does not identify C_o with two forward gains. No arbitrary window measure TV/L² amplification assumed.

## 3. Exact conditioning mismatch and remaining sufficient physical norm

Original joint C+D cut conditions on noisy B frame Z, or analytic latent full cut x/sign, not entire low history. Refining to ℱ_t^L (and including Z as independent noisy readout of known low cut) gives ordinary conditional covariance decomposition: within low-history conditional covariance + covariance of conditional means across low histories given coarser cut. Bound above controls high state trace and state/low drift gain within low-history condition; does NOT pay between-history conditional mean covariance (true already propagated low feedback). Similarly if conditioning all low physical past including visible prefix latent coordinates, prefix conditional kernel then depends only on low history and independent detector noise; residual joint prefix/suffix covariance is entirely between such histories. This is a tower decomposition, not a smallness assertion. For arbitrary high-dependent nonlinear reached F,G, independent conditional copy gives |Cov_π(F,G)|≤.5 (E_{π⊗π}|F(H)−F(H')|² E|G(H)−G(H')|²)^1/2. Conditional V trace only prices this if actual high directional Lipschitz/interpolation is controlled (e.g. suitable quantitative gradient along conditional copied segment, not simply stationary L² endpoint gradients). Pointwise high tangent contraction pays homogeneous propagation, but true low feedback through cross-block Db remains; no transfer from passive conditional Gibbs gap.

For actual full-movie C_o signed difference, exact sufficient debt is combined conditional hidden predictor covariance after removing measured polynomial component, plus between-low-history mean covariance and real reverse/forward mismatch in gains. The gain estimate above gives one actual high-to-low innovation component, but no full p_BJ_B relative or Gate D result. Same original fixed drive, no physical integrations.
