# Actual M1 detector tail: growing virial without bare mass or m₂, and two exact conditional quartic squares

Original continuous active stationary M1, actual fixed sign σ, hard Fourier cutoff K=9|k|², u=R/3, g²=.0012/R, |r_R|≤C R², H=0. No acquisition, simulation, Gaussian stationary substitution or changed critical family. This is an independent tail lane for TV→H/KL, not a new physical Gate D certificate.

## 1. A single growing moment and a mass-free exact virial

Take a fixed nonzero observed complex Fourier mode X_k with real sine/cosine engineering noises √2 dB, X=(q₁+iq₂)/√2. S=|X_k|², true stationary radial density w(S), and P>0 the actual power normalization. One can use P=E S, or independently fixed original detector power ν (then keep m₁=ES/P explicit). Let x=S/P and p(x)=P w(Px); m_j=E x^j. Translation and true stationary radial flux give

  w'(S)=−λ(S)w(S),    λ(S)=−E[Re(conj X_k b_k)|S]/S,
  p'(x)=−Λ(x)p(x),   Λ=P λ(Px).

At each finite box, smooth positive marginal density of the two real coordinates is regular at zero and polynomial force moments finite. Therefore integration by parts (or truncated powers) gives exactly

  E[x^j Λ(x)]=j m_{j−1} (j≥1),   **E Λ(x)=p(0)≥0 (j=0)**.

The j=0 boundary is important. The conditional 1/√S polynomial force is integrable at each finite R: near S=0 the two-real-dimensional smooth marginal is bounded, hence E S^{−q/2} finite for q<2, and polynomial force moments permit Hölder with conjugate exponent >2. At large S all fixed-R tails are confining. Equivalently integrate p' from zero to infinity; p(∞)=0 under that integrability. No claim p(0) is bounded uniformly R.

Write Λ=P(K_k+r)+α x+T(x), with α>0 a retained direct quartic coefficient and T the actual remaining conditional force. Subtract j=0 times m_j from j≥1:

  **α(m_{j+1}−m₁ m_j)+E[(x^j−m_j)T(x)]
     = j m_{j−1}−p(0)m_j.**

This eliminates both the bare mass and the need for separately proved m₂. It improves the j=1 subtraction (which would contain α m₂ m_j). Suppose the actual jointly signed remainder obeys, for j=n−1 and n=ceil(log R),

  E[(x^j−m_j)T(x)] ≥ −δ α m_{j+1}−β_R m_j−γ_R m_{j−1},    δ<1, β_R,γ_R≥0.

With y=||x||_{j+1}, positivity of p(0), and monotonicity of L^p norms, we obtain

  **(1−δ)α y² ≤ (α m₁+β_R)y+j+γ_R.**

Hence m₁+β_R/α+sqrt((j+γ_R)/α)=o(log R) suffices for y=o(log R). For P=ES, m₁=1. In exact detector whitening P=ν, do not replace m₁ by 1 unless independently established; a subpower SNR conversion alone does not imply the growing moment condition.

This weighted centered drift criterion is weaker than requiring pointwise normalized restoring positivity for every x above a moving threshold. If n=ceil(log R), y=o(log R) implies for every fixed a>0,

  Pr(x>a log R)≤(y/(a log R))^n=R^{−ω(1)}.

For the fixed-dimensional actual movie squared norm in original detector units use Minkowski over its finite modes and frames, with stationarity, no cross-time independence. At finite target exponent A and cutoff a fixed in the TV→H converter, y/(a log R)≤e^{−A} suffices for that tail exponent. This is the Dreamer's growing-moment criterion and its strengthened j=0 version; it does not by itself establish physical normalized tails.

## 2. First new exact charge-matched quartic square: retain 75% of direct self quartic

Fix the true phase X_k=t>0 by a spatial translation (k≠0), φ=2t c+y, c=cos(k·r), y excludes ±k. Let B=c²−1/2, Z_y=∫y², Q4_y=∫y⁴, and Θ=yc+tB. Orthogonality ∫yc=0, ||B||²=1/8, and cos3θ=4c³−3c imply

  Z_y+Re(y²)_{2k}=2||yc||²,
  t Re y_{3k}=4t∫yc B,
  **S+Z_y+Re(y²)_{2k}+t Re y_{3k} = (3/4)S+2||Θ||².**

All terms are exact for original hard cutoff, with out-of-cutoff coefficients zero. No missing high harmonics are reconstructed. Thus the fixed-charge hidden quadratic mass and phase-matched linear y_3k term form a nonnegative square with only one quarter of the direct S coefficient sacrificed. This is stronger than separate signed Cauchy estimates on y_3k.

The true conditional radial drift formula from fn_history_low_mode_moments is now

  Λ(x)=P(K_k+r)+α x+
      P E[u||Θ||²+(F_y/t)−4σg K_k Re y_{2k}|x],
  **α=3uP²/8**, F_y=(u/6)Re(y³)_k−σg Re(|∇y|²)_k.

Set the bracket to T(x) in the **mass-free j=0 identity** in §1. This is the precise physical centered drift ledger. F_y is the low-k force of the complementary field at X_k=0, not a Gaussian surrogate. The t-dependent square is geometrically nonnegative, but its change under the x^j tilt is not signed by pointwise positivity; Cov(x^j,||Θ||²) can be negative. The actual needed signed quantity is

  P{u Cov(x^j,||Θ||²)+Cov(x^j,F_y/t)
                  −4σg K_k Cov(x^j,Re y_{2k})}.

For R→∞, even when uP² is large, the required lower bound must absorb only part of α m_{j+1} and leave β_R and γ_R small on the α scale. No unconditional mass calibration or positivity of the uncentered square implies that.

An equivalent tilted ratio equation uses r_j=m_{j+1}/m_j (r_{j-1}=m_j/m_{j−1}) and E_j(·)=E[x^j·]/m_j:

  α(r_j−m₁)+E_j T−E T = j/r_{j−1}−p(0).

The actual high conditional susceptibility is therefore a difference of true tilted means rather than a derivative of the whole conditional law. This makes the physical missing estimate explicit without introducing moment order 2j.

## 3. Second exact square and an entirely paid, but only coarse, growing-moment bound

For t>0,

  Re(y³)_k = ∫ y² Θ − t∫ y² B.

Thus **before conditional averaging**

  Λ_inst/P = K_k+r+(3u/8)S
            +u||Θ+y²/(12t)||² −u Q4_y/(144 S) −(u/6)∫ y² B
            −σg[4K_k Re y_{2k} + Re(|∇y|²)_k/t].

The large cubic residual is now encoded by another positive square and explicit lower-charge penalties; this completion is singular at t=0 and is used only with j≥1, not the j=0 boundary.

From B∈[−1/2,1/2], fixed K_k and |r|≤CR², use exact cutoff derivative energy |Re(|∇y|²)_k|≤∫|∇y|²≤9R² Z_y, and |Re y_{2k}|≤√Z_y. Since g²=.0012/R, apply Young to the active tail term:

  P|g| 9R² Z_y/t ≤ C R^(3/2) sqrt(P) Z_y/sqrt(x)
                  ≤ C R² P+C R Z_y²/x.
  
Together with Z_y²≤Q4_y, this gives a true instantaneous lower bound

  **Λ_inst ≥ α x−C R²P−C RP Z_y−C R Q4_y/x.**

No high conditional Gibbs, mode independence, sign assumptions about mass renormalization or cancellations of active drift. Conditional expectation gives the same lower for Λ with the appropriate conditional energy terms.

The new actual volume exponential tail of Q4/R² proved by root now pays both ordinary and logarithmically growing weighted energy moments. Indeed t²=S≤Z/2≤Q4^(1/2)/2, and removing only the two fixed Fourier coordinates gives ||y||₄ ≤ ||φ||₄+2t||c||₄≤C||φ||₄. Hence Q4_y≤C Q4. Put ℚ=Q4/R². For 0≤ℓ≤C log R and fixed a≥0, ℚ has a stationary upper tail ≤C exp[−cR³(ℚ−C_*)]. For any constant safe q_*>C_*,

  E[x^ℓ ℚ^a 1_{ ℚ>q_*}] ≤ (C R/P)^ℓ E[ℚ^(ℓ/2+a) 1_{ ℚ>q_*}]
                                  ≤exp[−c'R³].

The polynomial factor in the tail integral and (R/P)^ℓ are absorbed since P has finite-power lower (previous actual score bound at the original engineering scale), ℓ=O(logR). If P=ES, m_ℓ≥1 for ℓ≥1 and m_0=1. If P is detector noise power with m₁ finite-power lower, Jensen m_ℓ≥m₁^ℓ suffices for the same exponential negligibility on integer ℓ. Therefore uniformly for all such integer tilts,

  E[x^ℓ Z_y]≤C R m_ℓ,   E[x^ℓ Q4_y]≤C R² m_ℓ.

Putting these in the direct stationary j≥1 virial yields

  **α m_{j+1} ≤ C R²P m_j+(j+C R³)m_{j−1}.**
  
By monotonicity of L^p moments,

  α ||x||_{j+1}² ≤ C R²P ||x||_{j+1}+j+C R³.

Since α=R P²/8, for j=O(logR),

  **||x||_{j+1} ≤ C R/P.**

This bound is now derived directly in the **actual projected signed drift** at the growing moment with the quartic/active expenses fully priced. It is nevertheless only the old physical full-field radial scale. At a desired near-constant detector power it is far too large to be o(log R). It establishes why pointwise quartic-energy concentration and even the nonnegative completed square cannot certify the required critical normalized tail by absolute estimates. The obstruction is actual signed redistribution of conditional hidden energy and low-charge forcing, not insufficient global moments.

## 4. Existing high conditional current Ward: growing tilt price and exact remaining debt

The true high thermal Ward in fn_field_conditional_mass_ward has Cov(T_I,F(S))=(1/2) E[(A_I−E[A_I|S])v_S F'(S)], with A_I diagonal inverse kinetic high power, v_S=2Re(conj X_k v_k) actual stationary current, not drift. For F=x^j, normalize by m_j:

  **Cov(T_I,x^j)/m_j = j/(2P) E_j[x^(−1)(A_I−E[A_I|x])v_S].**

This is a signed actual conditional mass response in the growing tilt. A generic L² Dirichlet bound on F invokes m_{2j−1}, outside the one-growing-moment target. Instead the exact tilt exposes the sufficient weighted estimate

  |Cov(T_I,x^j)|/m_j ≤ j/sqrt(P)
      sqrt(E_j[x^(−1)(A_I−E[A_I|x])² |v_k|²]),

with the last expression directly in true tilted measure, Cauchy no moment doubling. The global energy tail can bound weighted moments of A_I=O(R^-2 Z) but not the correlated fixed-charge current row, nor centered cubic/active correctors in T_I. Do not claim blanket A_I=O(R^-1) pointwise under all x; conditional expectation can have rare tails. This Ward is useful only after a genuinely weighted direction-specific current and remainder bound. A force-action bound on ||b||² is not an estimate on v_k or the conditional correlation.

For the low active harmonic alone, |P g K_k Re y_{2k}| weights are ≤C P at all above tilts by the radial moment bound: this particular row has cost β~P and β/α~1/(RP). It would be acceptable if RP is large enough (e.g. independently proved P≫1/(R logR)); that does not address F_y/t or the tilted positive-square susceptibility.

## 5. Source-specific tail remains distinct

For signed latent variation |ν|≤μ supported on the actual physical movie, the volume tail trims the original full-field exceptional energy event superpolynomially even under log R powers. It gives only the coarse source-side bound (single amplitude)

  ||x||_{L^n(|ν|)}≤C(R/P)|ν|^(1/n)+exp(−c R³/n),

where the norm is the integral norm of |ν|, not normalized by its small mass. A polynomial mass t changes t^(1/n) by a constant, not a new asymptotic power; thus this does not produce o(logR) either. Actual forward/reverse single-frame signed marginal cancellation is not total-variation cancellation on restricted whole-movie tails. Need actual signed-source localization in the normalized observed amplitudes, or payment of the centered drift ledger above. Small-ball and true full signed TV hypotheses of TV→H remain separate.

**Status:** exact j=0 mass-free criterion, two physical quartic square completions, logarithmic-tilt envelope and explicit failure scale are established. The critical weighted signed susceptibility and low-charge hidden forcing are not paid, and no normalized detector exponential/growing-tail theorem or Gate D pass is claimed. No new physical acquisitions or confirmation.
