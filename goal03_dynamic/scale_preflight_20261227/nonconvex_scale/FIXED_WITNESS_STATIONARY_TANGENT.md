# Targeted stationary weak witness: exact initial-density cancellation, OU controls and static Stein

Original R3 fixed physical continuous stationary model, camera A frozen observed Wick witness. Hidden constant coordinate c=41.2 is purely a representation, not a physical external-field change. No new critical-field branch, finite-g KL or scale claim.

## 1. Exact conditional stationary weak expansion and cancellation

In centered coordinate, physical drift is B0+g b_c+g² c2+O(g³), b_c=b+c DB0 e0, c2=∇f2=−c²X/2, f2=−c²||X||²/4. Let u(x)=E_0 φ(C)|X0=x, and u_B,u_2 be first and second (coefficient, not second derivative) of physical finite-duration conditional movie test with this fixed initial x. Stationary density coefficients relative passive μ: first h_c=h+cB00, second k_c=tilde ell_c+f2+h_c²/2+constant. Because φ is reversal odd, passive Eφ=0. Camera A sign equality removes first order, so signed coefficient
    E[S φ] = 2 A2,  A2 = E_mu[k_c u + h_c u_B + u_2].
This is equivalent to previous martingale/half-density formulas but evaluates conditional active movie deformations without full-path score. Conditional tangent dynamics v'=DB0 v+b_c, w'=DB0 w+(1/2)D²B0[v,v]+Db_c v+c2 with zero initial, and φ1=Dφ v, φ2=Dφ w+(1/2)D²φ[v,v]. Initial score and tangent quantities are distinct.

There is a sharper exact stationary-error cancellation. Choose hbar_c, ellbar_c, kbar=ellbar_c+f2+hbar_c²/2 (constant immaterial), abar=b_c−∇hbar_c, jbar=hbar_c abar=∇ellbar_c+δμF+Rellbar. Let ε=h_c−hbar_c. For ψ=(−L)^−1 u,
    A2−Abar2 = E[Rellbar·∇ψ] + E[ε (b_c·∇ψ+u_B)],
    Abar2=E[kbar u+hbar_c u_B+u_2].
Proof: E[(ell_c−ellbar_c)u]=E[(h_c a−jbar+Rellbar)·∇ψ]; subtract stationary hbar product, use h_c a=h_c b_c−(1/2)∇h_c² and integration by parts. The entire quadratic ε² and hbar_c ε from the initial density k error cancel, not merely bounded. Hence use **L2 first gradient projection** and targeted multiplier, no mandatory L4 ε² penalty for this stationary-witness formulation.

For fixed ψbar and rψ=u+Lψbar:
    A2−Abar2−E[Rellbar·∇ψbar]
      = E[ε M] + E[(Rellbar+ε b_c)·∇(ψ−ψbar)],
    M=b_c·∇ψbar+u_B.
The latter ≤ (||Rellbar||₂+||ε b_c||₂)||rψ||₂/√λ. Use cap product pricing on ε b_c (earlier report). A further passive dual shortcut (credit internal independent mathematical check): with any χ approximating (−L)^−1 M0 and known first Hodge R1,
    E[ε M0] = E[R1·∇χ] + E[ε(M0−μM0+Lχ)].
Prove by weak gradient projection ∇ε=Projgrad R1 and mean-zero ε. Odd M0 has μ mean zero exactly at passive parity.

## 2. Exact OU first and second conditional active response

Use auxiliary q=2.974+K matching frozen observed Wick reference. Original b_c is quadratic, with Gaussian Wick rank2 coefficients (K_p+K_q−K_k−c)/2 for p+q=k, plus uniform constant ∑(K−c/2)/q−c. First conditional response under reference OU is built with analytic time-integrals and Wick contractions exactly as first passive C response, changing block to rank2; 571 nonzero raw-Wick words before expansion, 779 raw. Independent direct Gaussian conditional moment quadrature agrees 4.24e−20. On seed632 n192 actual passive fields u_B^OU RMS9.325e−5; targeted combination b_c·∇ψbar+u_B^OU RMS9.318e−5. No claim the OU response equals physical passive.

The general polynomial propagation computes both first and second conditional response for OU+g b_c+g²c2. Write B=b_c·∇, Q=c2·∇. On Wick word w, λ_w=Σq, P0(t)W=e^(−λ_w t)W. B action: differentiate each coordinate then multiply rank2/constant b_c Wick block, with exact cross contractions; Q action linear with contractions. For each interval,
    P1(t)W_w=∑_v B_vw I1(λ_v,λ_w) W_v,
    P2(t)W_w=∑_v Q_vw I1(λ_v,λ_w)W_v
              +∑_(u,v) B_uv B_vw I2(λ_u,λ_v,λ_w) W_u,
where I1 and I2 are one/two time-ordered exponential convolutions. Backward polynomial propagation interleaves these with raw detector-averaged observation factors; Wick multiplication by one x is exact recurrence. This handles two insertions within one interval and across different frames. 30 frozen time patterns reduce to 57 distinct raw monomial time factors including Wick subtractions; coefficient count at orders0/1/2 is 8/779/49860. Independent zeroth/first validation vs previous exact OU conditional and active response errors1.09e−19/2.17e−19. All I2 values independently checked by positive series
    I2=e^(−m t)t²∑_(n≥0) h_n((m−a)t,(m−b)t,(m−c)t)/(n+2)!,
m=max(a,b,c), one argument zero, h_n=x h_(n−1)+y^n. Stable no near-degenerate division. Numerical reference coefficients are explicit, not learned; second integrals floating and not outward certified. Code fixed_witness_ou_second_operator.py, audit fixed_witness_ou_operator.py. Compressed polynomial raw coefficients archived.

## 3. Physical conditional deformation pilot; no resolved sign

Actual original passive Gibbs initial draws seed631 n128; g_test ±.002/±.001 in exactly shifted-coordinate version of original physical drift (no external field). Common passive Brownian increments, conditional initial x fixed, 5 arms, paired numerical h=.001/.0005. Symmetric/Richardson finite-g derivative of actual fixed camera conditional statistic; detector analytically eliminated. Initial scores hbar and ellbar from improved physical Hodge trial plus exact leading correction/previous gradient residual fit. g_test is numerical derivative parameter, not new physical steady simulation. kbar expectation constant centered empirically initially; subsequent analysis applies n/(n−1) covariance correction, because using same sample mean introduces finite-sample factor when Eφ=0. Final static independent estimator freezes offset from historical sample.

u estimated by analytic OU+passive Duhamel plus shared trajectory tangent residual. Fine signed 2Abar2 point−2.70e−4±8.58e−4 SE, unresolved sign. Richardson first/second differential RMS 1.71e−8/2.33e−7; coarse/fine signed paired difference−2.10e−6±7.27e−6. Raw uncorrected k φ0 variance much larger. No valid weak coefficient or finite-g result.

Replay same innovations of physical pilot without new physical acquisitions using auxiliary OU first+second tangent:
    v_next=a v+β[b_c(U)+b_c(U_next)],
    w_next=a w+β[Db_c(U)v+Db_c(U_next)v_next+c2(U)+c2(U_next)].
Replace pathwise φ1/φ2 by physical-minus-OU tangent plus exact OU conditional polynomial. Conditional OU reference polynomial removes variance; numerical tangent needs paired refinement for bias. Fine combined point−4.562e−4±5.346e−4, still unresolved. **Static part** −4.980e−4±5.338e−4 dominates; **dynamic correction** +4.172e−5±1.674e−5, paired step change+1.168e−6±5.17e−7 diagnostic. Thus avoid scaling costly physical trajectories: static estimate is now the primary noise source. Raw physical and replay NPZ archived. 

## 4. Independent static Stein control and negative radial-only extension

Static control T=2[kbar(uγ+u1)+hbar_c u_B^OU+u_2^OU]. All moment evaluations are under actual physical passive μ. Fix kbar constant from previous independent seed631 (−1426.2455), and use new Gibbs sample seed634 n384. With ψbar=ψ0+ψ1 as above, χ=(-Lγ)^−1 u_B^OU (odd, γ mean0), ξ=(-Lγ)^−1(u_2^OU−γu_2^OU), and C=B0−Bγ, exact stationary integration by parts gives the alternate estimator
    T_stein = 2[∇kbar·∇ψbar + kbar(γ source + C·∇ψ1)
                + ∇hbar_c·∇χ + hbar_c C·∇χ
                + γu_2^OU + C·∇ξ].
Each equality holds for the frozen approximate h/ell too; it changes estimator, not actual h error. γ constant for u2 ≈−1.65738e−6. Independent raw static mean−3.624e−4±4.158e−4 nominal SE, Stein mean+3.376e−6±7.682e−5. Same held variance improves about 29.3× (SE5.41×), but combined sign unresolved. Approximate independent static+earlier dynamic point ~4.51e−5 ±7.86e−5 (naive combined SE only; **not** a certificate or rigorous confidence interval). Do not claim actual physical coefficient positive.

Extra radial-only exact Stein control of −c² X·∇ψbar/2 reduces its individual RMS2.569e−4→2.154e−5 yet worsens total held SE7.682e−5→8.015e−5 on reused seed634; preserve negative. Joint cancellation among static terms matters. No further raw physical movie sampling until static strategy improves.

## 5. Linear stationary first-score fee: actual physical static shortcut

M0=b_c·∇ψ0+u_B^OU is an explicit odd Wick polynomial; take χ0=(-Lγ)^−1 M0, exact mean zero and diagonal Wick resolvent. For actual ψbar=ψ0+ψ1 and physical u_B,
    M+Lχ0 = C·∇χ0 + b_c·∇ψ1 + (u_B−u_B^OU).
Use Hodge R1 and static correction identity in section1. Seed635 new independent 192 actual passive fields: M0 RMS8.544e−5, C∇χ0 RMS3.511e−6, after adding ψ1 drift derivative RMS6.196e−6 (known part, physical u_B difference not certified). Static signed correction E[R1·∇χ0] point−1.060e−7±5.233e−8 nominal SE, RMS7.309e−7. Earlier empirical L2 gradient residual .11 times the known remainder would be ~6.8e−7, rather than ~1e−5. This is a promising targeted certificate budget but all μ moment enclosures still needed. The conditional physical-minus-OU first derivative can be addressed by a mixed passive/active Duhamel term or exact corresponding paired tangent. No external source changed.

All 5,009 actual second OU propagator time kernels replayed against independent positive exponential convolution series; maximum absolute6.78e−20, relative1.77e−15, max dimensionless rate spread4.7032. This confirms numerical quadrature, not interval certificate. Next: fit joint **static** control on actual Gibbs (not camera target), price residual moments, potentially derive mixed Duhamel for physical first derivative. Finite g and matched scale remain unpriced. 
