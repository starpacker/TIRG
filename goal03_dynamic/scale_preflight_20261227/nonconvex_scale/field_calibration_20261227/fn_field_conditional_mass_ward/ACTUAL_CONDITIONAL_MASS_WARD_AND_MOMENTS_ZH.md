# 真实条件高壳质量 Ward 与低模高矩：去掉共同 renormalized drift，不靠被动 gap

原实际 fixed-drive 3D Galerkin，K_q=9|q|², u=R/3,g²=3/(2500R), r may be negative and scales O(R²). 与 fn_history_rg_block/ACTUAL_UV_BRACKET_TIME_CORRECTOR_ZH.md 和实际低 Fourier 模径向 drift moment criterion 相接。本次无新增物理积分、不使用 Gaussian/Wick steady、不把物理校准视作精确分布。

## 1. 真条件高热质量的 stationary current Ward

设低 mode k 固定且低于固定 fractional shell H={ηR≤|q|≤R}。高壳对称权 w_q∈[0,1]（可用 I_k 的 symmetrized pair weights）；Z_I=Σw_q |X_q|², A_I=Σw_q |X_q|²/K_q, C_I=Σ w_q Re(bar X_q(Pφ³)_q)/K_q, U_I active quadratic analog. 原 actual generator exact LA_I=2 Ksum−2 Z_I−2r A_I−u C_I/3+2g U_I, Ksum=Σ w/K. Define μ_Z=Eρ Z(total), r_eff=r+u μ_Z/2, C_I°=C_I−3μ_Z A_I,
 T_I=Z_I+r_eff A_I+(u/6)C_I°−g U_I,
 so LA_I=2(Ksum−T_I), E T_I=Ksum.

Actual L=−A_ρ+v∇ with div(ρ v)=0. For any low-only F, Γ(A_I,F)=0 pointwise, and stationary Dirichlet/skew integration gives
 **Cov(T_I,F)=½ E[A_I v·∇F].**
This is stronger than a generic mixed moment identity using L F: all large low symmetric drift (including renormalized mass and cubic potential) cancels exactly. No independent source of A_I covariance from that drift. The actual pure current remains.

For single nonzero Fourier complex coordinate x=X_k, S=|x|², v_S=v·∇ S=2 Re(bar x v_k), Γ(S,S)=2S in actual complex normalization. ρ marginal on S has smooth density p(S). Weighted solenoidality gives E[v_S f′(S)]=0 for all compact smooth f, and radial boundary/no source flux implies **E[v_S|S]=0** a.e. (constant flux distribution on positive half-line must vanish by finite integrability; equivalently tests smooth near origin and bounded across infinity). Consequently
 **Cov(T_I,F(S))=½ E[(A_I−E[A_I|S]) v_S F′(S)]**,
 equivalently in radial distributions
 **E[T_I|S=s]=Ksum−(1/(2p(s)))∂_s[p(s) E[(A_I−E[A_I|S])v_S|S=s]].**
At true passive equilibrium (even at nonconvex finite R), v=0, so this *combined* high conditional thermal quantity is exactly independent of low S. At actual active drive it is precisely high A/current covariance plus the centered thermal/active terms defining T_I, not the unconditional temperature/energy calibration. The marginal current conditional mean being zero does not null the covariance.

### Actual quantitative physical coefficient

For any radial F the above gives true relative low Dirichlet bound
 |Cov(T_I,F)| ≤ (1/2)[E (E[(A_I−E[A_I|S])v_S|S])²/(2S)]^(1/2) sqrt(E 2S(F′)²)
 ≤ (1/√2)|| (A_I−E[A_I|S]) v_k||₂ sqrt(E Γ(F,F)).
Can center A_I by any constant or function of S. An alternative stronger high-frequency coefficient uses actual stationary Dirichlet current row: T=v∇, ||·||_-1 against actual E||∇ψ||². Since E TF=0,
 |Cov(T_I,F)|≤½ sqrt(E||∇A_I||²) ||TF||_-1.
With true radial bound EZ≤16R (actual family),
 E||∇A_I||²=4 Σ w² S_q/K_q²≤64/(81η⁴) R^-3,
 hence **|Cov(T_I,F)|≤(4/(9η²))R^-3/2 ||TF||_-1.**
After multiplication by physical u/2 (high mass contribution in low effective drift), coefficient is **(2/(27η²))R^-1/2**. This is a strictly decaying actual high-shell prefactor independent of any field/shell Poincaré and valid for every fixed low test F with finite current dual. This is nontrivial conditional-mass progress, but not a complete normalized-mass bound: actual signed low current H^-1 row must be appropriately controlled (and F's normalization may vary). A total EPR bound E||v||²=O(R⁵) yields only ||TF||_-1≤||F v||₂=O(R^2.5) for bounded F, then raw Cov upper O(R), not o(1). Do not replace actual row by Gaussian or reference Hodge bound.

For C_I° and U_I the already proved polynomial second correctors have actual ∇Ψ_C L²=O(R^-1), ∇Ψ_U L²=O(R^-1/4). Their covariance with any low F through LΨ can similarly be separated as E∇Ψ·∇F + E Ψ TF and priced using those derivative norms and TF H^-1, but the true conditional quartic/active feedback and thermal trace remain; no inference they vanish. This identifies exactly why singular low damping is no longer needed for the kinetic part, but does not finish the conditional mass derivative.

## 2. Actual moment recurrence that needs less than pointwise log-concavity

Write φ=x e_k+bar x e_-k+y, y excludes ±k, Z_y=||y||² and P=E S. True stationary radial flux gives p′(S)=−λ(S)p(S) with λ(S)=−E[Re(bar x b_k)|S]/S. Actual projection at x=t real (translation) is
 λ(t²)=K_k+r+(u/2)[t²+ E(Z_y+Re(y²)_{2k}+t Re y_{3k}|t)]
      +(u/(6t))E[Re(y³)_k|t]−g[4K_k E(Re y_{2k}|t)+(1/t)E(Re(|∇y|²)_k|t)].
This identity is purely polynomial actual generator and not a closure. Define m_k=K_k+r+(u/2)E Z_y=K_k+r_eff−uP (since Z=2S+Z_y). Then λ=m_k+(u/2)S+δ(S) with
 δ(S)=(u/2)(E[Z_y|S]−EZ_y)+(u/2)E[Re(y²)_{2k}+sqrt(S) Re y_{3k}|S]
       +u/(6sqrt(S)) E[Re(y³)_k|S]−g[4K_k E Re y_{2k}|S+ E Re(|∇y|²)_k|S/sqrt(S)].
The physically important high conditional mass is only one term in δ. Actual stationary Itô (2S f″+(2−2Sλ) f′) yields exact for integer n≥1:
 **n E S^{n−1}=m_k E S^n+(u/2)E S^{n+1}+E[δ(S) S^n].**
No pointwise logarithmic derivative monotonicity needed. Sufficient *weaker directional moment condition* for each fixed n:
 −E[δ S^n] ≤ θ(u/2) E S^{n+1}+C_n uP E S^n, θ<1 fixed, C_n=R^{o(1)},
 m_k≥−C u P, and uP²≥c>0 (or suitable independent subpower lower).
Then M_n=E (S/P)^n obeys
 **M_{n+1}≤[2(C+C_n)/(1−θ)] M_n+[2n/((1−θ)uP²)] M_{n−1}.**
Starting M_0=M_1=1, each fixed moment is subpower (uniform if C_n uniform). This condition needs only signed stationary moment residuals, not unweighted conditional negative slope or global log-concavity. The high conditional mass term in E δ S^n is covariance of Z_y and S^n; section1 removes low symmetric drift from its high shell T_I part and supplies an exact decaying relative Dirichlet coefficient. Full Z_y also includes low and intermediate shells; no implicit omission. True phase/counterterms and current row not presently paid. Physical covariance/ξ calibration may aim at bounded P, but independent actual P and r_eff scale must be established, not inferred from a few old static roots or hypothesized critical exponent. This weaker moment condition is not asserted satisfied.

## 3. Explicit actual Fourier drift obstruction to scalar thermal calibration sufficiency

For fixed k=(1,0,0), low x=t real >0, choose high p=(0,n,0), q=(0,0,n), l=(1,−n,−n), n≈.6R, all retained and higher than η=.5. Let y have exactly these three conjugate mode pairs, each amplitude A=sqrt(R/6), and choose l phase either 0 or π. The other two amplitudes real positive. True legal Fourier states, both Z_y=R and same each modal power, high shell power and every diagonal weighted A_I. For these configurations all y_{2k}, y_{3k}, (y²)_{2k} and (|∇y|²)_k vanish (check x components; pair with l cannot cancel both transverse coordinates).
The cubic charge (y³)_k=±6A³: exactly ordered permutations of p,q,l contribute; conjugate triangle yields −k. Thus actual instantaneous radial low drift −Re(bar x b_k)/S at fixed x differs between the two states by
 **2u A³/t = Θ(R^(5/2)/t).**
No change of scalar high mass or low amplitude; active quadratic term here zero in both states. Both total Z=R+2t² and quartic growth O(R²) obey the previously protected moment-growth orders. Quartic values need not exactly equal (low×cubic sign term O(tR^1.5)), so do not claim equality of all actual Ward correlations. The configurations are NOT actual stationary states and do not establish failure of conditional expectation in the true invariant law. They rigorously show why conditioning on high mass and matching scalar effective mass/powers alone cannot determine low drift; a genuine physical phase-correlation estimate is needed.

## 4. Audit status

The exact conditional current Ward supplies a new decaying high-shell relative coefficient R^-3/2 (mass weighted R^-1/2) and removes the large low symmetric drift at actual nonconvex scales. The moment recurrence gives a strictly weaker, physically explicit sufficiency than requiring everywhere increasing conditional effective mass. The actual true low conditional current inverse and centered quartic/phase feedback are not established at the required scale; no uniform white higher-moment hypothesis, independent p_R matching or K_* ratio proven. No new numerical integration or confirmation. Gate D remains open.

### Explicit n=1/2 fee failure (not a lower bound on actual error)

Use the true available radial/thermal moments EZ^j=O(R^j), E Q^{3/2}=O(R³) (Q=∫φ⁴). Since y removes only fixed real cosine/sine components, ||y||₄≤||φ||₄+C√S, so E Q_y^{3/2}=O(R³). In the n=1 stationary identity, unpriced phase cubic term obeys only
 (u/6)|E sqrt(S) Re(y³)_k| ≤ (u/6) sqrt(P) sqrt(E Q_y^{3/2}) = O(R^(5/2) sqrt(P)).
This is far larger than O(u P²)=O(R P²) needed to prove M_2 bounded if the independently desired P≈1 is used. n=2 similarly costs at most O(R^(5/2) sqrt(E S³)) while desired absorptive leading term u E S³ would only be O(R P³) under the goal normalized moment regime. This is a circular absolute fee, not evidence the signed term actually large. Even after our exact shared-drift cancellation in the high T_I Ward, this phase term has not been paid. The centered high conditional quartic/active terms and low/intermediate shell current remain separately unpaid. m_k≥−C u P and uP²≳1 are explicit sufficient conditions in the recurrence, not established by current finite-root calibration. Passive equilibrium exact constancy is of **conditional T_I**, not of scalar high Z_I or its derivative: nonzero centered feedback terms can remain even when current term is zero.
