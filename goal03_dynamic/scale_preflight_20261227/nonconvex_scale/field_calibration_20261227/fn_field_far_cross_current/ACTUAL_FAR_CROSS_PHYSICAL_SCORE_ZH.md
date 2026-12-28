# Actual far cross Hodge 与物理纯 J²：真 passive tangent / nonperturbative anchor 的有号源审计

原 M1 工程 X coordinate D=1, actual fixed physical drive and frozen h=.004. No new physical integration, no confirmation. This is not a proof of population finite-drive sign or Gate D.

## 1. Independent high-high low-transfer audit

tirg_high_high_low_transfer_current/REPORT_ZH.md correct: smooth transfer cutoff L=R^α, full spatial heat on retained field L∞ contractive (not sharp ball multiplier), low Nikolskii L^{3/4} times derivative L, high receiver gradient R, denominator heat integral O(R^-2). With g_R√R bounded, true B_HH low transfer primitive ≤C||ψ||4 R^-1+7α/4, α<4/7. Actual P_t and D_t reached gradient tails allow weighted localization. This is physical polynomial primitive only, not full Va.

For complementary high transfer, take retained i=(R,0,0), a=(floor(R/2),0,0), k=i−a≈R/2. Triangle all retained, high spectral coefficient |K_i−K_a|/(K_i+K_a+K_k+3m) stays O(1) for m bounded. A deterministic unit-amplitude normalized ψ sinusoid at k has all Q4 moments and |g_R X_k| order 1; hence no generic decay of far B block op norm from Q4/translation alone. Random translate field to maintain translation invariance if desired. This is not actual stationary distribution; it identifies absence of operator-level algebraic cancellation. True reached direction may still attenuate.

## 2. All mesoscopic-low / high block: exact thermal-gradient leading operator and small remainder

Let H have K_i≥cR², L low |a|≤R^α, 0≤α<1, m positive bounded reference. Off-diagonal B_ia=2g_R(K_a−K_i)X_{i−a}/D_ia, D_ia=K_i+K_a+K_{i−a}+3m. Exact
 B_ia + g_R X_{i−a} = g_R [4K_a−18 i·a+3m]X_{i−a}/D_ia
                         =g_R [2K_a−18(i−a)·a+3m]X_{i−a}/D_ia.
In heat integral, numerator operator P_H[2M_{X_t} K_L +18∇X_t·∇_L +3m M_{X_t}]P_L, X_t=e^-tK X. Bounds using low Nikolskii L^{3/4}, low derivatives L, global smooth-band Bernstein ||∇X_t||4≤C R||X||4, heat on full spatial L4 contractive:
 op numerator ≤C ||X||4 [L^{11/4}+R L^{7/4}+m L^{3/4}].
High heat denominator R^-2 gives
 **||B_HL+g_R P_H M_X P_L||op≤C||ψ||4 R^-1+7α/4**,
for α<4/7 positive power, as for low transfer HH. Applies to all low modes in L, not only initial camera support. Typical localization plus actual reached gradient energy/tails gives same relative form power; leading operator itself can be O(L^{3/4}||ψ||4), no decay.

Exact leading operator -g_R P_H M_X P_L v_L = -g_R Σ_a v_a ∇_H E_a(X), E_a=(P_ret X²)_a/2 thermal coordinate. For general actual reached u,v, leading antisym form (up to primitive orientation)
 -g_R E Σ_a [∂_a v ∇_H u−∂_a u∇_H v]·∇_H E_a.
High integration by parts gives
 g_R E Σ_a[(u∂_a v−v∂_a u) S_H E_a]/D
 +g_R E Σ_a[u∇_H∂_a v−v∇_H∂_a u]·∇_H E_a.
First term kinetic/conditional score and second mixed Hessian. For one input truly low-only, one mixed Hessian absent; for actual D_s f and P_tg propagated through full field, neither absent. Full antisym derivative of W=u∇v−v∇u indeed cancels Hessians if high and low IBP combined, regenerating exact full coexact primitive, not eliminating leading contribution. A reversible coordinate/mobility change yields symmetric diffusion matrix, cannot alone cancel this antisymmetric cross form; original camera kept unchanged. No assumption of unproved mixed Hessian control.

## 3. Exact far kinetic source and true score residual

Choose codifferential orientation δρ B_i=Σ_j (∂_j B_ij+B_ij∂_j logρ). Then δρ B divergence-free, δρ_s B=δγ B+B∇log(ρ_s/γ). For reached W, let W_s=Π_sol^{ρ_s} W. Each antisymmetric sub-block B_block separately has divergence-free δρ_s. Exact
 <δρ_s B_block,W>−<B_block ∇log(ρ_s/γ),W_s>=<δγ B_block,W_s>.
Thus score cancellation restores kinetic polynomial reference velocity; not small by high derivative damping. Projection W_s may itself contain high legs, so cannot replace W_s by raw finite camera gradient.

For low a nonzero and both j,k=a−j high retained, let q_j=K_j+m, h(a,j)=2g_R(K_j−K_a)/(K_a+K_j+K_k+3m). Pairing high partners yields exact
 q_j h(a,j)+q_k h(a,k)
 =g_R[S−(3K_a+m)+((K_j−K_k)^2+3(K_a+m)^2)/(S+K_a+3m)], S=K_j+K_k.
The remainder square nonnegative, high leading g_R S if m=o(R²) and a fixed. Thus two high partners have same-sign kinetic contribution, not opposing signs (overall orientation convention may reverse both). Reverse high output with low partner carries q_a, not q_j. For raw test depending only low x, true conditional high IBP trace zero at a≠0 gives
 E[B_aj q_j X_j|L]=E[B_aj((m−r_R)X_j−u_R C_j/6+G_j)|L],
 C=P_ret X³, G=∇log(ρ_s/μ_pass). This is exact original high conditional score+thermal relation in complex conjugate convention (real basis via unitary). It says conditional δγ cross =−E B_block ∇log(ρ_s/γ)|L, matching coexact high derivative on raw low test zero. But actual W_s may have high legs; actual conditional G and passive quartic source remain. This is concrete signed off-block obstruction, not an assumed high current vanishing.

## 4. True physical finite-R pure J² tangent: nonlinear dG cannot cancel leading term

Use fixed finite R true analytic physical parameter response domain, already established for polynomial quadratic source via coercive stationary inverse/weighted multiplication; expand weak drive amplitude g around actual passive μ=μ_pass (no Gaussian substitute; finite-R only). Write unit active vertex β, b1=gβ. True passive score s1 normalized mean0 solves
 L_pass s1=div_μ β,
 v1=β−∇s1, div_μ v1=0 (D_X=1).
Actual opposite-drive stationary densities ρ±/μ=1±g s1+g² s2+…; true reflection maps signs. Hence d=g s1+O(g³), G=g²∇s2+…, V_a=g v1+O(g³), V_s=g² Π_sol^μ(s1 β)+… =g² Π_sol^μ(s1 v1)+… (s1∇s1 gradient). Interpret differentiated identities at 0 in actual weighted response/form domain and smooth bounded current pairings; no uniform R expansion claimed. Reversible L_s(g)=L_pass+O(g²), so D_t(g)=g D_t^{s1}+… on compatible actual test. The leading mixed λθ coefficient at actual g expansion is bilinear in s1 and v1:
 direct term ∫<P_{h-t}f, Π_sol^μ(s1 v1)·∇P_t gtest> plus two D_t^{s1}–v1 terms. (Here gtest is observable, not amplitude g.)
B=g B1. Nonlinear score residual −(B+dI)G has no order-g term, starts g³, and multiplied by reached density-insertion test O(g) cannot cancel any order-g² mixed response. The residual −B∇log(μ_pass/γ) is O(g) and cannot be neglected; combines Gaussian primitive into true passive solenoidal β above. A possible order-g² cancellation between direct and propagated terms is a physical signed kernel question, not established. Prior exact compensated Gaussian finite-gap example already shows static cancellation alone does not force it.

Independent mass/field compensation adds gradient potential ∇U to β. Under true passive projection v1 invariant, s1→s1+U−μU. Thus independent physical static 2×2 Schur only removes specified static response directions; eliminating pure J² requires compensated s_J orthogonal to actual propagated bilinear kernel generated by v_J and two b,c power tests. No definition of p as A/B ratio, no assumption compensated s_J zero as function. Parity permits s1 (odd), v1 (quadratic-even vector), and resulting even signed movie term. This does not claim actual finite lag coefficient nonzero; only rules out using order-g³ correction as universal algebraic cancellation.

## 5. Exact nonperturbative passive anchor split

Even at finite amplitude g, passive decomposition β=v1+∇s1 is exact. Actual V_a=Π_sol^{ρ_s}(g v1−dG), V_s=g Π_sol^{ρ_s}(d v1+d∇s1). Define pointwise d0=tanh(g s1), e=d−d0, G*=G−∇log cosh(g s1). Since d0∇s1 and d0²∇s1 are gradients,
 **V_a=gΠ_sol^{ρ_s}v1−Π_sol^{ρ_s}(d G*+g e d0∇s1)**,
 **V_s=gΠ_sol^{ρ_s}(d v1+e ∇s1)**.
This separation requires actual finite integrability of displayed terms (finite-R polynomial score/tail domain and bounded d0/e), no density lower ratio. It identifies actual nonlinear density correction from independent true passive score, not Gaussian.

If reference ν±∝μ exp(±g s1) normalizable (finite-R tail of s1 no faster than cubic vs true quartic, where already established), sign symmetry gives equal Z. Actual h±=ρ±/ν± obeys
 div[ν±(±g h± v1−∇h±)]=0,
 reference source ±g div(ν± v1)=g² ν± v1·∇s1.
Thus actual nonlinear anchor defect driven by physical signed source v1·∇s1. If this vanishes identically, anchors are stationary, giving e=G*=0, V_a=gΠ_sol v1 and V_s=gΠ_sol(d0 v1). But even this strongest anchor exactness does not require or imply d0 negligible in actual observed directions; pure J² mixed term remains structurally allowed. No R-uniform anchor ratio or current response claimed.

## 6. Audit even competing posterior flow

tirg_even_competing_posterior_flow/REPORT_ZH.md identity H_B=E c²+E ℓ²/(1−a²), ℓ=b−ac=Cov(σ,στ|Y), holds by sign averaging. Heat product law gives ∂ℓ=L_mℓ+∇a Q∇c and R_even derivative exactly as written (generator uses half diffusion, product cross ∇f Q∇g). Original common unimodular two-mode history admits sign conjugacy a_S=c_S=0; no entire A deterministic projection. Rare cluster example can choose a0=a*s,c0=c*s*t,b0=a c*t on cluster (sL,tL); sign flips first, time flips second. Gaussian likelihood relative zero δ exp(L²−O(L))→∞ when C²>s_exponent; hence stated product tail obstruction. Actual detector strictly positive; |a|<1 on finite points, local cutoff/limit for quotient. No issue found.

No new physical acquisitions; Gate D NOT PASS.
