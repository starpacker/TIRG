# Actual gradient-restricted current bridge and direct finite-gap R3 A reference

Original R3 passive μ r=u=1,K=9|k|², physical weak shifted V as Agent3, original A endpoints F=X_a X_-b², G=X_c, frame gap .004. No physical integration, no Git write. Independent audit of tirg_actual_A_tensor_skew_sylvester.

## 1. Exact gradient restriction removes both second density and Sylvester inverse

The root form signs are consistent: W_g=A_g I+Hess U−g(DV)^T, so in μ_g inner product its antisymmetric part is −2v_g·∇ +g(DV−DV^T). Q_g and K_g satisfy stated Sylvester equations and Q_g T_g−T_g* Q_g=−∫T_g* K_g T_g. Charged endpoint gradients and first variations stay exact gradients by differentiation of scalar intertwining. More directly, on charged exact gradients, stationary product identity gives
```
<Du,Q_g Dv>_μ = ∫₀∞ μ_g Γ(overline(P_s^g u),P_s^g v) ds
             = (1/2) μ_g(bar u v).
<K_g Dv,Du> conjugation as needed:
<Du,K_g Dv>_μ = (1/2) μ_g[bar u A_g v−overline(A_g u) v]
              = −μ_g[bar u v_g·∇v].
```
The first formula needs no pointwise bounded density ratio: positive μ_g and stationary Dirichlet product identity, charge mean zero, finite-R small-g uniform contraction and all-order moments; can integrate to finite s then send s→∞ as in prior fn_field_R3_A_r1_peano proof. The second follows on the scalar domain, gradient transforms exact. Thus one does not need full vector K operators or their inversion for this target.

Writing j1=P_sol^μ V, j2=P_sol^μ(sV), and P_t^1=∫P_{t-u} B P_u du, exact direct unamplified physical weak coefficient is
```
f2(t)/2 = Re μ[s V · P_sol Ψ0 + V · P_sol Ψ1],
Ψ0 = ∫₀ᵗ (P_{t-u} F) ∇P_u G du,
Ψ1 = ∫₀ᵗ [(P_{t-u}^1F)∇P_u G+(P_{t-u}F)∇P_u^1G]du.
```
Here bilinear complex convention and Re handles original reflected neutral pairing. Forward gradient coordinate p corresponds ∂_{X_-p}; physical dot pairs p with -p. All insertions preserve translation charge ±c; B flips parity, so Ψ0 odd as vector, Ψ1 even; δ_μ flips parity, hence respective scalar residual even/odd. The earlier Witten charge bounds 30 (initial scalar odd ±c), ≥29 (odd vector coefficient insertion) consistent. This is exact, equivalent to scalar skew Duhamel; removes second density from the equation. For constant endpoint z=DG, S_j z has no projected-current piece because μ[j_j·∇bar y·z]=0 (fixed z), so S1 z=Ωz, S2 z=sΩz. Actual propagated endpoint not constant, so this alone is not a proof.

## 2. Practical signed trial identity (no need for full projected vector solve)

For any polynomial anchors Ψ_i^a and scalar projection trials φ_i, put W_i=Ψ_i^a−∇φ_i; true unknown j1 and j2 pair with W_i exactly like anchors. Define j_T=V−∇s_T, e=s−s_T, ν_hat explicit actual density trial. Then true anchor pairing equals
```
f2_anchor/2 = Re μ[s_T V·W0+j_T·W1−ν_hat δμ W0]
             + Re μ[e(V·W0−δμ W1)]
             − Re μ[(ν−ν_hat)δμ W0].
```
This reintroduces ν only multiplied by explicit projection divergence residual, not by time-derivative propagated source. It offers a controllable route if exact δμ W0 is tiny; otherwise retain genuine true solenoidal projection in first identity. Score error multiplies JOINT source V·W0−δμ W1, not separate Hölder. True difference f2−f2_anchor still involves actual reached Ψ_i−Ψ_i^a; no claim paid. Trial φ_i may be chosen analytically without changing original observation.

## 3. Fixed h direct reference, full exact finite-lag current calculation

Analytic γ mass 2.5 with same actual physical shifted V, Gaussian base rates λ_F=52.5 and λ_G=47.5. Set
```
Ψ0γ=c_h F∇G, c_h=(e^-λG h−e^-λF h)/(λF−λG),
W0γ=c_h [F∇G−(19/40)∇(FG)].
```
Because F,G have disjoint real coordinate supports, δγ(F∇G)=λ_G FG, FG pure fourth Wick rate λF+λG, hence 19/40 exact. Gaussian score sγ=s_T+α X0 (undo actual trial shift), Gaussian current Jγ=−δγM. Reference half stationary coefficient exact Eγ[sγ V·(W0γ/c_h)]=802400638218768/34890264505429025=.02299783763731319.

One insertion reference uses exact coefficient I_t(x,y,z), second divided difference of e^(-λt), equal integral of exp on two-simplex (already correct time²/2 for all coincident nodes). Pair against Jγ directly, no projection or second density. All Wick expectation coefficients extracted by exact conjugate monomial matching. Directed exponential bounds inherited from prior math-only comparator. Results (Taylor g² coefficient, full factor2):
```
 t=.004: +.00016278870024255104
 t=.008: +.00028708931437900945
 t=.012: +.00037864016330680160
 t=.016: +.00044282649899453630
```
At .004 half stationary +7.531740298725522e−5, half single insertion +6.076947134020299e−6; both strictly positive reference. Exact rational intervals stored. Independent cross-check from reference curvature 4γ(sγ P)=−2.770379175480895 and four-lag filtered values gives Peano residual −.000047142914880209815, matching independently implemented common tensor CENTER_LEDGER signed mean to displayed digits. The latter used s_T instead of sγ but N1γ only rank3, so αX0 difference exactly orthogonal. No actual μ sign follows solely from this comparison.

## 4. Actual projection residual of zeroth anchor computed exactly, insufficient

Let D=(∇U−∇Uγ)·∇. Exact actual divergence of W0γ/c_h is
```
R=F (∇U−∇Uγ)_c−(19/40)D(FG).
```
Complete cubic orbit Wick expansion including all rank6/4/2 (1512/79/3) yields sdγ R=.0006843424207581069, γ mean0; true μ mean zero by divergence. At h=.004, time-scaled sdγ=2.241206095041108e−6. Physical V·W0γ has complete 70 rank5 and four rank3 orbits, sdγ=.00010281852921232311, mean0. Naive direct actual anchor error prices
```
2*738.529*sqrt(9.665)*2.241206096e−6 ≈ .0103,
2*2.256*sqrt(9.665)*.00010281853 ≈ .00144.
```
Both far exceed reference full f2=.000163. True projection correction (without ν) also requires paying actual weighted product; crude Poincare since δμW neutral even gives ||Πgradμ W||≤||δμW||/√2, but no small relative sV product by existing global norms. These are overly broad upper fees, not lower bounds on actual errors.

Try scalar projection correction φ1=Aγ^-1 selected R, keeping ALL rank2/4 and top8 rank6. Apply actual A without truncating output. Full exact residual has 24,138 generated rank8,79,274 rank6,653 rank4,10 rank2 orbits. Time-scaled sdγ improves to1.7100350415460647e−6, still actual ν fee ~.00785. Not a viable proof by this coarse route. Do not expand giant graph merely to improve tiny fraction. Needed next is actual joined e error projection V·W0−δμW1 or different Hodge dual with actual sV gradient removal; separately pay true dynamic anchor difference.

All computations source-only. Files reference.py/REFERENCE_LEDGER.json and raw.py/RAW_LEDGER.json, anchor.py/LEDGER.json reproducible exact rational coefficients and norm squares. Gate D remains open.
