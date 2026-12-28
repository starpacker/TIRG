# 真原 R3 even b,c movie：梯度 likelihood 导数的第三条件协方差与实际可付粗界

Mathematics-only original H0 active continuous R3, r=u=1,g=.02,123 real modes,D=1, original five frames h=.004,T=.016, unchanged noise. Only old original conditional whole camera A/B KL and JS bounds plus rigorous original actual score/current cert. No physical sampling, no calibrated branch/512 use, no confirmation. Complements true likelihood derivative in tirg_actual_observed_gradient_derivative and prior bounded-movie gradient source proof. No actual sign/critical result.

## 1. Even movie exact hidden-sign third central moment (nonperturbative base drive)

Use latent sign σ∈{+1,−1} for physical drives ±g and time direction ε∈{+1,−1} (stationary forward/reverse laws), independent equal priors. Common actual physical gradient probe parameter η imposes H=ση on each drive arm, so + arm derivative exactly desired physical H. Let Y field-inversion-even observation (e.g. noisy b,c powers, bounded characteristic of those entire five frames), including detector symmetry. Under field inversion X→−X,σ→−σ, the actual arm law and parameter family map exactly, ε unchanged; true *unmultiplied* physical H score S_H changes sign, while σ S_H invariant. Let M joint equal-prior mixture at η=0. Thus for field-even Y:
    E_M[σ|Y]=0, E_M[S_H|Y]=0, E_M[σε|Y]=0,
    d_Y=E_M[ε|Y] equals original +g arrow posterior for same Y.
Differentiate actual conditional label posterior using full stationary path score (including latent and reversal), gives exact
    **∂_η d_Y = Cov_M(ε,σ S_H|Y) = E_M[(ε−d_Y) σ S_H|Y].**
The right expression is **third centered conditional moment** of hidden drive sign, hidden time direction and actual field response score. All centering terms exactly accounted by symmetry; no weak g/Taylor or Gaussian. Split true score by time reversal on each actual arm S_H=S_e+ε S_o where S_o=(w0−wT)/2, w solves true L†w=v0/D. Then
    ∂_η d_Y= E[(ε−d_Y)σ S_e|Y]+ E[(1−d_Y ε)σ S_o|Y].
First term a true conditional third cross moment involving directional score; second current-driven boundary. Equivalently integrate time label given full path to recover d_path formula parent proved. It does NOT say hidden sign covariance zero; both hidden sign and score change under field inversion, product is even. This is exact at fixed nonzero actual drive, distinct from passive perturbative bilinear kernel. Local ε quadratic physical gradient Ward maps whole movie to H/r parameter derivatives, not independent source direction; no duplicate counting.

## 2. Known observed whole-camera KL pays only extra **observed** coarsening

Let Z full noisy original A camera (a,b,c complex, all five frames). Y chosen even b,c power movie is measurable function of Z. Or Z=B through exact spatial rotation b,d→b,c. Use actual four-law sign mixture above if needed; sign-mixed observed forward/reverse KL ≤same old fixed-sign KL upper by joint convexity and symmetry. Define m_Z mixture of forward/reverse observed laws,d_Z posterior; M_Z=∂log m_Z is actual **mixed** law score, not forward score evaluated under reverse law. Conditional tower (differentiate E_m[d_Z|Y]) gives exact
    ∂ d_Y = E_m[∂ d_Z|Y]+Cov_m(d_Z,M_Z|Y).
Here M_Z=E_{joint}[σ S_H|Z] in four-law formulation. Conditional Jensen bounds its Lp by true original full stationary gradient score Lp (same moments across labels and reverse); no uncontrolled density ratio. Centered covariance obeys
    ||Cov(d_Z,M_Z|Y)||_2²≤E[Var(d_Z|Y) Var(M_Z|Y)]
          ≤sqrt(E Var(d_Z|Y)) · ||M_Z||_4²,
since Var(d_Z|Y)≤1, and Var(M_Z|Y)^2≤ E(M_Z^4|Y). In L1 bound ≤sqrt(E Var d_Z) ||M_Z||₂. Exact E Var(d_Z|Y)=E d_Z²−E d_Y², ≤E d_Z². Reversal KL I_Z=2 E d_Z atanh d_Z≥2 E d_Z², JS_Z≥.5 E d_Z². Existing original conditional whole camera bounds A I≤45.446646 μnat, B I≤141.382280 μnat from collaborator TIRG_Phase03_typical.md and ledger; also JS_A≤9.821503 μnat. Sign mixture JS likewise no larger by convexity. Thus b,c observed even coarsening use A tighter upper, not full latent EPR. Observed posterior variance upper A_KL 22.723323e−6, A_JS 19.643006e−6; B 70.691140e−6. This controls **only additional observed coarsening** from full noisy A/B to their even b,c submovie; latent→full camera derivative ∂d_Z remains independent. Using observed KL directly for hidden latent d_path variance would reverse data processing. In fact B observed incremental KL has lower evidence, not extra upper on full hidden arrow.

Actual original field score S_H=s_H(X0)+Brownian zero-component increment /√2, Gaussian martingale variance T/2=.008 independent start, true s_H moments E s²≤1,E s⁴≤5 from prior actual score energy/Poincare. Exact E S_H²≤1.008,E S_H⁴≤5+6*.008+3*.008²=5.048192, so mixed score L2≤1.003992031841,L4≤1.498939023007. Directed numerical prices:

| whole observed reference | covariance L2 upper | covariance L1 upper |
|---|---:|---:|
| A, KL | .103490843463 | .004785928289 |
| A, tighter JS | .099789754317 | .004449735953 |
| B, KL | .137443818522 | .008441366544 |

These are actual observed-coarsening fees without full latent current total. Size still far too large for micro-scale desired, and not price on whole ∂d_Y. For a bounded projection |A(Y)|≤1, L1 bound is available, but derivative of expectation also includes m_Y derivative; not identical to derivative of d_Y. Prior raw polynomial b,c field derivative bound separate.

## 3. Actual stationary boundary L2 weighted price and direct label Fisher

Physical H stationary score s=(X0−μX0)+w; w Poisson L†w=v0, original D=1. Previous exact actual U0+T0 norm bound ||v0||₂≤.505177012315, original full stationary Poincare gap≥1 gives ||∇w||₂≤||v0||₂. Reverse Dynkin at T=.016:
    ||w_T−w0||₂ ≤(T+√(2T))||v0||₂≤.098451643414,
    ||S_o||₂≤.049225821707.
Moment same under time sym mixture; sign arms have equal norms. For full path d (or hidden ε label in four-law), weight a=1−d_Y d≥0, a≤2 and E[a|Y]=1−d_Y²≤1. Weighted conditional Cauchy:
    ||E[a S_o|Y]||₂²≤E[(1−d_Y²) E[a S_o²|Y]]≤2 E S_o².
If σ factor included, |σ|=1 leaves bound unchanged. Actual **boundary L2 upper .069615824677**, improves crude factor2 but still big. Previous shell conditional KL bounds (.0602626,.0369901,.00733339 for K9/18/45) do not control zero-shell conditional w projected through whole movie; actual conditional Poisson force and gradient low-flux source remain needed. No cross-arm T L4 or unweighted Fisher→weighted assumption. Direct total observed derivative also has general true label Fisher bound: ∂d_Y=Cov(ε,σS|Y), Var ε≤1 gives ||∂d_Y||₂≤||S||₂≤1.003992031841 independent of full path EPR. This is loose, but valid actual finite-R absolute bound.

## 4. Sharp remaining weighted hidden-arrow condition and negative result

No useful micro-scale L2 gain for **total** ∂d_Y from current archived inputs. Exact sufficient interface:
    ||Cov(d_path,S_e|Y)||₂² ≤ E_{m_Y}[ Var(d_path|Y) Var(S_e|Y) ];
for any finer observed Z, tower decomposition above can price finite coarsening, but must independently bound latent→Z term, plus actual weighted boundary projection. Equivalently with four-hidden labels in §1, need signed third centered conditional moment E[(ε−d_Y)σ S_e|Y] and conditional current-driven boundary; cannot split into independent σ and ε. In critical matching, condition E[Var(d_path|Y)Var(S_e|Y)]≤J_R² ξ^{o(1)} and ||E[(1−d_Yd)S_o|Y]||₂≤J_R ξ^{o(1)} is sufficient for gradient-probe response order J_R; multiply independently physical p_R only when its probe normalization paid. Sharper direct third conditional moment may hold by signed cancellation even if this variance product large. Observed KL/JS constrain d_Y² (or d_Z²) but NOT latent lost variance, and small observed base arrow needn't imply small derivative. Static eigenshell KL/score price at single x or radius doesn't control path-conditioned sign covariance or v0 Poisson boundary. No further numerical work authorized; no critical/theoretical gate claim.

Reproduce `python fn_field_observed_gradient_price/observed_gradient_price.py`; exact incoming score/current and old KL/JS inputs, directed rational roots. JSON and SHA manifest. Source observed KL/JS lineage `recovery_archives/collab/TIRG_Phase03_mixing/upstream/TIRG_Phase03_typical.md` and partner ledger; all their original population assumptions retained. No original vs independent branch mixing.
