# Positive typical normal-form weight: true Doob ratio cancellation of all explicit quotient diffusion terms

This combines collaborator's Sylvester normal form and our actual exponential typical-state weight. Original actual fixed-drive M1 R≥4, physical g=.02√(3/R), r≥−R² as in stated bare envelope, original h=.004. U=W+4σg ZΣ analytic weight; measured W retained by F_bc=½ C_{D,U}−2σg C_{D,ZΣ}. This defines an actual true path comparison without assuming independence of endpoint weight and future motion.

Let z=||φ||²/R, choose smooth χ(z)=1 on z≤50 and χ=0 on z≥52 (range[0,1]); by previously proved tail threshold 625/12>52, U lies between W/2 and3W/2 when χ≠0. Set Ṽ=χ U+(1−χ)W+δ, δ>0 fixed regularizer. Then Ṽ≥W/2+δ, a=D/Ṽ bounded |a|≤2, true smooth finite-R state observable. The event χ≠1 has exponentially small actual stationary probability by radial proof. Constant δ cancels from C_{D,Ṽ} exactly by stationarity. For fixed h,
  |½ C_{D,Ṽ}(h)−½ C_{D,U}(h)|
  ≤ ||D||₄ ||W−U||₄ P(z>50)^1/2 = O(R² e^−cR³)
using actual full radial moments and stationarity, no independence of endpoints. This controls original normal-form endpoint area rotation on rare clipped states. Cutoff derivative terms below still need lawful true weighted estimates; not silently dropped.

## 1. Exact Doob formula, all quotient diffusion terms cancel
Define actual messages p_t=P_{h−t}Ṽ, q_t=P_t† Ṽ, both positive, with original full true semigroups. Then F_Ṽ=½E[Ṽ0 Ṽh(a0−ah)], and differentiating B(t)=〈q_t,a p_t〉:
  **F_Ṽ=−½∫₀ʰ E[q_t p_t (La+2Γ(log p_t,a))]dt.**
Compute exact quotient chain rule:
  La=(LD−a LṼ)/Ṽ+2(aΓ(Ṽ,Ṽ)−Γ(D,Ṽ))/Ṽ²,
  2Γ(a,log Ṽ)=2(Γ(D,Ṽ)−aΓ(Ṽ,Ṽ))/Ṽ².
Thus
  **La+2Γ(log p_t,a)=(LD−a LṼ)/Ṽ+2Γ(a,log(p_t/Ṽ)).**
All explicit quotient-diffusion terms (including the earlier gZΣ and g²ΓZ terms) disappear exactly into actual reached logarithmic-ratio derivative. This is an exact true Doob bridge with endpoint positive Ṽ, not a Markov closed power process. No future-independent assumption.

For χ=1 and δ→0, insert actual LD,LU:
  (LD−a LU)/U=27(1−a²)+(RD−a RU)/U,
  RU=RW+4σgRΣ−2σg μZΣ true. Common actual radial μ cancels, remaining mass mismatch explicit. For finite δ and cutoff include real derivative terms; unbounded inverse ratios require localization and actual moments; endpoint area identity itself is safe for all δ. No assertion δ-related terms vanish uniformly.

Reverse averaging yields equivalent signed form without dividing by message density,
  F_Ṽ=−½∫ E[q_t p_t T a+q_t Γ(a,p_t)−p_t Γ(a,q_t)]dt.
This separates true angular probability current and reached radial message mismatch, both actual. Reversible stationary reference cancels signed expression only jointly: cannot separately approximate p_t by its mean.

## 2. Difference from original measured response and remaining criterion
Original F_bc=F_Ṽ−2σg C_{D,ZΣ}+O(R²e^−cR³); original full state dynamics unchanged. The explicit signed ZΣ correction, true residual RD−aRU, and actual propagated log ratio p_t/Ṽ (or forward/reverse difference) remain. The logarithmic ratio is a full-state predictive message, not simply high positive damping or frozen scalar mass. An independent proof of its directional/conditioning cost relative to actual p_BJ_B is required. This is a substantive exact cancellation and mathematically conservative positive-weight construction combining the other agent's real Sylvester kernel with our true angular route, not a new observation or whole Gate D proof. No physical samples.
