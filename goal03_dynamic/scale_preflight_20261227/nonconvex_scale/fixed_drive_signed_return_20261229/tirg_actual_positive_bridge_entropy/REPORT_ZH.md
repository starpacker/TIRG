# Actual positive normal-form bridge: logarithmic true gradient energy of both reached radial messages

Original activated M1, actual stationary path, positive clipped Ṽ=χ U+(1−χ)W+δ (δ>0), U=W+4σg ZΣ, Ṽ≥W/2+δ. No new observations, same actual h=.004. This is a concrete size bound for actual positive Doob predictive gradients; it is not a p_BJ_B signed arrow bound. Assumes previously proved actual full radial moment envelope and inverse-moment for W (finite R actual score bound, uniform R polynomial), plus bare envelope for exponential comparison as previously stated.

Let Z_h=Eρ[Ṽ(X0)Ṽ(Xh)]>0. Tilt true same-arm path law by endpoint weight
  dP^w/dP=Ṽ(X0)Ṽ(Xh)/Z_h.
Its cut marginal is ρ q_t p_t/Z_h, p=P_{h−t}Ṽ,q=P_t†Ṽ. At physical forward time the true Doob transition has drift b+2∇log p_t; reverse orientation uses b†+2∇log q_t. No artificial future-independent mass weight.

## 1. Actual log path entropy bound
At fixed R actual finite moments give ||Ṽ||₄≤C R (δ≤1) via true radial bounds and g∼R^-1/2. Actual W two-mode inverse moment (four real coordinates) gives P(W<a R^-2)≤1/4 for sufficiently small constant a under known score/inverse envelope; union at endpoints gives prob≥1/2 both W≥a R^-2. Since Ṽ≥W/2, **Z_h≥c R^-4**, regardless endpoint correlation.
Relative entropy of the true tilted path is
 D(P^w||P)=E^w log(Ṽ0 Ṽh/Z_h)
          ≤log E[(Ṽ0 Ṽh/Z_h)²]
          ≤log(||Ṽ||₄^4/Z_h²)=O(1+log R).
First inequality Jensen under tilted law; no density lower in detector. If actual normalized low power moments/inverses sharper, this log can improve, not assumed. Same path weight is reversal symmetric, so entropy relative to true reverse reference path has same value.

## 2. Exact gradient energy via actual Doob path entropy
For smooth positive Ṽ and true diffusion √2, initial tilt density Ṽ P_hṼ/Z_h; subsequent Doob drift change 2∇log p_t. Girsanov chain rule / martingale exponential yields
 D(P^w||P) = D(initial tilted||ρ)+∫₀ʰ E^w ||∇log p_t(X_t)||² dt.
Can justify by first truncating positive endpoints, standard h-transform likelihood p_t(X_t)/p_0(X0), and monotone/local energy limits; true fixed-R moment entropy finite. Same for reverse using q. Thus
  **∫₀ʰ E^w (||∇log p_t||²+||∇log q_t||²) dt ≤2 D(P^w||P)=O(log R),**
and ∫ E^w||∇log(p_t/q_t)||² ≤4D(P^w||P).
This is a genuine true reached message gradient size bound under CORRECT symmetric endpoint weight, no uncontrolled Feynman–Kac multiplier or stationary score norm. It is an absolute log-scale energy, not a small R power or measured drive information.

## 3. Link to actual signed angular response
Let a=D/Ṽ, |a|≤2. True weighted area
 F(D,Ṽ)=−(Z_h/2) ∫₀ʰ E^w[ T a+Γ(a,log(p_t/q_t)) ]dt.
The reached message term is now bounded absolutely by
  Z_h sqrt(D(P^w||P)) (∫₀ʰ E^w Γ(a,a)dt)^1/2
by Cauchy. Same true angular inverse/phase gradient weighted under actual bridge must be paid. In the original SD normal form, explicit mass and quotient diffusion correction cancel as prior; this estimate must NOT discard current sign or replace p_B with generic entropy. In particular a relative p_BJ_B proof needs sign-specific covariance/marked derivative or an additional actual small angular-energy factor; the O(log R) path entropy by itself not sufficient. Original W endpoint hidden ZΣ correction and rare clip error retained. No extra camera timing or data, no Gate D change.
