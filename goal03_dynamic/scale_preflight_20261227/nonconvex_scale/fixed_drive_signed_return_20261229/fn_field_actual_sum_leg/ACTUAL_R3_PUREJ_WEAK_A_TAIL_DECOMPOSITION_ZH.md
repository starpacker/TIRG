# Original R3 true weak A current: pure J² competitor survives exact interacting passive score

Original R3 sharp Fourier cutoff, physical K=9|k|², u=1, r=1, H=0. Original camera A V spans modes a=(1,0,0), b=(1,1,0), c=(1,2,0) and conjugates, exact same full V as prior proof. Pure-source weak perturbations analytical only, no new physical acquisition or calibrated independent branch. Companion rigorous actual passive score derivative asymptotic in ACTUAL_PASSIVE_SCORE_DERIVATIVE_TAIL_CAMERA_ZH.md establishes original A projected current second coefficient and its tail-curl test.

## 1. Physical vertex decomposition, exact derivatives

Write β=P|∇φ|² (spatial derivatives include actual factor3), K=−Δ=9|k|², all P original sharp cutoff.
  V_J=−2P(φ Kφ),
  Vλ=−β+2P(φ Kφ)=∇_φ ∫φ|∇φ|²,
  β=−V_J−Vλ.
Pure Vλ is conservative, hence actual stationary current is identically zero under this single gradient perturbation. Pure V_J not conservative.
  DV_J[w]=−2P(w Kφ+φ K w),
  DV_J^T[G]=−2P(G Kφ+K(φ G)).
Adjoint follows product pairing and K selfadjoint, with original projection retained; K may act on ambient product then P (commute). For β, Dβ[w]=2P∇φ·∇w, adjoint −2P div(G∇φ), physical scaled ∇. Vλ derivative/adjoint by exact linear combination. Independent rational code checks adjoint equality for all nine needed odd cosine basis directions on symbolic slice φ=cos c+s cos b, and pure gradient score d=Vλ exactly at orders 0,1,2. No numerical physical integration.

## 2. Exact rational decomposition of original tail curl coefficient

Use previous true Poisson homogeneous score S_V (degree3), with transport G4·∇S_V=V·G4, odd parity gradient d_V=S_{V,h}, w_V=H_hh^-1 d_V on original b,c cosine slice (hidden quartic minimizer 0, H_hb=H_hc=0). Define curl-equivalent vector
  βT_i(V)=〈e_i,DV[w_V]〉−½〈w_V,(∂_i H)w_V〉.
From previous report the true weak a² original marginal current tail vector on slice differs only by gradient of Q_V+.5 d_V·H^-1 d_V; no transformed coordinate or finite-drive derivative interchange. βT homogeneous degree1 and quadratic in V because d/w linear in V. Thus coefficient C(V)=[s²]βT_c(E_c+s E_b) in real normalized cos is quadratic form in V. Translation flip of b ensures corresponding curl near s=0 is 2 C(V)s+o(s).

Exact independent rational Fourier code a_R3_weak_tail_decomposed.py retains generated a=(1,0,0) quartic flow term at s², solve low Taylor transport as in prior report. At temporary unnormalized cos/u=6, results:

| Vertex V | C(V), unnormalized u6 | C(V), normalized u=1 |
|---|---:|---:|
| Total β | 4518/25 | 54216/25 |
| Pure V_J | 17541/50 | 105246/25 |
| Pure Vλ | 0 | 0 |

Mixed coefficient including both placements is C(V_J+Vλ)−C(V_J)−C(Vλ)=−51030/25=−10206/5, since total β negative sum and C quadratic. Hence in this original bare-source chart the exact tail coefficient for analytical a_J V_J+a_λ Vλ is
  **C= (105246/25)a_J²−(10206/5)a_J a_λ.**
Both same unit-sign physical source coefficients recover total β value 54216/25. The pure J² competitor is nonzero and stronger in this local tail coefficient than total; mixed term opposite sign. This is not a global ratio, critical eigenfield definition, typical-field amplitude, nor calibrated p/J comparison.

Pure-J exact d coefficients at u=6 unnormalized cos:
  d0 zero mode −135/4;
  d_b (0,1) −306/5;
  d_a (0,2) −129/2, (2,2) −183/2;
  d2 zero −177/20, (0,2) 39/35, (2,2) −627/14.
Pure gradient d coefficients (equal actual Vλ field):
  d0=45/2 at0; d_b=36 at(0,1); d_a=45 at(0,2),63 at(2,2); d2=9 at0,27 at(2,2).
Complete exact printed ledger A_R3_WEAK_TAIL_DECOMPOSED.txt (all other basis entries zero, all adjoint checks PASS). Unnormalized coefficient converts ×2 by E_k=√2 cos k and tested direction, ×6 by u=1 through H^-1 scaling.

## 3. Scientific scope

This proves strict nonzero original R3 **actual interacting passive-base weak pure-J² projected probability current** in full original A camera, using exact b,c tangential curl slice (not further marginalizing over original measured a). The previously hypothesized automatic vanishing of this uncalibrated pure source is false. It supplies a qualitative nonzero short-gap direction by injective Gaussian convolution if considering weak response and taking small gap appropriately, but does not bound original frozen .004 nor any large-R normalized coefficient or dominance. No claim physical renormalized J equals bare V_J; actual independent calibration could alter score source.

A fixed finite-R uniform field tangent added to pure source is degree0 and does not change highest-degree β2/F5 or homogeneous S3/Q2 tail used here. It cannot change this leading amplitude-tail coefficient; this observation is about mathematical field tangent only, not a calibrated movie response. Degree2 cubic gradient counterterms (e.g. Pφ²) do change S3 and may affect this coefficient. No stronger exclusion or finite-drive sign claimed. Gate D unchanged. All calculations source-only.
