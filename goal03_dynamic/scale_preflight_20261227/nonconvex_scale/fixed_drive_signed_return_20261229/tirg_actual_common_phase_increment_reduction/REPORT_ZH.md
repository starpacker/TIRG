# All leading two-frame phase-amplitude tests: exact finite-gap reduction to power arrow and signed increment, with first two derivatives canceling

Continuation of complete degree≤4 common two-frame symmetry basis (F_bc plus four T_ij), original actual M1 additive diffusion D=1, stationary, h=.004 original. No new detector data. Work on latent true X_i=(x_i+i y_i)/√2; prior proof raw noisy expectations equal latent for these tests.

## 1. Exact finite-gap polarization
For all i,j∈{b,c},
  Re(X_j(0)barX_j(h))=½[S_j(0)+S_j(h)−|X_j(h)−X_j(0)|²].
Let Q_ij(h)=E[(S_i(0)−S_i(h)) |X_j(h)−X_j(0)|²], time-antisymmetric signed increment (Q here not detector inverse operator). Stationarity gives
  **E T_bb=−Q_bb/2, E T_cc=−Q_cc/2,
      E T_bc=(F_bc−Q_bc)/2, E T_cb=(−F_bc−Q_cb)/2.**
Pointwise identity before expectation; same-time power products cancel exactly. Thus only additional base degree4 debt beyond power is four signed squared-increment correlations. No assertion they vanish at fixed h.

## 2. First two derivatives of the increment difference cancel identically
True original stationary adjoint L† with same diffusion; S=(L+L†)/2=Δ+∇logρ·∇, T=(L−L†)/2=v·∇, coordinates x_{j,l},l=1,2. Set f=S_j=½Σ_l x_{j,l}². Forward/reverse initial-state increment difference
  Δ_j(h,x)=(P_h−P_h†) S_j(x)−Σ_l x_{j,l}(P_h−P_h†)x_{j,l}(x).
Then Q_ij(h)=Eρ[S_i Δ_j(h,x)] by true steady reversal. All derivatives at h↓0 legitimate on polynomial tests with appropriate true generator domains/smooth moments; otherwise read as weak generator coefficients. No Taylor extension to physical h assumed.

Because T is first-order derivation,
  Δ_j(0)=0, Δ'_j(0)=2[T S_j−Σ x_j T x_j]=0 pointwise.
For second derivative L²−L†²=2(ST+TS). For each real x,
  (ST+TS)(x²/2)−x(ST+TS)x=2(Tx)(Sx)+2∂_x(Tx),
using S product rule Γ=inner gradient, and Δ x=0. Thus
  **Δ''_j(0,x)=4 div_{ρ,j} v_j =4Σ_{l=1}²[∂_{x_j,l} v_j,l+v_j,l ∂_{x_j,l} logρ].**
Its stationary signed pairing with S_i exactly vanishes:
  Q''_ij(0)=−4 Eρ ∇_j S_i·v_j=0.
For i≠j supports disjoint; i=j this is −4 Eρ T S_i=0 by real current solenoidality. Use weak weighted IBP with actual tails if needed. Hence all four actual Q_ij have zero zeroth/first/second generator coefficients at t=0. With fixed-R third derivative domain one may write the exact remainder Q_ij(h)=½∫₀ʰ(h−t)² Q'''_ij(t)dt. This is a mathematically real additional short-time cancellation, stronger than merely small unnormalized phase tests.

## 3. Required fixed-lag price
Original h=.004 is fixed; critical true generators can grow and the third derivative cost is NOT uniformly bounded merely by the above cancellation. A sufficient actual bound is the signed current/propagation third derivative envelope, or directly
  |Q_ij(h)|≤||S_i(0)−S_i(h)||₂ · ||X_j(h)−X_j(0)||₄²
using actual normalized time-even increment norms. These actual norms are independently measurable/estimable in the original physics, but no relative p_B J_B or finite-power uniform price is established here. Exact cancellation must be combined with true low hidden feedback/conditional source estimates for fixed h; no weak extrapolation. This reduces all leading degree4 base directions to F plus increment terms with explicit double cancellation. Higher degrees, multi-frame conditional covariance, readout tails, and Gate D remain open. No physical integration.
