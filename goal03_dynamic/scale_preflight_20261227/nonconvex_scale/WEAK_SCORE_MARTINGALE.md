# True passive Poisson and martingale representation of the stationary weak-drive camera score

Original fixed R3 physical positive-mass model, external field zero; actual stationary continuous dynamics, frozen camera. This complements the conditional shift coefficient and latent-divergence notes. No physical finite-drive or cross-scale bound is claimed.

## 1. Two scalar Poisson equations, not a high-order path Jacobian

Let μ be the actual passive Gibbs law, B0=−∇V, L=Δ+B0·∇ with stationary diffusion √2 dW. Let b be the physical quadratic active drift per unit g. Write d=div_μ b=div b+B0·b (here div b=0, because the gradient-square quadratic convolution has no dependence of output k on input k; terms with zero input momentum vanish). Define h, ell, mean-zero under μ, by

    Lh = d,
    a = b−∇h,
    L ell = a·∇h.

Both equations have centered right-hand side. Indeed div_μ a=0, and ∫a·∇h dμ=0. The passive Hessian ≥1 ensures spectral gap and uniqueness of centered energy solutions. Polynomial b,d and the quartic Gibbs tail give all input moments. Integrate the contractive passive semigroup for the Poisson solution; reverse Poincare estimates control its gradient in every finite Lp. In particular the second source is in Lp by Holder. Integrations by parts can be localized then passed to the limit.

The weak stationary density coefficients against μ are h and k with q_g=1+g h+g²k at the level of weak derivatives. Differentiate μ_g(L+g b·∇)f=0, obtaining Lh=div_μ b and Lk=div_μ(bh)=h d+b·∇h. This use of weak derivatives can be justified from the globally contractive physical pullback: its first/second tangent moments exist and stationary expectations of smooth polynomial-growth tests are differentiable. Apply the passive resolvent to a smooth centered test to identify the derivative distributions with the displayed Poisson solutions (subtract their μ means). Since L(h²/2)=h d+|∇h|², the centered ell=k−h²/2+constant. The constant is irrelevant to the time-odd coefficient. These statements do not assert that the density-ratio Taylor series converges in Lp at finite g.

## 2. Exact time-odd second score at weak drive

Over full passive path [0,T], let T denote movie duration in the physical frozen units. Under passive stationary dynamics define
    U = h(X0) + (1/2)∫ b·(dX−B0 dt)
      = h(X0)+(1/√2)∫ b·dW.
The reverse U^R uses the identical expression on the reversed passive path. In Stratonovich form the two stochastic integrals combine with the divergence correction:
    D = U−U^R = h(X0)−h(XT)+∫ b∘dX,
    E = U+U^R = h(X0)+h(XT)−∫ d dt.
Then D=√2∫ a·dW and E=2h(X0)+√2∫∇h·dW. In particular the large static shift in first score is not to be squared in isolation.

By Girsanov, the order-g² likelihood coefficient is k(X0)+h(X0)M+M²/2−(1/4)∫|b|²dt = ell(X0) + U²/2 − (1/4)∫|b|²dt + constant, where M=(1/√2)∫b·dW. Subtract reverse: the occupation integral cancels exactly. Thus

    S = ell(X0)−ell(XT) + (1/2) D E.

For A, exact sign pairing eliminates order g; its observed response s_A equals E[S | C0] for the actual noisy passive movie. For B, s_B=E[D | C0]. The equalities are weak coefficient identities; test with smooth bounded camera functions, differentiate finite-horizon Girsanov after localization, and differentiate the actual stationary initial density as in section 1. Polynomial path moments ensure integrability of all displayed coefficient terms. Alternatively bounded drift cutoffs plus passive moment bounds and differentiated pullback give the same weak derivatives. Gaussian convolution and the already-proved conditional shift coefficient identify their L² conditional projections. No global exponential moment of the unbounded quadratic drift, or expansion at g=.02, is needed.

There is a further exact cancellation, crucial for evaluation. Set J_t=D_t/2=(1/√2)∫_0^t a·dW, H_t=E_t/2=h(X0)+(1/√2)∫_0^t∇h·dW. Itô product yields
    d(2 J_t H_t)=√2(H_t a+J_t∇h)·dW + a·∇h dt.
Using L ell=a·∇h cancels the entire drift term. Therefore

    S = √2 ∫_0^T [H_t a(X_t)+J_t∇h(X_t)−∇ell(X_t)]·dW_t.

This uses only passive stationary path sampling and two scalar elliptic problems, and is a genuine adapted Itô integral, unlike an anticipative camera lift. No inverse detector covariance or full path second tangent. Itô isometry gives an observation-independent weak coefficient upper
    c_A ≤ ∫ E|H_t a+J_t∇h−∇ell|² dt,
and c_B ≤ T E|a|². These crude full-path bounds alone may be much too high; conditioning or a conditional null is still essential. The second stationary sign-mixture current is j=h a−∇ell, div_μ j=0 since div_μ(ha)=a·∇h. The short-duration full *path* norm coefficient c_full(T)/T→E|j|² by continuity/integrability, not the fixed noisy camera coefficient. Finite detector noise enters only the conditional projection, not the construction of S.

## 3. A rigorous residual-pricing recipe for polynomial trials

Let λ≥1 be the true passive convexity. Choose odd polynomial hbar, even ellbar; constants arbitrary in ellbar. Define r1=d−Lhbar. For ε=h−hbar centered, reverse Poincare
    |∇P_t f|² ≤ λ/(e^(2λt)−1) (P_t f²−(P_t f)²)
gives for p≥2
    ||∇ε||_p ≤ π/(2√λ) ||r1||_p.
The integral is exactly π/(2√λ); at t=0 the singularity is integrable. For p=4, ordinary Poincare on ε and ε² gives
    ||ε||_4 ≤ sqrt((2+sqrt(5))/λ) ||∇ε||_4.
Proof: with A=||ε||_4², C=||∇ε||_4², E ε²≤C/λ, Var(ε²)≤4 A C/λ, hence A²≤(C/λ)²+4AC/λ. This does not assume the physical Gibbs law Gaussian.

Let abar=b−∇hbar and r2bar=abar·∇hbar−L ellbar. The true residual for second equation differs by (b−2∇hbar)·∇ε−|∇ε|², so
    R2 := ||r2bar||_2 + ||b−2∇hbar||_4 G4 + G4²,
    G4 := π/(2√λ)||r1||_4,
    ||∇(ell−ellbar)||_2 ≤ R2/√λ.
Even if trial r2bar has nonzero mean, bound holds since true residual is centered. By reversible semigroup energy,
    ||(ell−ellbar)(XT)−(ell−ellbar)(X0)||_2 ≤ sqrt(2T/λ) R2.

Compute Dbar,Ebar from the **Stratonovich time-reversed expressions** in section 2 with hbar (not the martingale form, which would omit residual drift). With H4=sqrt((2+sqrt(5))/λ) G4, ||D−Dbar||4,||E−Ebar||4≤2H4. Therefore
    ||S−Sbar||_2 ≤ sqrt(2T/λ)R2
                    + H4(||Ebar||_4+||Dbar||_4+2H4)
where Sbar=ellbar0−ellbarT+Dbar Ebar/2. This makes a posteriori certification possible once the residual moments and path moments have outward bounds. For any exact conditional null Z and any fixed centered camera test φ, normalize ||φ||2=1:
    max(0, |E Sbar φ|−err)²/2 ≤ c_A
    c_A ≤ (||Sbar−Z||2+err)²/2.
One can also use the exact Itô representation to price errors more tightly, but it is not valid to replace h and ell by trials and silently use the cancellation without paying r1,r2.

## 4. Physical static Galerkin feasibility

The following numerical diagnostics are **not certified moments** or camera predictions. Sampling uses independent rejection from the actual R3 passive Gibbs law (quadratic mass 1, weight exp(−∫X⁴/24), floating arithmetic), disjoint training and held populations 768 each. The linear least-squares residual fit uses translation-invariant odd/even polynomial trial features and computes every physical drift and Laplacian from explicit Fourier algebra. No active observations or target camera KL used. v1 result on held seed 202612270607: d L2 574.577, first residual L2 130.958, L4 181.578; second trial residual L2 617.500. This is a real physical model precursor, but the Poincare error price is orders of magnitude too high for the scale slope. Do not claim numerical coefficient improvement from this first trial. The huge current also explains why full-path norm projection alone is not sufficient.

v2 adds four complete OU cubic Poisson trial features at Gaussian reference masses 1,2,4,8 (these reference operators produce basis functions only; the residual and all sampling retain true quartic passive Gibbs). For triad i+j+k=0, q_i=K_i+m, coefficient c_ijk=[q_k(K_i+K_j−K_k)+q_j(K_i+K_k−K_j)+q_i(K_j+K_k−K_i)]/[6(q_i+q_j+q_k)]; its gradient uses 3× contraction and Laplacian is 6∑_i c_{i,−i,0} X0. The free linear X0 coefficient is fitted separately. v2 held L2 first residual9.717, L4 15.916; second residual L2 193.469. On an independently generated **same 1024 held physical Gibbs draws** (seed 202612270609), v1 vs v2 first residual L2 131.615→9.985 (13.18×), L4 185.574→17.573 (10.56×), second trial residual L2 848.535→199.675 (4.25×). Full 123-direction independent central finite difference of all v2 trial features on a held field: normalized absolute directional errors ≤3.31e-6, Laplacian differences ≤.00311 (finite-step, not rigorous). The basis improvement is substantial; residual budgets remain far too large and static score estimates are not physical KL. Do not extrapolate this to the new critical-field branch. Next use elliptic preconditioning/conditional time-arrow projection, evaluate finite-drive and matching only when independently priced.
