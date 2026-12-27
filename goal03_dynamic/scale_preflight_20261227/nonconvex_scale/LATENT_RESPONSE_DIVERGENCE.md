# Transfer of both detector response score factors to true passive path divergence

Original fixed finite physical box at weak drive, same actual camera; no external field change. This is an exact conditional identity for the coefficient in OBSERVED_RESPONSE_COEFFICIENT.md. It offers an upper route avoiding detector-noise amplification, not a numerical physical KL bound.

## 1. One-factor transfer

Let L denote the passive Gibbs/Brownian paths needed to construct stationary response, F(L)=clean movie in real coordinates, C=F(L)+Σ^(1/2)η. η standard Gaussian independent. Use D for latent directional derivative and δ_lat its integration-by-parts divergence under **actual passive law**; for finite-time initial Gibbs draw its divergence is ∇V·v0−div_x v0, plus Gaussian innovation divergence; in continuous path form, use Malliavin/Skorohod divergence of Cameron-Martin directions.

For detector vector w(L,η), and any latent field v such that D F[v]=Σ^(1/2)w, Gaussian+latent integration by parts gives exact null:
    E[δ_lat(v)−δ_η(w)|C]=0.
Indeed testing φ(C) yields E[∇φ(C)·(DF[v]−Σ^(1/2)w)]=0. This is a true passive path conditional null, not an OU reference null approximated under active dynamics.

For second-response physical displacement e_phys, choose v_e to lift DF[v_e]=e_phys. Then
    E[(Σ^-1/2 e_phys)·η|C]=E[δ_lat(v_e)|C].
Detector inverse is removed entirely. Construct v_e explicitly: choose smooth time interpolation h(t) of observed displacement values at frozen frames, zero before first frame on a finite prehistory, in visible directions. For passive additive SDE, Cameron-Martin u=(ḣ−DB_0(X)h)/sqrt(2) produces path variation h. This works pathwise, no inversion of full camera Jacobian. h may depend on future and on responses, so **Skorohod**, not Itô, divergence is required. Under original contractive passive path law, appropriately smooth polynomial-growth moment functions have the needed finite-Malliavin norms; infinite past can be approximated by finite histories with stationary pullback error. Full coefficient proof separately establishes weak-drive response. 

## 2. Transfer both response factors for the quadratic term

For one physical first response j (unwhitened, depends on latent passive trajectories), detector quadratic score is
    Q_j=((Σ^-1/2 j)·η)^2−||Σ^-1/2 j||².
Test φ(C). Double detector integration gives E[Q_j φ(C)] = E[jᵀ Hess_C φ(C) j].
Choose v with DF[v]=j. Chain rule:
    D_v(D_v φ(C)) = jᵀ Hess_C φ j + ∇φ·D_v j.
Choose w with DF[w]=D_v j (same explicit interpolation construction). Integration by parts twice on latent law:
    E D_v(D_v φ)=E φ [(δ_lat v)^2−D_v δ_lat v].
Thus exact conditional identity
    E[Q_j|C] = E[(δ_lat v)^2−D_v δ_lat v−δ_lat w | C].
Equivalent tensor form: choose k with DF[k]=D²F(v,v), then score is δ_lat²(v⊗v)−δ_lat k. Formula follows chain rule for Hessian of φ∘F and adjoint of second derivative. This eliminates **both factors of inverse detector noise**, not merely the first. No assumption that j independent of latent variable, and the directional derivative term is mandatory. No Gaussian assumption about physical Gibbs initial state. 

For the weak-drive A signed coefficient, with physical first responses j_P,j_Q and physical even second-response difference e_phys, the resulting scalar
    L_response = δ v_e + (1/2)[(δv_P)^2−D_(v_P)δv_P−δw_P
                                  −(δv_Q)^2+D_(v_Q)δv_Q+δw_Q]
satisfies E[L_response|C]=s_A(C). Therefore exact leading coefficient c_A=½||s_A||²≤½E L_response² for any valid lifts. The bound no longer explicitly amplifies response by tiny detector variance. One may optimize lifts and subtract further camera nulls; fixed coefficient conditional lower remains a variational witness. Same first-order transfer gives B leading coefficient bound. All actual path response, noise geometry, and covariance retained. No priced number or finite-g bound here.

For finite-coordinate Gaussian innovations, an explicit divergence algorithm is δ(v)=ξ·v−tr Dv; Gibbs initial score add as above. Use exact passive state-path preimages and triangular frame-preserving variations rather than dense Gram inversion. D_vδv requires second derivatives (or use δ²(v⊗v)), so do not freeze response-dependent v when differentiating. Continuous formula holds under integrable Malliavin derivatives and suitable cutoffs; evaluate with physical stationary passive paths and convergent tangent derivatives to certify.

## 3. Independent algebraic calibration

Scalar latent x~N(0,1), F=x or F=x+x³/3, independent detector σ η and physical response j=x. For F=x, v=x,w=x, latent second-score transfer half Q_j equivalent to (x⁴−5x²+2)/2. Raw score second moment 1.5/σ⁴; latent score second moment6.5. For σ=.02 gain1.4423e6. For nonlinear F, v=x/(1+x²), δv=1−2/(1+x²)^2, D_v δv=8x²/(1+x²)^4, w=x/(1+x²)^2, δw=(x⁴+4x²−1)/(1+x²)^3. Latent second moment .233953, gain4.0072e7 at σ=.02. Independent 512-node Gaussian quadrature vs detector-route score on c², cos(.5 c), sin(.75 c) gives max residual4.06e−10. Initial 160-node quadrature was inadequate for nonlinear oscillatory test; corrected higher quadrature (proof is conditional integration by parts, not test tolerance). These are illustrative calibration examples, NOT original physical response magnitude or upper bound.

Next: generate/evaluate latent divergence of actual passive response with common forward/reverse path and camera interpolation, validate chain rule on lower-dimensional physical truncation before original 123-mode. Cost of second derivatives and precision may be large; no new brute-force acquisition to infer active KL. Exact weak coefficient only, still need finite drive and scale error, matched path decision pending.
