# Same-initial modeled reverse and conditional-null direct KL certificate

Original active continuous stationary camera protocol only. This is an exact route around the rare posterior curvature tax, NOT yet a tighter physical KL bound.

## 1. Reverse model with common true initial law
Let P be the true forward stationary path law of dX=B(X)dt+sqrt(2)dW, Q its true time reverse with drift B−2v. Both start at the **same μ**. Existing third Hodge gives
    v=U−P2−S3−R0/2−e, ||e||_(2,μ)≤.004162786062747705330,
where P2 is the original second-Hodge gradient, not the probability law P. Let χ=P2+S3+R0/2 and cap_c(χ)=χ min(1,c/|χ|). Define Q_* from μ with modeled reverse drift B−2U+2cap_c(χ), leaving P exact. This is nonexplosive: B−2U has the same dominant confining cubic as the forward drift and bounded/quadratic lower terms; cap is bounded and Lipschitz locally. True stationary Q and Q_* are locally Girsanov-equivalent. Localization on bounded fields and relative entropy lower semicontinuity yield
    d:=D(Q||Q_*) ≤ (1/4)∫ E_Q |b_Q−b_*|²dt
       ≤ T[||e||₂+||χ||₄²/(4c)]².
The last uses (a−c)_+²≤a⁴/(16c²). T=.016 exactly. No stationary density normalization price: both initial fields have law μ, not ν3. The same argument can cap the full modeled v, if square integrability of its likelihood martingale is desired. For U use the independently verified gamma mean/variance/fourth central moment and true density radius as in the previous history proof.

Let C be the original five noisy frames (reversal R includes their permutation). True projected laws satisfy Q_C=R#P_C, hence D(P_C||Q_C)=D(Q_C||P_C)=I_C. Put r(C)=d Q_{*,C}/d P_C. Chain rule gives the **exact direct KL bracket**
    I_C = E_{Q_C} log r(C) + D(Q_C||Q_{*,C}),
    E_{P_C} log r(R C) ≤ I_C ≤ E_{P_C} log r(R C)+d.
Thus no fourth-moment posterior tail or nonlinear JS-to-KL conversion is needed. The test expectation is an actual forward-law observable. r(C)=E_P[Z|C], where Z=dQ_*/dP is available from the *known drift model* with common initial μ. Gaussian sign-lift of A may be used exactly for both reference and true laws; relative entropy only decreases on forgetting the sign. Neither replacing μ by ν3 nor assuming model invariance is required.

## 2. Positive trial likelihood and a conditional-null residual without unknown denominator
Allow an explicit positive observable likelihood f(C) with E_P f=1 (or price the normalizer). Q_f=fP_C. For any z on the full forward sample with E_P[z|C]=0 put
    E_f=E_P[(Z−f(C)−z)^2/f(C)].
Conditional projection gives χ²(Q_{*,C}||Q_f) ≤ E_f. From the entropy variational inequality under Q_*,
    D(Q_C||Q_f)=D(Q_C||Q_{*,C})+E_{Q_C}log(r/f)
       ≤ 2d+log E_{Q_{*,C}}(r/f) ≤ 2d+log(1+E_f).
Consequently the computable physical variational lower L=E_P log f(R C) obeys
    L ≤ I_C ≤ L+2d+log(1+E_f).
This pays a quadratic conditional residual with a chosen positive denominator f, not the unknown true mixture or true reverse density. It needs an actual P-law residual bound, not a Gaussian reference proxy. If Z has insufficient square moments, cap the entire modeled velocity at a finite threshold or explicitly separate the stopped tail before using the formula. Do not silently use a non-square-integrable likelihood.

## 3. Exact conditional-null controls through the true forward tangent flow
Under P, the Gaussian source is W plus independent camera noise, with X0~μ independent of W. For any adapted, absolutely continuous variation h_t with h0=0 and O h at every camera frame=0, define
    u_t=(dh_t/dt−DB(X_t)h_t)/sqrt(2).
Then the path derivative along the Cameron-Martin direction u is h (linearized additive SDE). For a finite-energy predictable u the Skorohod divergence is the Itô integral z=∫u·dW. Gaussian integration by parts gives for every smooth bounded camera test φ
    E_P[z φ(C)] = E_P[D_u φ(C)]=0.
The initial field never varies, so no stationary score is required. Extend by density, localization and integrability to all bounded camera tests. The same argument leaves even clean continuous OX visible if Oh=0 for all t. This is a known-model **true conditional null**, not an OU bridge null evaluated under physical law.

In particular with bounded modeled drift difference, reference Z_t is a square-integrable likelihood martingale Z_T−1=∫w_t·dW where w_t=Z_t(b_*−B)/sqrt(2). Set hidden h by
    dh/dt=Π_H DB(X_t)h+sqrt(2)Π_H w,  h0=0, Π_O h=0.
Then u_H=w_H, u_O=−Π_O DB h/sqrt(2). Subtraction of the null z leaves exactly the stochastic integral with only visible integrand w_O+Π_O DB h/sqrt(2). This is a principled elimination of hidden noise, retaining its induced response rather than paying global path discrepancy. The physical global contraction bounds h through an energy inequality (hidden compression retains the symmetric drift bound); to justify the Itô residual one must price ∫|DB h|², using finite moments of Z and actual field or further stopping. It does NOT assert that this remaining visible integral is small, or that it already equals the discrete noisy camera projection. Further null variations can leave only the frozen frame values invariant rather than the whole visible history. Coupled model/true sign lifts and finite-frame bridge projection are natural further steps. All auxiliary controls leave the physical path law, original camera and confirmation set unchanged.

## 4. Precision and present status
The direct bridge eliminates a previously dominant posterior-tail proof obligation. The model error costs around 0.29 micro-nat in the original box with cap=100, not yet below the illustrative leading A KL 0.0167 micro-nat. For 6.6% reference-scale accuracy its score norm needs roughly another 16-fold tightening (and reference likelihood itself must be certified); the conditional-null variational version pays 2d. The original fixed-box I_A<I_B proof remains unchanged. No physical new trajectory, Gate D, 3D scaling, or phase change.

Exact-rational finite Gaussian tangent calibration and high-precision finite-probability KL-gap exercise check the algebra independently. They are not the interacting model. The physical error-price arithmetic uses only previous verified true moments. Next use exact top-rank fourth-Hodge residual calculation and the true conditional-null path regression, not more unspecific static moments.
