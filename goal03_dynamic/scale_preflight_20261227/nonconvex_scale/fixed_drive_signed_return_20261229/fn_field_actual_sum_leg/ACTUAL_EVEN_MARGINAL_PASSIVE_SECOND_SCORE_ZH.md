# Original parity-even marginal current: true passive second response and exact solenoidal bilinear source

Original continuous M1 fixed finite Fourier cutoff, parameters u,r fixed, physical active vertex β=P|∇φ|². Introduce source amplitude a solely analytically; physical fixed-drive evaluation at a=σg is distinct and no conclusion of a-uniform remainder. True passive μ∝e^-U, L0=Δ−∇U·∇. Parity R fixes ψ=P_Eφ and negates χ=P_Oφ; changes a→−a. This report concerns original ψ marginal, not transformed Y or horizontal metric, no physical data.

## 1. Actual finite-R perturbative response from true passive Poisson (not OU)

Use true local analytic stationary response domain established previously for quadratic polynomial drift perturbations (finite cutoff only), write density ratio
  ρ_a/μ=1+a s+a² t+O(a³), Eμ s=Eμ t=0.
These are coefficients (t=half second derivative, no factorial ambiguity). Actual adjoint Fokker-Planck yields
  L0 s=div_μ β,
  L0 t=div_μ(s β).
Set q=t−s²/2, ℓ=logρ_a+U=a s+a² q+constant+O(a³).
Chain rule gives
  L0 q=β·∇s−|∇s|²=j·∇s, j=β−∇s, div_μ j=0.
These are true interacting passive Poisson scores. Parity: s(ψ,−χ)=−s(ψ,χ), t,q even. Independent half-period spatial translation gives s,t,q even under ψ→−ψ at fixed χ, hence their first ψ derivatives vanish at ψ=0. Fixed-R coercive quartic tails ensure polynomial source domain; analytic strong response in weighted H1 permits following weak projected current identities. The pointwise conditional Hessian coefficient below additionally uses conditional differentiation/integrability stated in root ledger (otherwise distributional/localized identity).

## 2. Original marginal curl ledger coefficient

Let μ0=μ(χ|ψ=0), B=−(K+r)−(u/2)P_E M_{χ²}P_E symmetric, D1=S+C=P_E M_{Kχ}P_E+[P_E Mχ P_E,K], odd in χ. Let H_s=(∂ψ_k∂ψ_l s)(0,χ), H_t,H_q analogous, s0=s(0,χ). Covariances and κ_3 joint cumulants below are under μ0; tensor orientation same as root, first slot ji row and input, second kl Hess pair. The actual conditional law at ψ=0 has first response s0 (its μ0 mean zero by parity), so derivative of covariance of fixed F,G is κ_3(F,G,s0). Root exact residual
  T−T0=a Cov_a(D1,B)+Cov_a(B+a D1, ℓ_Hess).
First-order terms vanish by parity. Thus
 [a²](T−T0)=κ_3(D1,B,s0)+κ_3(B,H_s,s0)+Cov(D1,H_s)+Cov(B,H_q).
Since Eμ0 s0=Eμ0 H_s=0, κ_3(B,H_s,s0)=Cov(B,s0 H_s). At ψ=0 first ψ derivatives of s vanish, so H_t=H_q+s0 H_s. Exact simplification:
  **T2=κ_3(D1,B,s0)+Cov(D1,H_s)+Cov(B,H_t).**
The first contribution is conditional weight response (odd active × even thermal × odd score), second active–score Hess, third true passive second score thermal response. Pure Cov_a(B,B) still cancels in curl by pair-symmetry at every a; it was never a new quartic source. The quadratic curl coefficient is precisely root linear contraction of T2:
  ½Σ ψ_kψ_l[(T2)_{ji,kl}−(T2)_{ij,kl}]
   +Σ ψ_kψ_l[(T2)_{jk,il}−(T2)_{ik,jl}].
No second score H_t sign follows from selfadjoint Poisson positivity: off-diagonal conditional covariances not energy. Charge conservation limits matching total charge but hidden b+c, b−c and loops all allowed; no Wick assumption.

## 3. Strong global weak identity: second Poisson score drops under full weighted solenoidal projection

True marginal current velocity vbar_E(a)=E_{ρ_a}[aβ_E−∂_Eℓ|ψ]. Since μ conditional even χ, first odd velocity projects to zero. Conditional density denominator contributes no a² correction to zero first order. Hence exact coefficient
  vbar_E^[2]=E_μ[s β_E−∂_E t|ψ]
            =E_μ[s β_E|ψ]−Cov_μ(t,U_E|ψ)−∂_E E_μ[t|ψ].
Equivalently sβ−∇t=s(β−∇s)−∇q=s j−∇q. As div_μ(s j)=j·∇s=L0 q, this field is the true passive weighted solenoidal projection of s j:
  **vbar_E^[2]=E_μ[(Π_sol^μ(s j))_E|ψ].**
This identity can be read weakly using closure of gradient space and finite response domain; no conditional Hess differentiability needed. For any compact smooth W(ψ) lifted to (W,0) on full field, exact signed pairing
  〈W,vbar_E^[2]〉_{μ_E}=〈Π_sol^μ(W,0), s j〉_μ.
In particular second Poisson q is not separately required when using full weighted projection. Projection onto original ψ marginal alone is NOT same as full projector: even if div_{μ_E} W=0, lifted div_μ(W,0)=−[U_E−E(U_E|ψ)]·W, so conditional thermal correction persists. No inverse coordinate map or transformed diffusion used. This is instantaneous current structure, not true marginal Markov semigroup or five-frame finite-gap proof.

The physical cancellation is explicit: pure gradient perturbation β=∇P has j=0, q constant, and no response current. Pure μ-solenoidal perturbation has s=0 and likewise no even marginal second term (indeed invariant μ exact, odd first current projects to zero). General source splits bilinearly, with static score s times actual weak solenoidal current j. For gradient λ plus independently defined J source, s=s_λ+s_J and j=j_J, so this contains both λJ and JJ unless s_J truly disappears in tested subspace after physical calibration. The projected product pairing is signed; positivity of Dirichlet inverse pays norms but cannot assign sign to 〈Π W,s j〉. This is a precise finite-R physical obstruction to interpreting bare transformed g² curl as actual even current or taking a cross coefficient as automatically dominant. To prove sign need a concrete signed overlap with actual s and j (and original camera/dynamics normalization); none supplied here. No data or Gate D pass.
