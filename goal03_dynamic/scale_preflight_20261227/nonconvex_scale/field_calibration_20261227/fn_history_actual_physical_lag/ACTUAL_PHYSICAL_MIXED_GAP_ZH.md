# 真实 Gibbs 相互作用下原物理 A weak g² 的有限帧距 χ2-free identity

范围：原实际偶被动 finite Fourier Gibbs μ∝e^-U，原独立校准物理主动 line Lε=L0+εB·∇，B=冻结 g_R β形状+H_R e0。原 A camera、原 .004 五帧不变。以下 exact operator identities plus same old passive mathematical quadrature diagnostics; no new physical acquisitions, no confirmation, no Phase04, no claims of actual physical weak sign or fixed-drive θ. Gaussian source unfiltered W already passed all 192 cells but not assumed to extend.

## 1. 真 finite-gap stationary current identity and elimination of χ2

Define A0=−L0, δ=−div_μ for scalar Poisson. Write B=V+∇χ, δ V=0, Eμχ=0. True stationary relative density hε=1+εχ+ε²χ2+... when differentiability warranted. Actual velocity Jε=εB−∇log hε; product hε Jε=εV+ε²(χB−∇χ2)+... . For each exact stationary ε, Pε_t−Pε†_t=2∫Pε†_{t−s}(Jε·∇)Pε_s ds. Hence W(t)=E[h(X0)f(Xt)−f(X0)h(Xt)]=−2∫〈Pε_{t−s} f,Jε·∇Pε_s h〉_{ρε} ds (same orientation as previous Gaussian report).

At ε=0, f,h original A invariants under field-flip×πe_x shift and passive P commute, V odd; thus first-order direction difference zero. For each s let W_s^0=P^0_{t−s} f ∇P^0_s h, W_s^sol=(I−P_grad^μ)W_s^0. Then true χ2 term cancels by projecting on μ divergence-free and χ∇χ term is a gradient; projection subtraction is legitimate even before expansion since actual stationary current is divergence-free under its own density. Pure j axis L0+jV·∇ has μ exact invariant and A all-history reversal equality by internal R, so all pure-V propagation terms cancel integrated. With D_t^χ f=∫_0^t P_{t−u}^0(∇χ·∇)P_u^0 f du,
 W^[2](t)=−2∫_0^t {〈χ V,W_s^sol〉+
   〈V,(D^χ_{t−s} f)∇P^0_s h +P^0_{t−s} f ∇D^χ_s h〉}ds.
This is exact interacting finite-gap physical ε² identity. No χ2, no OU eigenfunction or Wick sparse support assumption. Reversible ε² stabilizer has no direction contribution at this order when perturbed from equilibrium. Real polynomial f,h require moment and Duhamel domains; bounded smooth characteristics and actual elliptic finite-dimensional derivatives safer. It is not itself a nonzero lower bound.

## 2. Complete original noisy five-frame product test

For each characteristic product use bounded multiplication M_i(x)=E[e^{i k_i·Y_i}|X=x] with original gain/noise, or any finite linear combination of such products. Forward law μ_ε M0 Pε M1 ... Pε M4 1, reversed law μ_ε M0 Pε† M1 ... Pε† M4 1. Telescope the ordered product difference choosing reversed P† factors on left and P on right, then Duhamel in the r-th gap of length h. Moving left adjoints to the left-side test yields forward chains
 F_{r,s}^ε=Pε_{h−s} M_r Pε_h M_{r−1} ... Pε_h M0 1,
 G_{r,s}^ε=Pε_s M_{r+1} Pε_h ... M4 1.
Forward minus reverse equals 2Σ_{r=0}^3∫_0^h〈F_{r,s}^ε,Jε·∇G_{r,s}^ε〉_{ρε}ds in complex bilinear pairing (conjugate optional when taking real cos externally). At ε=0 expand two chains, with χ2 removed exactly as above:
 Δ^[2]=2Σ∫{〈χ V,Π_sol(F0 ∇G0)〉+〈V,F1χ∇G0+F0∇G1χ〉}.
F1χ,G1χ obtained by replacing in turn each chain semigroup once with D^χ of same duration. Sum all pure V insertions exactly0 by camera internal symmetry; termwise nonzero is allowed. All original noisy bounded source characteristic tests thus fit same actual operator expression, no Girsanov or assumption of absolute continuity across diffusion changes. General nonadditive mobility perturbations require explicit true 2-jet and kernel response, as earlier Ward report; not covered by this physical additive formula.

## 3. Actual dual signed error (avoid separate high field norms)

Let C=−W^[2]/2. At fixed true V, move P^0 in D^χ through self-adjoint μ, and use δ V=0 in last term:
 C=〈χ,G0〉+〈∇χ,G1〉,
 G0=∫_0^t V·W_s^sol ds,
 G1=∫_0^t [∫_0^{t−s} (∇P_u f) P_{t−s−u}(V·∇P_s h)du
          −∫_0^s (∇P_u h) P_{s−u}(V·∇P_{t−s} f)du] ds.
All quantities true passive. G0 has mean0 by internal A symmetry (odd), and δG1 mean0. Define ψ=A0^-1(G0+δG1) on centered Dirichlet domain. For any frozen χhat and ψhat,
 C=〈B,∇ψhat〉+〈χhat,G0+δG1−A0ψhat〉
   +〈∇(χ−χhat),∇(ψ−ψhat)〉.
Use actual physical dual residual Y=B−∇χhat−V0 with V0 exact coexact. Then ∇χ−∇χhat=P_grad Y, strict previous R5 ||Y||≤.268239738012. To obtain useful signed price, approximate new odd dual ψ or represent its residual as divergence flux Z, yielding strict error≤||P_grad Y|| ||P_grad Z||; may further center using PSD projection signed cross when both fluxes explicit. This avoids treating χ1 unknown as separately bounded full L2 and does not need χ2. But for weak raw signal ~2e−8 at .004, C~1e−8, direct .26824×dual-error requires ∇(ψ−ψhat) norm <3.73e−8 if used alone, far more strict than prior low-closure B inverse residual; coarsely integrating new high polynomial cannot certify. True V correction also unpaid.

For fixed χ, C(V,χ) linear in V, vector witness Zχ=∫[χ Π_sol W_s^0+D_{t−s}^χ f ∇P_s h+P_{t−s}f ∇D_s^χ h]. Thus V=V0+P_sol Y exact. Price C(V0,χhat), signed cross C(V0,eχ) and C(Psol Y,χhat) separately as dual/projection corrections; product C(Psol Y,eχ) remains and requires actual bilinear norm or tailored dual. Do not substitute pure Gaussian locality for true μ projection. Translation/cubic symmetry preserves total charge; nonGaussian coupling mixes Wick ranks and hidden spatial modes.

## 4. Coexact product identity and sparse signed first approximation

Use positive-div convention for 2-form S only: (div_μ S)_i=Σj(∂j S_ij−∂j U S_ij), S antisymmetric. Let V0=div_μ S. Exact χV0=div_μ(χ S)−S∇χ. For true W=F∇G,
 〈χV0,Π_sol W〉=〈div_μ(χ S),W〉−〈S∇χ,Π_sol W〉.
First term local curl integration by parts (Hessian G symmetric cancels): −Σij E[χ S_ij ∂j F ∂i G]. Thus high V norm avoided. If W=∇ψhat+Wcoexact+r with Wcoexact exact divergence-free, the residual correction is
 〈χV0,Π_sol r〉=〈χV0+S∇χ,r〉−〈S∇χ,Π_sol r〉.
For 0≤Π_sol≤I,
 C_static(V0,χ)∈〈χV0,W−∇ψhat〉+.5〈S∇χ,r〉 ±.5||S∇χ|| ||r||.
This is signed true operator enclosure. For propagation V0 pairing 〈V0,F∇G〉=−Σij〈S_ij,∂j F ∂i G〉, same rank-2 gradient wedge; derivative defects rather than global current norm. Exact known frozen R5 coexact 2-form high linear B plus mixed shell quadratic/cubic control gives S. For actual V−V0 still Psol Y (old rigorous .268); cannot ignore.

For strongest raw closure f=X_a X_c,h=X_-b²,a+c=2b, Gaussian OU semigroup trial \hatP_t diagonal f/h rates u,v. W0=f∇h−∇ψ0, ψ0=v/(u+v)fh, W0=(u f∇h−v h∇f)/(u+v). Exact Gaussian coexact rank-2 tensor T=(∇f⊗∇h−∇h⊗∇f)/(u+v), and transferred genuine actual Wcos=div_μ T=W0+T(P_actual+ΛX). Thus r=−T δb. f/h disjoint camera mode supports, bound local residual norm using square-sum rather than triangle. All from actual generator and finite pair coordinates. No exactness claimed for \hatP as actual P.

Freeze original χhat=H x+φ_G,high+∫w(x) dx, V0=div_μ S from prior rigorous R5 Hodge two roots (same actual binary U,g). Since ∇χhat on original nonzero modes uses high-only cubic, OU D^χhat terms are exact 1/3 Wick polynomials. By true μ coexact integration by parts to remove gradient of D, nominal raw W2 trial:
 −2 [F(u,v;t) Eμ χhat V0·Wcos
 +Σℓ G(u,ℓ,v;t) Eμ[(Pℓ(∇χhat·∇f))(V0·∇h)−(V0·∇f)Pℓ(∇χhat·∇h)]].
This is exact polynomial integrand for all terms of chosen OU-trial approximation, not actual interacting response. True semigroup defect δb·∇\hatP_s f can be priced by
 ||(P_t−\hatP_t)f||_p≤∫||δb·∇\hatP_s f||_p ds,
 ||∇(P_t−\hatP_t)f||_p≤∫e^{r_−(t−s)}||∇(δb·∇\hatP_s f)||_p ds
for true passive convexity lower r, standard BE and Duhamel with domains. For D^χ true vs OU trial D^χhat split residual ∇eχ·∇P_u f +∇χhat·∇(P_u−\hatP_u)f + change outer Propagator acting on ∇χhat·∇\hatP_u f. Pair after moving derivative via δV=0 or curl T to avoid full ∇D defect. Bounded char gives bounded base gradients; raw polynomial requires appropriate L4 products. Signed dual errors generally far tighter than direct triangular norms. None of these actual remainder moments paid yet.

## 5. Honest R5 nominal negative diagnostic

Only original two fixed 512-node passive mathematical Sobol rules (ROOTS 202612281701/1702), originally used prior Hodge/conditional controls; no physical trajectory or extra time data. χhat, V0 and coefficients fixed prior. Single camera orientation trial at .004 gives nominal −2.36269e−8/−5.86558e−8 (SD 4.61e−6/3.29e−6). Do not report this sign: exact cubic-group projection over 12 real conjugate representatives, justified because μ,χhat,V0 are invariant/equivariant, yields substantially lower SD but *flips first root*:
|lag|root0 raw W2 OU-trial|root1 raw W2 OU-trial|
|--:|--:|--:|
|.004|+2.3899163e−8|−6.3988209e−8|
|.008|+3.7099916e−8|−1.0633394e−7|
|.012|+4.3245613e−8|−1.3246498e−7|
|.016|+4.4854823e−8|−1.4664403e−7|
At .004 dynamic G term −1.25697e−9/−1.18234e−9, nominal static term drives sign discordance. Orbit SD of combined raw ~9.16e−7/8.25e−7. This nominal trial cannot distinguish sign and has no rigorous quadrature error. No physical outcome filtering.

Coexact double-Hodge tightening (§4) numerical scales on same rules: ||χhat V0|| nominal .55890/.52983, while ||S∇χhat|| .049683/.049665 (~11× smaller); r_W orbit bound .0006931/.0006885 after disjoint support quadrature. Signed static center (unscaled) −3.689706e−6/+9.482653e−6, nominal PSD half-radius1.721706e−5/1.709816e−5. This improves crude χV·r by >20× and gives the actual structural error interface, but even nominal radius still encloses0 both roots. At .004 raw W scale 2F, radius~1.12e−7 versus nominal 2.4e−8/6.4e−8. Existing rigorous Y norm, χ/V residual mixed correction, actual semigroup error, population interval for these polynomials all unpaid. No statistical confidence or strict actual sign is claimed.

Conclusion: exact interacting full movie physical mixed response now exists, eliminates χ2 and separates true sparse coexact trial + signed dual corrections. Current actual R5 nominal sign remains unresolved; Gaussian success cannot be transported by assumption. Next necessary step may be sharper simultaneous source-projection cancellation / actual ψ dual or bounded low-mode gradient transport; simply increasing static quadrature or ignoring residual is not scientifically useful. No Gate D.
