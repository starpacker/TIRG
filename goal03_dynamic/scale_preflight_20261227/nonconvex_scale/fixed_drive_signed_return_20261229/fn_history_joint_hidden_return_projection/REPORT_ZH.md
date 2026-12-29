# Common full five-frame movie: exact nested cut projection for C_o+D_o, actual measured p_B J_B polynomial conditional transfer

Original fixed-drive M1, same B detector, common b,c movie, actual h=.004. Based on collaborator TIRG_Phase03_hidden_return.md appendices (Library ref libfile_fde3_f-a209137dfd588191a724ff8841216978_47b7e4df25f48191bc71c39899f313f8). No new physical integration, no confirmation.

## 1. Exact actual cut-state conditional setup

Fix real exposure cut Z=full B noisy frame. Let x=full noiseless hidden field at cut, ν_z(dx)=ρ_s(dx)G_z(x)/m_Z(z) conditional mixture state, where ρ_s=(ρ_++ρ_-)/2 and G_z original independent cut Gaussian likelihood. Given x, conditional sign mean d(x)=(ρ_+−ρ_-)/(ρ_++ρ_-); playback direction independent of stationary marginal at cut. Thus augmented conditional law (σ,x)|Z=z has weights (1+σ d(x))/2 relative ν_z. d_Z=Eν_z d. Cut exposure reading fixed as part of test, assign it to one segment, other segment likelihoods exclude it (no repeated noise).

Let a_σ(x,dX),b_σ(x,dY) actual forward semigroup prediction kernels for pre/post windows in their respective orders; for a use physical forward chronological order corresponding to reverse playback pre-segment. Actual reverse prediction kernels aσ†,bσ† use true stationary adjoint on all gaps and same frame multiplications. Given full cut state and sign/direction, pre/post independent by stationary Markov property and independent readouts; conditioned only on Z and labels they need not be independent. Treat these as measure-valued functions; all formulas bilinear tensor either for arbitrary bounded tests O(z,X,Y) or first product tests then bounded measure equality.

Let Π_s f=σ E[fσ σ|Z=z] be orthogonal projection onto sign in conditional augmented Hilbert, Q_z=I−Π_s. For each direction ε, collaborator Cε+Dε at z equals exactly

 E_{σ,x|z}[(Q_z ℓ_ε)⊗(Q_z r_ε)].

This follows by subtracting Vε=Aε⊗Bε from true conditional product at full cut state. For ε=+ use ℓ_+=a†, r_+=b; ε=− use ℓ_−=a,r_−=b†. No low-rank assumption. Orthogonal projection onto sign alone (not constants), so remaining D equal-sign average is retained.

## 2. Exact joint residual half-difference: hidden sign products cancel twice

Define J a(σ,x)=a_{−σ}(x), not unitary in true conditional law if d≠0. Cross-sign mismatch δ_a=a†−J a, δ_b=b†−J b. Raw decomposition aσ=a0+σ a1, bσ=b0+σ b1. For no-δ difference, algebra under ν_z gives

 (1/2)[E(QJa⊗Qb)−E(Qa⊗QJb)]
 =Cov_z(d a0,b1)−Cov_z(a1,d b0),

 where Cov_z(F,G)=Eν_z F⊗G−E F⊗E G (tensor signed measure, not scalar variance). Equivalently Cov_z(M_a,b1)−Cov_z(a1,M_b), M_a=d a0+a1=E[s a_s|x], M_b likewise; hidden Cov(a1,b1) cancels exactly.

Important: M_a is fixed-playback marked conditional kernel, so E[M_a|Z] has norm bounded by p_B+J_B, NOT p_B alone. Define e_a(x)=E[s δ_a|x]; M_a†=d a0−a1+e_a. Thus time-even/odd marked kernels at FULL cut state are

 m_a=(M_a+M_a†)/2=d a0+e_a/2,
 n_a=(M_a−M_a†)/2=a1−e_a/2,

 and m_b,n_b similarly. Both TV≤1 pointwise. Actual observed Eν_z m_a=A_s(z), Eν_z n_a=−A_o(z) (pre sign convention); E m_b=B_s, E n_b=B_o. Hence ||E[m_a|Z]||_{L²_z(TV)}≤p_B, same for b; ||E[n_a|Z]||≤J_B and b. This uses actual full B labels, not replacing hidden state norm by p_B. Follow collaborator definitions U=E[s|Y^B], V=E[sε|Y^B], ||V||≤J_B.

Rewrite no-δ covariance as
 Cov(m_a,n_b)−Cov(n_a,m_b)+½[Cov(M_a,e_b)−Cov(e_a,M_b)].
Now ADD exact mismatch Qδ terms (1/2)[E(Qδ_a⊗Qb)−E(Qa⊗Qδ_b)].
All conditional mean product subtractions in e covariance and Qδ terms cancel identically. At fixed full state conditional sign weights, the complement of s gives
 Eσ[δ_a⊗b|x]−e_a⊗M_b=(1−d(x)²) δ_{a,0}⊗b0,
 and similarly other arm. Thus complete actual cut residual half-difference (collaborator C_o+D_o) obeys

 **C_o+D_o = ∫ν(dz){ Cov_z(m_a,n_b)−Cov_z(n_a,m_b)
 +½ Eν_z[(1−d(x)²)(δ_{a,0}⊗b0−a0⊗δ_{b,0})] }.** (1)

Every term is a signed kernel. This nested projection removes pure visible sign products and additional cross terms at complete hidden cut state. No assertion conditional independence given Z. In particular residual mismatch carries nonsingular weight 1−d²; vanishes on saturated state label, and vanishes if reverse equals opposite drive. This is stronger than separately bounding C and D or treating sign-swap unitary.

## 3. Real measured p_B J_B bound for arbitrary bounded test: fixed visible polynomial component of n

Use whitened latent cut visible x_vis (gains absorbed by original noise scale), Z=x_vis+N with independent standard Gaussian. Fix finite original visible polynomial basis ψ_j(x_vis), e.g. fixed degree; orthogonal projection in actual unconditioned state law ρ_s, not Gaussian reference. Gram G_{ij}=Eρ_s ψ_iψ_j positive definite for independent polys by actual elliptic full support. Let polynomial projection of measure-valued n_b be
 w_b(x_vis,dy)=Σ_j ψ_j(x_vis)c_j(dy),
 c_j=Σ_k (G^-1)_{jk} Eρ_s[n_b(dx,dy)ψ_k(x_vis)] (notation E over x only).

For polynomial ψ, Gaussian Hermite inverse ψ̃(Z) obeys E[ψ̃(Z)|x]=ψ(x_vis), fixed degree and exact original noise. Cut noise independent of prediction kernel given x, hence moment signed measure
 E[n_b ψ]=E[ψ̃(Z) E(n_b|Z)].
So
 ||c_j||TV≤J_B Σ_k |(G^-1)_{jk}| ||ψ̃_k||_{L²(m_Z)}.
Same for n_a. **No bound on hidden n_b norm required; coefficient determined by actual observed J_B projections** even if hidden residual large.

For m_a conditional polynomial weighted response, define marked density P(z,dx_window)=m_Z(z)E[m_a|Z=z](dx_window). Actual p_B bound
 ||P/√m_Z||_{L²_z(TV_window)}≤p_B.
Cut detector transfer yields exact for any polynomial ψ of whitened latent:
 m_Z E[m_a ψ(x_vis)|Z]=ψ(z+∂_z) P
 (product operators commute across coords, repeated index includes ordinary commutator inside composition). This is Gaussian differentiation under actual marked density, no Gaussian dynamics. Thus marked conditional covariance
 Cov_z(m_a,ψ)=E[m_a ψ|Z]−E[m_a|Z]E[ψ|Z]
 can be bounded by actual p_B times polynomial moment/analytic derivative cost.

For rigor, collaborator curl/movie.md analytic derivative lemma applies also in complex Banach space L²(dz/m_Z; TV of window measures): P has densities in window variable owing independent Gaussian frames, so can use Bochner integrals and complex L¹(window) norm. Analytic shift in any real unit direction e:
 P(z+t e)/m_Z(z)=E[m_a exp(−t N_e−t²/2)|Z=z].
Pointwise conditional TV ≤E[||m_a||TV |exp| |Z], and mark TV≤1. Complex t yields norm≤exp(|t|²/2). For real t, translate integral and use density-ratio Hölder as collaborator:
 ||P(·+t e)|| weighted ≤ d0^(1−2/q) b0^(2/q) exp((q+1)t²/4), d0=||P|| weighted≤p_B, b0=||E[m_a|Z]||_{L4(TV)}≤1; ratio Lq under m_Z follows Gaussian shift and conditional Jensen. Truncate Taylor at n≈1+log(1/d0), real interval radius~(1+log(1/d0))^-1/2; complex disk tail and scalar duality trigonometric-polynomial derivative bound give, for any fixed order k, 
 ||(∂^k P)/√m_Z||_{L²_z(TV)}≤C_k d0(1+log(1/d0))^{3k/2}.
For mixed derivatives use polarization; case d0=0 implies P=0 as measure density, derivatives zero. This norm proof only uses Banach triangle/Hölder and scalar linear functional Cauchy, not Hilbert internal product. Alternatively root finite-order L¹ Gaussian interpolation gives direct TV bound with arbitrarily small power loss, sufficient here. Arbitrary fixed higher Lq bounds for derivative ratios follow true Gaussian Hermite conditional formula, independent of hidden dynamics. Multiplication by z polynomial and E[ψ|Z] uses observed true fixed-order moments + Hölder interpolation; for any fixed power loss as small as desired, fixed large q suffices. Under subpower fixed-order standardized cut moments and finite-power lower p_B, resulting integrated TV bound ≤p_B R^{o(1)}; if not, retain explicit moment/Gram constants. No uniform inverse moments assumed.

Consequently rank-free (arbitrary bounded O) visible polynomial part of first signed class in (1),
 ∫ [Cov_z(m_a,w_b)−Cov_z(w_a,m_b)] dν,
 has TV upper ≤p_B J_B × actual fixed polynomial Gram inverse/Hermite/derivative/moment costs. It is ≤p_B J_B R^{o(1)} if the chosen fixed finite polynomial Gram inverse and standardized cut moments are subpower, p_B finite-power lower. This is a real observable quotient improvement for conditional cut transfer, not an artificial duplicate observable. It requires no extra leg or samples. Remaining covariance with n_a−w_a,n_b−w_b is true hidden/nonpolynomial innovation and may be leading; no claim exact finite polynomial representation of full reached windows. Original critical Gram lower itself not yet proved. This is one additional paid component under stated physical conditions, not complete K_t.

## 4. Actual physical residual mismatch and low feedback

Cross-sign δ_{aσ}=aσ†−a_{−σ}, etc, true window mismatch, zero at terminal likelihood. Telescope each actual gap with Lσ†−L_{−σ}=2∇ℓσ·∇ (ℓσ=logρσ/μ_passive), as prior full movie proof; keep true detector multipliers. In (1) after z integration weighted (1−d²)ρ_s=(1−σd)ρσ, bounded factor ≤2 in own sign arm. For separable test, pair δ with actual signed cut weight G_z(1−σd) times other forward mean and use true adjoint Duhamel, actual Hodge projection with ρ_s[(1+σd)G+σ∇d]. Arbitrary bounded O kernel equality by linear test, no unproved uniform derivative bound for x-dependent test or low rank. Neither conditional hidden variance nor density ratio assumed bounded.

Stronger exact even/odd mismatch PDE on each free propagation interval: define m_geo=½log(ρ+ρ−/μ_passive²), l=½log(ρ+/ρ−), C=2∇m_geo∇, D=2∇l∇, B=F∇ physical active. Write forward p,q even/odd sign averages, reverse p†,q†; δ0=p†−p,δ1=q†+q. Then
 ∂δ0=(L0+C)δ0+(−B+D)δ1+C p−D q,
 ∂δ1=(L0+C)δ1+(−B+D)δ0+D p−C q.
At each common visible frame multiplication same for both sign components, so mismatch multiplies by same likelihood, no source jump. True even stationary score obeys L_* m_geo=j·∇l (collab kernel.md). Also exact favorable initial weight
 (1−d²)∇m_geo=(1−d²)G−d∇d, (1−d²)∇l=∇d.
Thus δ0 mismatch driven by true even stationary product/odd gradient×odd forward message, plus true odd-return δ1 feedback. Weight favorable at cut but cannot commute through evolution; no uniform control inferred from stationary identity alone.

For a fixed high shell H disjoint observed modes, one can refine Q residuals by conditional projection Π_L onto (all low cut x_L, sign, Z). Π_L commutes with Π_s (s measurable), gives exact orthogonal split of conditional Q covariance into low-feedback and high-innovation parts. Actual high tangent contraction applies to high gradient of reached windows; at visible frame high derivative multiplication only (initial high derivative zero), in gaps high propagation is forced by true low response. It may suppress direct high memory, but cannot bound actual conditional high covariance without genuine stationary conditional Poincare or copied-state interpolation price. Such gap not proved for actual active law. Existing mass-free angular commutator/hidden rank-one self-return removes explicit physical sources for power directions; arbitrary reached common window kernels retain low nonlinear feedback, mixed sum/diff legs, reverse scores. Pure radial/homogeneity cancellations cannot identify remaining n innovations or δ0.

Therefore exact joint C_o+D_o identifies specific true physical debts: hidden/nonpolynomial odd prediction covariance with measured-sign-marked prefix/suffix, and even cross-sign mismatch with favorable weight. The fixed visible polynomial component has actual p_BJ_B TV price under explicit Gram/tail assumptions. Full common H_bc also needs relative density/observed tail for TV→L², and full A third-mode increment separately. No claim Gate D or uniform Jp. No new integration.
