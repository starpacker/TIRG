# 真被动逐壳 marginal：effective third derivative 的 transported cubic、trace 重写与薄壳 Schatten 价格

Mathematics-only, no physical data or integration. True normalized passive quartic Gibbs V=R³, U(x,y,z) original local potential, x fixed low, y retained safe A, z eliminated safe B rank b, n_B=b/V. Actual Ueff(x,y)=−V⁻¹ log∫exp(−VU) dz. Conditional μ_z at fixed (x,y), actual high Hess ≥cI. Complements tirg_passive_shell_marginal_gap and its HESSIAN_TRACE_ADDENDUM. No claim full RG iteration, active conditional or true fixed-h dynamics.

## 1. Exact transported third derivative

At fixed y let G:A→B, G_i=∇_z U_i=(ũ/2)P_B M_{Ψ²}e_i, Ψ=x+y+z. Conditional positive Witten D_B=−L_z/V+H_zz, H_zz=Hess_z U. W=D_B^-1 G, W_i=W e_i. For a retained direction w fixed wrt z, W_w=Ww, T_w=D_z W_w. These are exact conditional Poisson gradients (T_w symmetric Hess matrix of scalar inverse), no scalar inverse approximation. Actual Helffer–Sjöstrand V Cov(f,g)=E_z〈∇ f,D_B^-1 ∇g〉. Define F_w=Ψ(w−W_w), with w,W_w spatial fields. Differentiate Witten equation in eliminated coordinates:
    D_B^(2) T_w = ũ P_B M_{F_w} P_B,
    D_B^(2) = −L_z/V + H_zz·+·H_zz.
Because ∇_z G_w=ũP_B M_{Ψ w} P_B and third derivative contraction of original quartic is ũP_B M_{Ψ W_w}P_B. All operations actual conditional true potential, no effective quartic assumption.

Differentiate conditional log partition: Ueff'''_{ijw}=E U'''_{ijw}−V[Cov(U_ij,U_w)+Cov(U_iw,U_j)+Cov(U_jw,U_i)]+V²cum(U_i,U_j,U_w). Exact double HS for centered f,g,h:
    V²cum(f,g,h)=E[∇²f(W_g,W_h)+∇²g(W_f,W_h)
                 +∇f·(D W_h W_g)+∇g·(D W_h W_f)].
This follows by first applying HS to (f−Ef)(g−Eg),h, then to each remaining centered factor. U_i source gradients G_i. Hence all local covariance and first cumulant terms combine to
    **Ueff'''[w] = ũ E[P_A M_{F_w} P_A]
       −ũ E[P_A M_{F_w} P_B W + adj]
       +E[G* T_w W + adj].**                                  (1)
No large third-order tensor aggregation. E conditional, all signs retained. Also local multiplier ũ E F_w=(ũ/2) ∂_w E Ψ² by direct conditional derivative. This is effective local curvature derivative, not automatically equal original local multiplication or small.

Independent check symmetric transported expression: product integration by parts in Gibbs,
    E[(D_B W_i)^T T_w W_j + W_i^T T_w (D_B W_j)]
      = E[W_i^T D_B^(2)T_w W_j]+(2/V)E Tr(T_i T_w T_j).
Proof expand gradients of T_w W_j under −L_z/V; derivatives of T_w regroup as −L_z/V applied to T_w, mixed gradients give two terms; Hess left/right from D_B. All T_i symmetric as W_i gradient of scalar Poisson inverse. Substitute source D_B^(2)T_w to see (1) is same as
    **ũ E ∫ Ψ (v−Wv)(h−Wh)(w−Ww) + (2/V) E Tr(T_v T_h T_w)**
for arbitrary retained v,h. Thus parent transported cubic formula exact. In reverse, the trace tensor as matrix can be priced using (1): (2/V) trace term = E[G* T_w W+adj−ũ W*P_B M_{F_w}P_B W], avoiding explicit A→Sym(B) tensor operator count. This matters because rank b of W alone would not control arbitrary derivative tensor rank.

## 2. Conditional thin-shell Schatten estimates once F_w local moment paid

Notation Lp joint μ_z|y/actual marginal y and normalized spatial torus as appropriate. For fixed y and q≥1, finite rank projection trace Jensen gives
    ||P_A M_f P_B||_{S_q} ≤ b^(1/q) ||f||_{Lq(space)},
    ||G||_{Lq(μ_z;S_q)} ≤ (ũ/2)b^(1/q)||Ψ||_{L2q(μ_z×space)}².
True conditional Witten Feynman–Kac/Trotter semigroup bound (left/right matrix contraction) implies
    ||W||_{Lq S_q}≤c^-1||G||_{Lq S_q},
    ||T_w||_{Lq S_q}≤(ũ/(2c)) b^(1/q)||F_w||_{Lq}.
No change to actual potential; first formula for rectangular W right A left B, left drift-Hessian contraction and right identity. Last formula from D_B^(2) exact tensor equation in §1. All finite-R cutoff moments assumed where displayed, can localize. For joint y integration use Hölder again across y after conditional matrix triangle, equivalently product norms with total exponent 2p or 3p.

Thus the two explicitly nonlocal terms in (1), normalized matrix source norm,
    (E_y ||Ueff'''[w]−ũE P_A M_{F_w}P_A||_{S_p}^p/V)^(1/p)
    ≤ n_B^(1/p) [ (ũ²/c)||F_w||_{2p}||Ψ||_{4p}²
                   +(ũ³/(4c²))||F_w||_{3p}||Ψ||_{6p}⁴ ].       (2)
First via two-factor Schatten Hölder S2p, second via three-factor S3p and conditional expectation. Same n_B^(1/p) bound for trace tensor rewriting by adding W* M_F W term with coefficient ũ³/(4c²) (third product). Local multiplier itself ≤ũ n_A^(1/p)||F_w||_p normalized, not necessarily small. For comparing to original local U'''[w], extra multiplier −ũE Ψ W_w must be priced. Therefore rank suppression is genuine conditional on actual local F_w moment, not simply Hess C trace. Even if uniform, per-shell n_B^(1/p) (p>1) does not automatically sum over many shells; cannot claim closed RG accumulation without additional signed summation.

## 3. Centered fluctuation of W_w is paid; mean response not

Actual conditional strong convexity gives for p≥2
    ||W_w−E_z W_w||_{Lp(μ_z×space)}
      ≤ √[(p−1)/c] n_B^(1/2−1/p) (E_z Tr|T_w|^p/V)^(1/p)
      ≤ C_p √n_B ||F_w||_{Lp}.
Derivation scalar conditional Lp Poincare/LSI applied pointwise, evaluation vector norm √b and trace Jensen same as high Poisson estimates. Unlike previous x=0 fixed low charge symmetry, general conditional y need not make E_z W_w=0. It is exact m_w=−∂_w E_z z, actual conditional mean response. Differentiating conditional stationarity E_z ∂_z U=0 gives
    A_B m_w=(ũ/2)P_B E_z[Ψ²(w−W_w)],
where A_B=diag(K'+r̃) (safe). Indeed derivative of E Ψ³ is 3E Ψ²(w−W_w) by HS. Rearranging term m_w produces positive linear operator A_B+(ũ/2)P_B M_{E Ψ²}P_B, with forcing w and centered fluctuation. Provides Hilbert bound, but inverse of projected multiplication not known uniform on local Lp. Sharp high B projection alone does not have uniform arbitrary Lp norm. Rank fraction and scalar BL do not guarantee ∥m_w∥_{local,p} or ∥Ψ m_w∥. Need actual mean-response regularity/weighted direction, perhaps joint y integration with outer Poisson structure. Treating conditional mean as zero would erroneously close proof.

## 4. Additional true joint deterministic-direction small L2, not random Poisson w

At x=0 joint A+B both safe, translation-invariant true Gibbs full high (non-Gaussian). Q_k=(Ψ²)_k, k≠0, exact E Q_k=0, BL in normalized physical gives E|Q_k|²≤4 E||Ψ||²/(cV)=O(1/V). Different charges orthogonal by translation. B and A disjoint, so for any deterministic w in A (regardless high/low frequency),
    E_y,z ||G w||² = (ũ²/4)Σ_{k∈B,a∈A}|w_a|² E|Q_{k−a}|²
                  ≤C n_B ||w||².
Conditional Witten inverse contraction yields E||W_w||²≤c^-2 E||G w||²=O(n_B)||w||². Thus joint spatial L2 mean m_w and response suppress by √n_B for fixed parameter direction. If w finite fixed charges with bounded ℓ1, joint Hilbert Lp analog via Lp BL for each charged Q_k (p fixed) likewise O√n_B. This is actual interacting result not Gaussian selection. It does NOT apply to retained Poisson direction w(y) correlated with W; translation orthogonality cannot be moved past random coefficients. Also Hilbert Lp does not imply local spatial Lp in high dimension. A deterministic charge direction bound alone is insufficient for the effective Witten bootstrap.

## 5. Exact sufficient interface and limits

To continue original high Schatten bootstrap after one marginalization, enough to prove outer/joint actual F_w L^{3p} bound in terms of retained w gradient energy and source, with controlled conditional mean m_w. Then (2) prices explicit nonlocal terms, and local multiplier derivative u E F_w controlled in same moments. Existing passive convexity/marginal Hess trace ensure gap but not that local mean response bound for correlated w(y); small shell nonlocal normalized estimates cannot yet be summed without checking p and shell count. Preserve explicit higher derivative/memory debt; no passive-to-active extrapolation, no true conditional active gap, no physical sampling or Gate D PASS.
