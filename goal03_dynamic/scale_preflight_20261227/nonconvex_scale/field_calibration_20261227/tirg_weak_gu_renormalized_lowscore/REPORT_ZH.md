# 原 b,c 隐藏低三模的 weak-gu 静态 score：严格非局域余项数值证书（纯数学格点和）

基于独立 exact weak quartic derivative of physical active score at u=0 (true Gaussian passive reference). 不是原 u=1 的动态物理模拟；以下只对显式有理级数做有限算数和严格尾界。目标判断高圈生成的局域立方 score 经物理 field/mass shift 移除后，剩余是否仍随原 low triad 不同而变化。固定 m>0，q_p=9|p|²+m，实际 R→∞ 顺序为先固定外部 charge a。原 b=(1,1,0), c=(1,2,0) up to signs, hidden b−c=(0,−1,0), b+c=(2,3,0)；cubic symmetry 对这些 norm/charges 保持。未改变实验帧距或验收。

## 1. Exact renormalized static coefficient

Agent physical static weak-gu pair identity (k=p+a):
 P_pair/q_a = [(K_a−K_k)/q_p+(K_a−K_p)/q_k]/(q_p+q_k+q_a).
Add local leading term:
 G_a(p)= (1/2) P_pair/q_a + (1/4)(1/q_p+1/q_k)
       =[3q_a(q_p+q_k)−(q_p−q_k)^2]/[4(q_p+q_k+q_a)q_p q_k].
Strict positive since (K_p−K_k)^2≤K_a[2(K_p+K_k)−K_a]≤2q_a(q_p+q_k). Absolutely convergent tail O(|p|^-4).

For full original UV B_R both internal p,k retained, sharp outer loss proved by lattice-line weighted boundary:
 **r_a = lim_{R→∞}[F_R(a)/q_a + (1/2)Σ_{p∈B_R}1/q_p]
          = Σ_{p∈Z³} G_a(p)+π|a|/18.**
This includes exact outer surface mismatch (nonanalytic |a|); for an isolated symmetric at-least-one shell, inner addition cancels outer O(1), but full original retained sum still carries external surface and low bulk. Do not confuse shell partition with full residual.

Symmetrize over a+b+c=0 ordered rank3 coefficient, divide L0 eigen Q_low=q_a+q_b+q_c. After subtracting common local cubic −S_R^q/6, residual coefficient is
 **r_tri = [q_a r_a+q_b r_b+q_c r_c]/[3(q_a+q_b+q_c)].**
Free common scalar shift of cubic score can change both triads equally, not their difference. This does not claim actual independently calibrated dynamic mass/field compensation only one-dimensional; it shows a single local scalar coefficient does NOT contain this entire perturbative static response.

## 2. Strict arithmetic and tail bound

Use p ball |p|≤M=20 (33,401 integer vectors; p+a need not within M because sums converge over full lattice). m rational (original comparison m=2.974 and separate static matched Gaussian reference m=2.9078145815721927, exact quoted decimals). q's rational. For each nonnegative G term compute floor and ceil at 10^-14 using exact integers, then sum. No floating roundoff enters intervals. 
For |p|>M>2|a|, positivity and
 G_a≤3q_a/(4q_p q_{p+a})≤q_a/[108(1−|a|/M)^2 |p|⁴].
Lattice tail by disjoint unit cubes (δ=1≥√3/2):
 Σ_|p|>M |p|^-4≤(1+1/M)^4 ∫_|x|>M−1 |x|^-4 dx =(1+1/M)^4·4π/(M−1).
Use rational π in [3.14159,3.14160], upper/lower rational square root |a| from integer isqrt, all tail/boundary bounds outward. Exact equations, proof and generated ledger verify.py, LEDGER.json. Final decimals below rounded outward deliberately.

| charge a | original comparison m=2.974, r_a | static matched Gaussian m=2.90781458..., r_a |
|---|---:|---:|
| (0,1,0) | [1.24729,1.34606] | [1.24956,1.34779] |
| (1,1,0) | [1.74225,1.92305] | [1.74595,1.92618] |
| (1,2,0) | [2.77684,3.22951] | [2.78228,3.23434] |
| (2,3,0) | [4.46843,5.79750] | [4.47523,5.80357] |

For **the two actual hidden low triads** of the b,c powers:
| triad | m=2.974 residual coefficient r_tri | matched m residual |
|---|---:|---:|
| b,c,b−c | [0.76078,0.87074] | [0.76259,0.87241] |
| b,c,b+c | [1.24540,1.57176] | [1.24770,1.57394] |

Intervals strictly separated in both references, gap at least .37466 and .37529 respectively (by displayed endpoints). The second hidden triad requires original R≥4 cutoff; statement is R→∞ fixed a, not R3 presence. This is a **rigorous nonconstant residual** for the actual targeted low charge choices after removing single local cubic scalar, not merely nonconstant for arbitrary theoretical charges. It is a static score derivative on true passive interaction path at u=0, not a measured actual time-arrow coefficient.

## 3. Implication and limits

A UV-only proof of local cubic removal cannot force whole pure J² competing source away: finite low triad pure g² coefficient already nonzero in OU matched reference, and the physical weak-gu static score has strict fixed-charge residual differences even after local high gradient subtraction. Full g²u finite-time signed response also includes dynamic quartic insertion and corrected v1, so these residuals may cancel in complete movie; actual u=1 nonperturbative critical family and physical p/J eigenfield normalization not determined. Do not count this as Gate D pass or alter gate. Necessary next step is actual signed full one-frame b,c response for these modes, not further generic high norm. No new physical integrations.
