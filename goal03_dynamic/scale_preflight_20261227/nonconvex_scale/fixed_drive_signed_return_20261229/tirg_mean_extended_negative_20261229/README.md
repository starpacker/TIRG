# B06: rigorous extension of the actual positive mean to more negative mass
2026-12-29. Original zero-field continuous M1, fixed positive physical drive a_g=.18√3, unchanged real Fourier cutoff and noise. No new observations. Builds on [D-B06 worker mean theorem](https://github.com/starpacker/TIRG/blob/082b81ba566886b5daee9e1b5816a83697e78449/reports/TIRG_BOUNTY_D-B06_worker/round3/xi/MEAN_ZH.md). Its certified window was τ≥−.075 up to 1, mean >.015. We extend toward negative mass by exact synchronized-OU inequality and certified piecewise quartic minima instead of a single global quadratic Gram majorant.

**Actual asymptotic result:** For arbitrary τ_R in [−.102,−.1], liminf m_R>.005, and for τ_R in [−.1,−.075], liminf m_R>.021. Combining with the earlier theorem, zero or negative active mean is excluded throughout [−.102,1], with uniform lower >.005 (positive arm; negative arm by reflection). In particular [−.102,−.075] is a new window, 36% farther into negative bare physical mass than former −.075. This is not a proof of bounded or divergent centered susceptibility: a nonzero mean may coexist with centered critical fluctuations. The main negative-mass feedback problem still needs actual B₀ vs Λ.

## 1. More general same-noise inequality (no density replacement)
As in the cited theorem, couple original ψ to a linear OU y with rate r and same Brownian noise. Their actual coupled invariant law has the prescribed two marginal laws; no independence. Let w=ψ−y, m=Eq, A=18a_g. For λ>0, use (w−λ)²/2 in the noise-free difference equation:
 E[(w−λ)(ψ³+18τψ−18r y)] +162 E|Dw|²
 = A E[(w−λ)|Dψ|²].
Here and below expectations include spatial integration. Let g_R=E|Dy|², H=|Dy|²−g_R, as in worker's proof, so lim g_R=g and E H²=2g_R²/3. The OU mean power v_R tends to v; v=(4π/9)[1−√(r/9) arctan(3/√r)], g=(4π/3−rv)/9. The zero Fourier leg of H contributes o(1) to E wH, and the other legs obey |E wH|≤√(.85 E|Dw|²)+o(1) by the original ball overlap bound; keep the original proof of that bound.

Move the negative term −Aλ E|Dw|² from the expansion to the left, increasing dissipation to T=162+Aλ. Split T into proportions i,j,k>0, sum1. Set d≥A²/(4T). For the first portion, E[w|Dw|²]=−E[w² D²w]/2, giving fee d E w⁴/(4i). For the second, the mixed term fee is (4d/j) E[(w−λ)² |Dy|²], bounded by
 (4d/j){g_R(Ew²−2λ m+λ²)−2λ E[wH]+u E[(w²−b)²]+E H²/(4u)}.
Here b is an analysis constant and E H=0. Keep the signed E wH term and pay it jointly with the direct A E wH against the third dissipative portion:
 fee (A−8dλ/j)² .85/(4Tk)+o(1).
Hence define limiting constants
 c0=(4d/j)(g λ²+u b²+(2g²/3)/(4u))+(A−8dλ/j)² .85/(4Tk)
 c2=(4d/j)(g−2ub), c4=d/(4i)+4du/j, β=1−c4.
The resulting inequality is
 E[(w−λ)(ψ³+18τψ−18r y)−c4 w⁴−c2 w²]
 ≤ (A−8dλ/j)g m−Aλg+c0+o(1).
All fees preserve true cross terms or upper bound their Young costs. The estimates permit passing to subsequential limits by the inherited uniform moments and convergence of OU marginals; liminf bounds do not assume any particular stationary state interpolation with τ.

Add Lw to the left and remove the pure y odd terms (OU marginal exact). The pure term −λ E y³ and −18λ(τ−r)E y vanish. The remaining polynomial is
 P_τ(w,y)=β w⁴+(3y−λ)w³+(3y²−3λy+18τ−c2)w²
 +[y³−3λy²+18(τ−r)y+L−18τλ]w.
With B_τ(y)=−min_{w∈R}P_τ(w,y)≥0, we obtain the actual mean lower bound
 [L+(A−8dλ/j)g] m ≥ Aλg−c0−E_{y∼N(0,v)}B_τ(y)+o(1).
Only this comparison integral is Gaussian, not the physical joint law. The pointwise minimum allows arbitrary dependence of w on y. The denominator is strictly positive by the certified constants.

## 2. Directed interval certificate of the Gaussian integral
One set of constants is frozen for all three endpoints: r=.1086, λ=1.0367, i=.27464, j=.54885, k=.17651, u=.07456, b=.92134, L=.07473, d=.046916; 5.6118<A<5.6121. The same exact r, λ and all constants are used between endpoints. 
The standalone check.mjs uses exact BigInt fixed-point arithmetic (10^-15 grid, directed floor/ceiling), Machin π with arctangent alternating series, square-root integer enclosures, and rational coefficient bounds. No statistical or floating quadrature evidence is accepted. It integrates z=y/√v over [−8,8] in intervals of width .00025. For each z interval, enclose y, all polynomial coefficients and obtain an interval-uniform lower quartic on w≥0; on w≤0 use u=−w and reverse odd coefficients. Compute the minimum lower by exact Bernstein subdivision on [0,W]. W is checked with βW≥3|B|, βW²≥3|C|, βW³≥3|D| from the chosen coefficient lower bounds, making the polynomial nonnegative for w≥W. Initial Bernstein coefficients use exact formulas with downward rounding, and midpoint de Casteljau arithmetic is outward down. A floating cubic-root proposal supplies a candidate threshold **only**; every threshold must be certified by exact subinterval Bernstein coefficients, otherwise the script throws. The midpoint subdivision can never accept on the basis of the floating guess. For each z bin multiply the certified cap by its enclosure of Gaussian probability using maximum interval density, 1/√(2π)<.398943, and e^-x≤(1+x/4096)^−4096 with outward rounded squarings.

Tail |z|≥8: using √v<2, λ<1.1, rational checks of remaining coefficients give |B|≤7|z|, |C|≤14z², |D|≤12|z|³, β>.9. Split βw⁴ into three equal parts. By maximizing the cubic, quadratic, linear opposing terms one at a time, their total costs are ≤20000 z⁴: cubic cost <4(7|z|)^4, quadratic cost <(14z²)^2, linear cost <30z⁴ (maximize 12x−.3x⁴ for x≥0; max<30). Gaussian tail moment ∫₈^∞ z⁴φ(z)dz ≤ (8³+3·8+3/8)φ(8). This pays both tails with upper 1.284e−7 (using rounded arithmetic). The code verifies constants, tail coefficient inequalities and positivity. Endpoint results:
| τ | E B_τ upper | numerator lower | denominator upper | m lower |
|---:|---:|---:|---:|---:|
| −.102 | 2.097296227184 | .012529879170 | 2.287415376824 | .005477745448 |
| −.100 | 2.060233599215 | .049592507139 | 2.287415376824 | .021680586587 |
| −.075 | 1.689019287049 | .420806819305 | 2.287415376824 | .183966070862 |

The expectation budget for P at intermediate τ is the convex combination of the two endpoint pointwise bounds (P affine in τ, all other constants fixed), using the actual joint steady law at that intermediate τ. Thus no interpolation of actual stationary measures is needed. Same-noise OU parameters are proof devices, not a modified model or acquired data.

## Scope
The stronger negative-mass window rules out a zero/negative mean under the original fixed drive. Centered susceptibility and physical critical time could still diverge at a *nonzero* mean. Do not infer sign of B₀−Λ, no critical point, or Jp dominance from this result. Gate D OPEN. No calibration branch or new source selected.
