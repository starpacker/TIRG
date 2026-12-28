# 真 parity mixture 弱 Q gap 审计：实际 reached dP_t f 与低条件 score residual

Mathematics-only independent audit `tirg_active_reachable_weak_q_gap/REPORT_ZH.md` and connection to exact high mixed cancellation. Physical normalized ψ=X/√R,V=R³,D_eng=R²/V, η=cR² for true safe passive high conditional ν_x, true μ_s conditional ρ_x, G_H=∇_H log(ρ_s/μ_pass). No likelihood ratio comparison assumed globally. No actual physical acquisition.

Square-root lift g=f−Eρ(f|low), mean estimate |Eν g√h|≤||g||ρ H_x, H_x²=∫(√h−1)²dν. Hence (1−H²)||g||²≤Varν(g√h). Passive conditional BL and product gradient with ∇_H g=∇_H f, constant (Vc)^−1=D_eng/η. For Young ε=1 gives exact
    ||Q_s f||² ≤(2/η)D_eng E||∇_H f||² + E[H_x² (Q_s f)²] +(D_eng/2η) E[(Q_s f)² ||G_H||²].
Conditional LSI KL≤(2Vc)^−1 Eρ_x ||G_H||² and H_x²≤KL, bounded f≤M ⇒ Q_s f≤2M. First fee ≤2 M²D_eng/η E||G_H||², second same. Thus root additive weak bound
    ||Q_s f||² ≤(2/η) D_eng E||∇_H f||² + (4M²D_eng/η) E||G_H||².
Constants/sign correct, no positivity assumption on 1−H² if retaining additive correction. Actual sign-mixture structure accounted directly, so separate arm sign-gap absorption earlier is alternative not required here. It does not establish a full Q form gap for all unbounded vectors or positivity of η in actual active conditional density.

## Actual reached product dP_t f

Use P_t actual reversible parity-mixture Markov generator L_s (not Q-compressed), f bounded M. Both P_t f and d P_t f bounded M because |d|≤1, Markov contraction. Weak Q transfer directly for d P_t f with product gradient:
    D_eng E||∇_H(d P_t f)||² ≤2D_eng E||∇_H P_t f||² +2M² D_eng E||∇_H d||².
Integrate true stationary reversible energy ∫₀ʰ D_eng E||∇ P_t f||²≤Varρ_s f/2, obtaining
    **∫₀ʰ ||Q_s(dP_t f)||² dt ≤(2/η)Varρ_s f
              +(4M² h D_eng/η)(E||∇_H d||²+E||G_H||²).**
This pays an actually reached product appearing in corner mixed source, not arbitrary Q-compressed semigroup sup norm. Endpoint t=0 can use same weak bound with explicit actual ∇(df) norm; integrated result gives no independent pointwise endpoint. For S_Q=e^−tH_Q use only genuine L² contraction unless reachable bound proven; no Markov or L∞. No uniform scaling if parity score energies grow like η or faster. True bounded first-frame detector likelihood f fits this, raw radial S_i unbounded requires weighted fees/tail.

## Exact low conditional derivative in retained residual R*

From integrated mixed high cancellation, for any actual reached f,
    R_f^*=Q[2D_eng ∇d·∇f−L_s P(df)].
Let q=P(df) low, S_L^cond=∇_L logρ_s(H|L) actual high conditional dependence on low. For centered high test φ, conditional derivative E[∇_Lφ|L]=−E[φ S_L^cond|L], exact conditional IBP. Then reversible Dirichlet pair
    〈φ,Q L_s q〉=−D_eng E∇_Lφ·∇_L q=D_eng E φ S_L^cond·∇_L q.
Therefore exact source
    Q L_s q = D_eng Q[S_L^cond·∇_L q].
Full true conditional score expressed via passive physical force U_L and actual relative score G_L:
    S_L^cond=−V(U_L−Eρ_s[U_L|L])+(G_L−Eρ_s[G_L|L]).
Also exact conditional derivative
    ∇_L q=P[∇_L(df)]+Covρ_s(df,S_L^cond|L).
Hence no pure high-score bound pays this entire low residual. True physical force fluctuation and low relative score with weighted ∇ q enter, and q derivative itself uses actual conditional response. First R* term 2D_eng∇d·∇f also requires weighted overlap (unweighted fields separately not enough for L²). Q-only high instantaneous dVa and far boundary canceled in prior report, but these low residual terms and actual P/Q feedback still independent. Even with small reached Q(df), cannot infer small Q L_s P(df) unless actual conditional force/score response paid. Full passive B-block bounds on bounded finite retained gradient apply to conditional passive U_L only, not this actual low score. This is exact missing physical term for one-frame radial mixed source; no new sampling/critical claim.
