# Conditional positive reference with exact gradient gauge

This is a static conditional-reference method, not a new actual current or camera KL bound. Same original 123-mode continuous active steady law. Write the exact third-score polynomial G=∇V and hidden-centered potential x=V−πγ V. For any even degree m, p_m(x)=Σ_{k=0}^m x^k/k! is strictly positive and convex, because p_m''=p_{m−2}>0 (m≥2); thus Z(Y)=πγ p_m(x)≥p_m(πγ x)=1. This is a rigorous conditional normalization, with no estimate of a rare denominator and no nonnormalizable e^V reference. Define ν_{m,H|Y}=p_m(x)γ_{H|Y}/Z(Y).

For d_m=πγ[p_m OD]/Z, put A=OD−O G, T=πγ x^(m+1)/(m+1)!. Using p_m−p_m'=x^m/m! and differentiating γ's independent hidden integral,

    d_m=∇_Y(πγ V)+∇_Y log Z + [πγ(p_m A)+∇_Y T]/Z,
    d_m−∇_Y[πγ V+log Z+T/Z]=πγ(p_m A)/Z + T∇_Y Z/Z².

Large conservative response is therefore removed by a *known gradient* before norms. Because S(Y)=πμ Ov is orthogonal to visible gradients under the physical μ, an upper for d_m−∇ψ plus πμ OD−d_m suffices. The second quantity has an exact denominator-free hidden Stein representation: choose N_D,N_p by hidden Gaussian Poisson inverses,
    δγ,H N_D=p_m OD−πγ(p_m OD),   δγ,H N_p=p_m−Z.
Then L=(N_D−d_m N_p)/p_m satisfies δ_{ν_m,H} L=OD−d_m. Actual conditional splitting gives
    πμ OD−d_m=πμ L·[s_H+η_m(x) G_H], η_m(x)=x^m/(m!p_m(x)).
Here s=∇log r−G is the **actual** third residual, ||s||₂≤.00832557212549541. The exact reference gradient gauge and hidden Stein inverse were verified independently on a rational one-hidden-coordinate polynomial at degrees 2,4. It is not a proof of the current bound without the norm/tail price of L and the reference numerator.

## Score-factor feasibility
For x≥0, η≤1. For x=−a, Taylor remainder p_m(−a)=e^(−a)+a^(m+1)/m!∫₀¹ e^(−a u)(1−u)^m du, positive. If a≤m/4, η≤e^a a^m/m!≤(e^(5/4)/4)^m≤(7/8)^m by m!≥(m/e)^m. If a≥m/4, Bernoulli (1−u)^m≥1−mu on [0,1/m] implies p_m(−a)/(a^m/m!)≥1−(1−e^(−a/m))/(a/m)≥4e^(−1/4)−3>1/9. Thus 0≤η≤9 globally for every even m and central factor ≤(7/8)^m on |x|≤m/4. No extrapolated Taylor series.

The exact Gaussian hidden potential energy is .048836060783709111812 (RMS .2209888250, rank 3 .0234022753, rank 4 .0253550715). Independent expansion of all 494,630 hidden scalar words matches the exact rank masses. Archived Gaussian fields (128) give RMS .21675 and the max η dropping from 1.2381 at p2 to 1.8944e−4 at p8 and 9.091e−13 at p16. These values are diagnostic only; rare tails are not sampled away.

True stationary M Frobenius moments from original vector four-vertex bounds: L2≤.221703529, L4≤.33582973, L8≤.636088349; for G full-field L2≤2.600181222, L4≤5.438541704. Explicit potential moments: by invariant orbit averaging of full V and subtraction of the exact 11 purely visible words, pointwise fixed hidden bins retain exact mass above rounding. Gaussian four-vertex/transfer and original density-radius give true L2≤.397635048, L4≤1.862959976, L8≤8.763307741, L16≤38.930540195. These are coarse. All moments and upper arithmetic are archived; the full binwise independent audit is still pending, so this is a conservative feasibility estimate under inherited arithmetic, not a final physical current certificate.

Price ||η G_H||₂ ≤ ||G||₂ (7/8)^m + 9||G||₄ Pμ(|x|>m/4)^(1/4), minimization over proved upper moment Markov estimates only. Even m=2048 gives .001636089, degree4096 .000102256. The extremely high order needed by this coarse rigorous tail construction is computationally unattractive; DO NOT expand such a polynomial. It proves a viable limit of the reference algebra but not a cheap finite calculation. A sharper one-sided tail/reference argument (e.g. positive cap of strongly confining base potential and bounded small third correction) is required to translate impressive p8/p16 diagnostics to a credible static-current bound. It remains necessary to price L/d_m, real history, and posterior KL tails.
