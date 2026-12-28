# 被动 exact marginal：transported Hessian / cubic tensor 恒等式与加权 L² 收缩

实际 physical normalized potential U(x,y,z) with safe eliminated B and retained A, as prior. For fixed y and physical low direction v∈A, g_v=∇_z U_v, W_v=D_B^-1 g_v, D_B=−L_z/V+Hess_{zz}U, T_v=∇_z W_v. W_v is actual conditional Poisson gradient (gradient field in high coordinate), not static Gaussian replacement. Extend v and W_v to full spatial field (disjoint retained/eliminated bands), define v^#=v−W_v. v itself independent of z in this directional derivative, may depend on retained y. Then exact:

    Ueff''(v,w)=E[ U''(v^#,w^#) ]+(1/V)E Tr(T_v^T T_w).

Proof: H_eff(v,w)=E U_vw−E[g_v·W_w] by actual HS. Expand U''(v−W_v,w−W_w); cross terms −2E g_v·W_w by selfadjoint D_B; high energy E U''(W_v,W_w)+V^-1 E∇W_v:∇W_w equals E g_v·W_w. This gives transported curvature with positive energy and original high gap correct.

Using the exact symmetric normalized third cumulant identity of the previous safe-shell theorem together with conditional derivative of expectation, all derivative covariance terms and third cumulant pieces combine into

    Ueff'''(v,h,w)=E[ U'''(v^#,h^#,w^#) ]
                    +(2/V) E Tr(T_v T_h T_w).

For clarity, expand Ueff'''=E U'''−V Σcyc Cov(U_vh,U_w)+V² cum(U_v,U_h,U_w). The three covariances use HS with g_w: V Cov(U_vh,U_w)=E U'''(v,h,W_w). Symmetric cum formula yields three positive U''' with two W factors, one negative U'''(W_v,W_h,W_w), and trace product. These seven terms exactly form the transported local cubic. T's symmetric, trace orientation immaterial. Hence for original quartic U'''=ũ ∫Y v h w, effective derivative is actual conditional average of transported local multiplication plus explicit Poisson Hessian trace; no huge explicit third tensor graph required.

## A true weighted contraction

Here G w=(ũ/2)P_B(Y² w) with disjoint kinetic block. Test D_B W_w=g_w by W_w:
    ||W_w||_{D_B}²=(ũ/2) E∫Y² w W_w.
D_B≥(ũ/2)P_B M_{Y²}P_B, so cross ≥E∫Y²|W_w|². Completing norm square gives

    E∫Y² |w−W_w|²
       ≤ E∫Y² |w|² − E∫Y² |W_w|².

This is actual conditional weighted L² contraction of transported direction, regardless conditional mean shift or sign of low bare mass (safe B). It does not give weighted Lp (p>2) automatically, because sharp projected vector resolvent is not a scalar positive Markov semigroup in physical space. Nor bound normalized trace cubic with only energy. Needed next for shell-by-shell bootstrap: local higher weighted moments of transported w^# for the real retained Poisson direction, and Schatten bounds on T_w (conditional) with all retained dependencies. The new exact tensor representation reduces this to specific operator structure rather than seven unrelated covariance estimates.

No original physical parameter/cutoff change, no active density transfer, no new samples; Gate D remains open.
