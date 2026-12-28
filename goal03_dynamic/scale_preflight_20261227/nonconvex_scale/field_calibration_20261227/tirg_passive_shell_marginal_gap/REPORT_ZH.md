# 真实物理逐壳：被动静态积分后安全 high curvature 严格保留，higher local structure 不自动保留

数学-only，actual physical normalized passive Gibbs with field decomposition x (retained low) + y (remaining high A) + z (eliminated upper high B), V=R³, U_tot/V=U(x,y,z)=quadratic K'+r̃+ũ∫(x+y+z)^4/24, ũ>0. B 和 A 均在物理安全 band；原 sharp cutoff 保留为被数学积分的原变量。定义精确 effective free energy

    Ueff(x,y)=−(1/V) log ∫ exp[−V U(x,y,z)] dz.

这不是将有效力 assumed local quartic，也不是动态/active RG 已完成。

## 1. 安全 high conditional Hessian 下界逐壳不丢

固定任意保留 low x。记 D_A=(K'+r̃)|_A，D_B analog, D_A,D_B positive. Joint function F(y,z)=U(x,y,z)−½〈y,D_A y〉 jointly convex in (y,z)：quadratic z D_B positive, original local quartic of real field nonnegative convex，剩余 x terms constant。于是 Prékopa 直接给

    Ueff(x,y)−½〈y,D_A y〉 convex,
    Hess_y Ueff≥D_A.

可迭代任意已删除 safe modes；对剩余 high 块的物理 gap 精确至少 original min(K'+r̃)，即使 low r̃ negative、effective higher interactions very nonlocal。若不需要 differentiate，按 log-concavity form sense 成立。还可由 exact Hessian

    (Ueff)_{ij}=E_{z|x,y} U_{ij}−V Cov_{z|x,y}(U_i,U_j)

及 conditional BL 得 Schur-complement lower E[H_yy−H_yz H_zz^-1 H_zy]；precision lower 同样直接由 convexity。No Gaussian.

## 2. Higher derivative 是真实生成的非局域 response

第三导数精确为

    Ueff_{ijk}=E U_{ijk}
       −V[Cov(U_{ij},U_k)+Cov(U_{ik},U_j)+Cov(U_{jk},U_i)]
       +V² cum(U_i,U_j,U_k).

这些 covariance/cumulant 随 remaining y 改变。固定 low external charges 在先前 actual safe-shell 2/3pt locality 已证，但下一高壳 charge 可与已消去壳 comparable，不能直接套用低外部动量结论。特别 Schatten tensor bootstrap relied on U'''[w]=ũ P M_{ψw}P for original local quartic. 逐壳后的 Hessian≥D_A 仍保留，然而 Ueff''' 的三项 nonlocal source 可能破坏该 multiplication form；需要证其相对 normalized Schatten source bounds 或按 infinitesimal shell 的累计修正可控。不能仅凭强凸延续就假定 RG closure。

## 3. 动态和 active 的精确区别

即使 passive static potential exact marginalized，低过程通常非 Markov，Mori memory/effective noise 不为零。相邻 thin high shells 的时间尺度相近，不能凭 Poincare gap order 把一壳按 clamped invariant sequential integrate，然后视作真实 fixed-h dynamic elimination。实际弱 J whole-stationary score 的 conditional part 含 low generator flux；exact clamped high response and preceding residual n² proof 仍 unmatched to full path score. 要完成 Gate D 需控制这两类 real remainder、physical source p/J mapping、A/B full detector likelihood and matched critical scale。

此结果明确消除了 static high convexity loss 这个潜在障碍，同时保留真正 higher-order/memory closure debt。原 physical cutoff 与固定 h=.004 不变，不新增物理积分，Gate D 未通过。
