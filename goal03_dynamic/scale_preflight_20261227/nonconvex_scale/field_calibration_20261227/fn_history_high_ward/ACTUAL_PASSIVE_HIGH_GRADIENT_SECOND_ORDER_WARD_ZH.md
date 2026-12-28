# 真实被动相互作用：高 Hodge 梯度主部的二阶 Ward 边界和低条件核

数学-only，有限 Galerkin，实际 μ∝exp(−U)，L=Δ−∇U·∇。不改变原 .004 相机，不增加物理数据。与 `tirg_bc_hodge_high_gradient/REPORT_ZH.md` 的物理定向 Hodge 行同符号：<u,Tf>=−<∇u,H∇f>，高输出 H∇f=−g∇_T U_f+E_f；故 coexact 高项是 **−g<u,L_T U_f>** 减残差。这里只研究被动基点的 J 切向与二阶系数，不把固定驱动等同弱响应。

## 1. 高条件块的严格交换子（非全坐标变换）

设 P_c=Eμ[·|X_low]、Q_c=1−P_c。L_T=μ^{-1}div_T μ∇_T 为高条件生成器，L_l=L−L_T。L_T P_c=P_c L_T=0。令 C_T,k=½∑_{p+q=k,p 或 q∈T} X_p X_q（低 k），D_T=C_T·∇_low。对任意低函数 f，U_f=D_T f。去掉条件均值后 Ū_f=Q_c D_T P_c f。设对称 off-diagonal 算符

    X=Q_c D_T P_c+P_c D_T^* Q_c.

这里 X 是算符名，不是物理场。其定义先作光滑有限支撑函数的二线性形式；以下必须在涉及的 test/semigroup 足够形式域时使用。有限 R 的 Gibbs 条件积分光滑，可用截断作形式论证；不据此断言 X 全局有界或可指数化。

    [L_T,X]P_c=L_T Ū_f,
    T0=−g[L_T,X]=−g[L,X]+g[L_l,X].

T0 是真正 antisymmetric off-diagonal 算符；这为低输入的高梯度主部给出唯一的 skew off-diagonal extension。实际 Hodge T 尚有低行、高行 e、实际非 Gaussian 代表残余以及 Q_c T Q_c，不能把它设为 T0。尤其传播后的 P_t f 通常不是低函数。令 T_r=T+g[L,X]，则其包含 g[L_l,X] 和上述所有剩余。独立条件 high gap 可以帮助估 Ū_f，却不自动估 [L_l,X]。

## 2. 真正固定 h 二阶式：精确消去时间积分但保留 mixed commutator

原物理 L_j=L+j V·∇+j²V2·∇+o(j²)，真驻态密度比 h_j=1+jχ+j²η+o(j²)。χ 中心化，Lχ=div_μ V。用 h_j^{1/2} 将 L_j 移到同一 L²(μ)：

    K_j=L+j(B+T)+j²K2+o(j²),
    B=−(Lχ)/2 （乘法，自伴），T=(V−∇χ)·∇ （斜伴）。

K2 的斜部 T2=w·∇−½v·∇χ，v=V−∇χ,w=V2−∇(η−χ²/2)，div_μ w=−v·∇χ。固定低 f,g 的端点为 h_j^{1/2} f,g，不可省略。

记 S_h=e^{hL}，E_h(A)=∫₀ʰ S_{h-s} A S_s ds，D_h(B,T) 为有序二插入中 B,T 两种次序之和。实际 F_h=μ_j[fP_h^j g−gP_h^j f] 的 j²系数

    c2=2<f,[E_h(T2)+D_h(B,T)]g>
       +<χf,E_h(T)g>+<f,E_h(T)χg>.

B,B 与 T,T 两次插入是自伴，故完全消去；这不是近似高斯。引用实际 u>0,r>0 原 R3 弱响应域。普通物理 J 的 T 与 χ 同为一阶，式中未引入任意 readout p。

精确 Duhamel 交换子

    E_h([L,X])=[S_h,X],
    D_h(B,[L,X])=[E_h(B),X]−E_h([B,X]).

第二式由对 generator L+εB 的第一式求导，形式域上亦可直接分部积分。代入 T=T_r−g[L,X]，高主部的全部二阶账本精确为

    c2=c2_r
       −2g<f,[E_h(B),X]g>+2g<f,E_h([B,X])g>
       −g<χ f,[S_h,X]g>−g<f,[S_h,X]χ g>,

其中 c2_r 是上一式把 T 替换为 T_r、仍保留同一个真实 T2 的表达式。第一个交换子为传播带 score 势的边界，最后两项为真实初态 score 边界。在完整坐标同时变换 mobility、score、读出时可有额外 Ward 相消；在原固定噪声 J 中不能假设这些额外项存在。此式把一类高主部 mixed 二插入化为单插入 + 边界，不将任一剩余项假定为低维。

## 3. 具体低条件核及未付条件

即使假设传播没有 leakage，mixed commutator 仍不为零。对低 f,g，设 C̄_T=C_T−Eμ[C_T|low]，则 Q_c D_T P_c f=C̄_T·∇f，由 X 自伴

    <g,[B,X] f> = Eμ[g k·∇f−f k·∇g],
    k(X_low)=Eμ[B C̄_T|low]=−½ Covμ(Lχ,C_T|low).

这是一个真正低维条件向量，不是把未知全场分数称作 p_R。特别对 b,c two powers，低核恰为 E[k·(g∇f−f∇g)]；translation/parity 允许，未给零。B=−½ div_μ V 是已知真实 polynomial，无需求 χ 来定义 k。高条件分部积分进一步给

    k=½ E[V_T·∇_T C_T|low] −½ E[C̄_T div_{μ,l} V_l|low].

低散度按真正 conditional density 而非简化 Gaussian；两项不得任取一项当 k。若条件 high Hessian ≥η (原被动 quartic convex，η=min high K+r>0)，实际 conditional BL 给

    |k·z| ≤ η^{-1} (E[|∇_T B|²|low])^{1/2}
                          (E[|∇_T(C_T·z)|²|low])^{1/2}

对任意低 z。此界有高 gap 因子，但第一因子含真 quartic interaction/active 顶点，尚未有 uniform normalized bound，不能从径向矩直接推出 Jp。也不能把这个 low kernel 当成全部 E_h([B,X])，因为 S_t f 有 hidden leakage。

明确可验证的剩余四类条件： (i) 固定 h 的 Q_c S_t P_c（尤其 X 可作用方向）及 Q_c E_h(B)P_c 的带权能量小；(ii) 真实 conditional k 的 b,c signed pairing，在其他 hidden 项加入后仍 ≤物理 Jp 标度；(iii) [L_l,X] 与 Q_c T Q_c 的两臂 Duhamel 贡献定价；(iv) 真实 T2 与 endpoint χ 的联合有号账本。只有 (i)–(iv) 组合充分可供最终上界，不能只用高行残差的正幂。若仅验证生裸低 k，仍欠 hidden 动态。

因此得到新 exact low conditional source + 一类 high-gradient double insertion 的严格边界转移，但没有得到普适抵消，也没有支付临界族。无新物理或确认；Gate D 未通过。
