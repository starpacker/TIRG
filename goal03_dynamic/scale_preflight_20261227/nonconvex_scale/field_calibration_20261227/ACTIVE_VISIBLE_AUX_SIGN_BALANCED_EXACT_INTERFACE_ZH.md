# 精确对接协作方 visible.md：两方向辅助臂的 balanced-sign 反对称展开

已从用户资料中定位并读取协作方完整报告 TIRG_Fisher_screening.md 与实际证明包（ZIP SHA256 d8933d055752d50e486aaa7f87be0ed81a9dd2f837ecc090f4e63e037f31557a），重点核对 theory/visible.md 式 (5),(7),(8),(9),(13),(14)。不再猜测其 12×12 矩阵对象。下文给出与其实际 **只共享当前可见六坐标 x、两侧隐藏独立抽取** 的辅助路径完全对应的另一套共同分母 signed 展开，用于严格取消可逆记忆。不是把之前积分漂移回归直接当作它的式 (8)。

## 1. 实际两辅助方向统一到 balanced arm

沿用协作方宏观单位 d_x（扩散系数在 d-coordinate 为1），真实完整状态 (x,z)，真实隐藏条件 k(z|x)。对同一臂（左/右各一次），f_ε(y|x,z) 为从切口按 L_ε=−S+ε A 向外传播全部该侧读数的 likelihood，ε=±。记 bar f_ε=E[f_ε|x]，m_f=(bar f_++bar f_-)/2，r_f=(bar f_+−bar f_-)/(bar f_++bar f_-)。在给定 x 后令初始隐藏 z∼k、传播 sign S∈{±1} equiprobable 独立，产生 y；下述每个条件期望均基于这一 **actual balanced arm**。

定义 t=d_x log k（隐藏条件 state score），V=v_x−j(x) 为 low 实际 current 的隐藏增量。真实 drift b_(−ε) 的中心化形式是
  b_(−ε)−E[b_(−ε)|x] = t−ε V
（因 b_±=d logρ±v，须使用协作方同一宏观单位，物理普通导数时 t 项乘 D）。而 visible.md 的辅助臂 a_{f,ε}=−ε j + c_{f,ε}，c 是 **相反传播方向的 drift 隐藏预测**。故令
  u_f=E[t|x,y],  u_f^S=E[S t|x,y],
  v_f=E[V|x,y],  v_f^S=E[S V|x,y].
则精确
  (1+ε r_f) a_{f,ε} = A_{f,e}+ε A_{f,o},
  A_{f,e}=u_f−v_f^S−r_f j,
  A_{f,o}=u_f^S−v_f−j.
另令 s_f=d_x log m_f，真实 arm sign score s_{f,ε}=d_x log bar f_ε，
  (1+ε r_f) s_{f,ε} = S_{f,e}+ε S_{f,o},
  S_{f,e}=s_f, S_{f,o}=r_f s_f+d_x r_f.
左右臂各自 m、r、后验独立（给定共同 x）；不把完整隐藏态强行共享。

## 2. 精确 odd cross，消除可逆点的全部 even-even 项

协作方式 (5) 的辅助 density derivative：
  dot C_ε = ∫π bar f_ε bar g_ε [a_{f,ε}·s_{g,ε}−s_{f,ε}·a_{g,ε}].
符号 ε 对应传播方向；若报告把 L_- 记为第1条，则与这里 ε=- 一致。代入以上共同 m 的展开，直接得到
  (dot C_+−dot C_-)/2 = ∫π m_f m_g H_odd,
  H_odd=A_{f,o}·S_{g,e}+A_{f,e}·S_{g,o}
             −S_{f,o}·A_{g,e}−S_{f,e}·A_{g,o}.
**所有 even-even 与 odd-odd 配对都严格取消**，共同 denominator 为实际 balanced arms。由 ε 两条端点对向连接，真实 density difference 等于这一式的时间积分（总符号依 p−q 约定）。因此真实 J_mov≤TV≤.5∫dt E_{π,m_f,m_g}|H_odd|；具体常数随 J 定义，安全保留原报告 Eq9 因子。对给定 x 的 L² 臂范数，H_odd 的 L¹ 上界只需四条交叉
  ||A_{f,o}||_2||S_{g,e}||_2+||A_{f,e}||_2||S_{g,o}||_2+
  ||S_{f,o}||_2||A_{g,e}||_2+||S_{f,e}||_2||A_{g,o}||_2.
可逆点 j=V=0、f_+=f_-，r=0,u^S=0，A_o=S_o=0，整个差逐时零，不需拘束本来很大的可逆记忆 even slopes。

## 3. 实际 Eq7 gauge 精确消去隐藏条件 density score

记 full-state arm score (d_x\log f_ε(y|x,z)) 为从当前完整态出发的低坐标方向 score（没有条件 k 的导数）。在 balanced arm 中定义
  L_{f,e}=E[d_x log f_S|x,y],
  L_{f,o}=E[S d_x log f_S|x,y].
对 bar f 求导，正好
  S_{f,e}=u_f+L_{f,e}, S_{f,o}=u_f^S+L_{f,o}.
现在严格应用协作方 Eq7 的 symmetric common gauge M=I，同时两臂做 a↦a−s（不改变任何反对称被积元）。其 balanced coefficients 变为
  A'_{f,e} = −v_f^S−r_f j−L_{f,e},
  A'_{f,o} = −v_f−j−L_{f,o}.
**未知条件密度 score t 完全从 a 的两项中取消**（仍可能出现在 S_e/S_o 中，不能宣称从全部 bound 消失）。特别 odd 漂移残差就是 actual current posterior 与 full-state arm score odd part，没有另乘巨大 t 的回归。L_{f,e/o} 可用本分支 actual tangent control (87200d...) 或 Doob 梯度预算去定价；在可逆点 L_o=0。u_S 与 v_S 还可写成条件 sign covariance 加 r×对应均值，保留另一 agent 所说隐藏条件 covariance。

## 4. 完整 Eq(13)/(14) 的下一步

上述共同 m 分母已足以寻找 TV 和方向标签误差的任意负幂。若需平方 Hellinger，上游 Eq13 用各自 sqrt C；m_fm_g 的积分 q_bal 与 (C_++C_-)/2 不相等，后者含 (1+r_f r_g)，不能默认有统一正下界。若能证明 arm r 的实用 normalization/tail 控制，可将共同分母的 odd 展开移植到 Eq14，或者直接对全电影 balanced 条件方向 contrast 做可证界。

尚缺的是实际 fixed-drive (A'_o,S_o) 的统一负幂与 j、full-state conditional score 的可见低模权重；本次只是**终于对接到协作方真正 12×12 判据**的精确变量消去，未声称 θ>0 或 Gate D。没有新增物理轨迹。
