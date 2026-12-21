# 原相机静态余项的有限维约化

原连续三维稳态的静态误差中，原点曲率差精确消掉，有限时距修正从 $h^3$ 开始。它只需一个最高八次的同刻多项式。高斯比较律的这个多项式均值可独立复算到 $8.09351560682285\times10^{-7}$，真实稳态与比较律之差仍待控制。

## 1　直接可计算的表达式

沿用 [原分解](../../goal03_sigma/PROPAGATION.md)。$a,c,d,d$ 是四个非零外部动量，$Y=X-.824 e_0$，$q_i=2.974+9|i|^2$。$A$ 是中心化 OU 生成元，$D=L-A$ 为一阶，$\gamma$ 为比较高斯，$\mu$ 为物理稳态，$h=.004$。在截断多项式环 $\lambda^3=0$ 中置
$$
 L_\lambda=A+\lambda D,\quad
 E_u^\lambda=\exp(hu L_\lambda)-I,\quad
 \mathcal B=D(-A)^{-1}(I-\gamma).
$$
只在多项式上操作。系数 $\lambda^j$ 的总次数至多 $4+2j$，故矩阵指数定义在有限维空间，无需真实过程在无限时间上的扰动级数。每个时序 $\sigma$ 给出 $f_r=\prod_{\sigma_i=r}X_{k_i}$。系数 $c_\sigma$、$w_{uv}$ 为
$$
 \begin{array}{c|rrrrrr}
 \sigma&2101&0112&0102&2102&2100&0122\\ \hline
 c_\sigma&1/2&-1/2&-1/6&1/6&1/6&-1/6\\
 (u,v)&11&12&21&13&31&22\\ \hline
 w_{uv}&6&-2&-2&1/3&1/3&1/4
 \end{array}
$$
两行独立求和，最后取实部。定义
$$
 W_j(h)=[\lambda^j]\sum_{\sigma,u,v} c_\sigma w_{uv}
   f_0 E_u^\lambda(f_1 E_v^\lambda f_2)/h^2,
 \quad P_j=W_j(h)-W_j(0).
$$
则
$$
 \boxed{T_h=P_2+\mathcal B(P_1+\mathcal B P_0),\qquad
 F=K_{00}+\mu T_h+J_{\rm dyn}.}                                      \tag{1}
$$
这里 $K_{00}=-.72\mu\operatorname{Re}(X_cX_dX_{a+d})$，$J_{\rm dyn}=J_{\rm near}+J_{\rm far}$ 保持原来最早实际读数之后的三次插入定义。式 (1) 中的 $T_h$ 是同刻多项式，区别于原文的滤波泛函 $\mathcal T_h$。等价地，
$$
 J_{\rm stat}-(K_{00}-H_{00})=(\mu-\gamma)T_h,\qquad
 \gamma T_h=H_h-H_{00},\quad H_h=\mathcal T_h H_{\rm ref}.              \tag{2}
$$
没有将 $\gamma T_h$ 重复计入 (1)。按 [当前费用表](../free_mean/account.json)，扣除六零模动态上端后，$K_{00}$ 的剩余下界为 $.91924704881247\times10^{-6}$。若使用 (2)，还可把 $H_h-H_{00}$ 放到已知侧，但需对完整的 $(\mu-\gamma)T_h$ 和其余动态项给下界。

## 2　为何是三阶，以及最早空帧的修正

[bridge.py](bridge.py) 从 60 个固定词按实际非空帧排序。把每个传播段拆为 $I+E$，纯常数权之和为零。纯单段按该段右侧的槽标签和时长分组，24 组恰好逐一为零。保留两段 E 的 36 个词恰给上表。此消去对任意共同传播算子成立。对 $r,s\ge1$，混合系数为
$$
 m_{rs}=\sum_{u,v}w_{uv}\frac{u^rv^s}{r!\,s!}.
$$
$m_{11}=1$，$r+s=3,4$ 全为零，$r+s=5$ 按 r 递增为 $(1/4,1/6,1/6,1/4)$。故
$$
 P_j=h^3[\lambda^j]\sum_\sigma c_\sigma
 \sum_{r+s=5}m_{rs} f_0 L_\lambda^r(f_1 L_\lambda^s f_2)+O(h^4).
$$
后面的数值使用完整指数，并未用这项近似替代。

零时距需警惕点态与平稳平均的区别。若保留最早帧的空组，[原交换子](../../goal03_sigma/check/PROOF.md) 的混合导数是 $-.72\lambda X_cX_dX_{a+d}$。当前 60 词已把最早空组的 $P_s$ 平移掉。令 $b_i=L_\lambda X_i$，因无外腿对消，补回空组恰增加 $L_\lambda G_\lambda$，其中
$$
 G_\lambda=\frac56 X_cX_d(X_a b_d-X_d b_a).
$$
系数来自额外 d 腿在中、晚帧的 $4/6,1/6$，且 $[L_\lambda,M_i]X_d=b_i X_d$。所以
$$
 \sum_{j=0}^2\lambda^j W_j(0)=-.72\lambda X_cX_dX_{a+d}-L_\lambda G_\lambda .
$$
此处最高恰二次，故代入 $\lambda=1$ 后再用 $\mu L=0$ 即得 $K_{00}$。不能直接以 $\gamma L=0$ 删除接触项。

## 3　静态准备和两次有限消元

对任一多项式 f，有 $\mu f=\gamma f+\mu\mathcal B f$。证明只需对 $(-A)^{-1}(f-\gamma f)$ 用 $\mu L=0$，截停后由已知的全阶稳态矩去截断。Wick 基下逆算子对非空单项式只除以所有腿的 q 和。准备段的每次插入正是一个 $\mathcal B$。因此
$$
 H_h=\sum_{j+r\le2}\gamma\mathcal B^r W_j(h),\qquad
 J_{\rm stat}=\mu\sum_{j=0}^2 W_j(h)-H_h .
$$
同式取零时距，$\gamma\mathcal B A=-\gamma D$ 在多项式上成立，所以形式平稳泛函 $\gamma(I+\lambda\mathcal B+\lambda^2\mathcal B^2)$ 消去 $L_\lambda G_\lambda$ 的零至二阶，得到 $H_{00}$。零阶响应因外腿无配对而为零，一阶完整响应也为零，理由是势项可逆，主动二次力给高斯奇次，见 [原证明第三节](../../goal03_sigma/PROPAGATION.md)。于是
$$
 \gamma P_0=0,\qquad \gamma(P_1+\mathcal B P_0)=0,\qquad
 \mu\sum_jP_j=\mu T_h .
$$
这就证明 (1) 和 (2)。原全动态项也从 $h^3$ 开始，因为原 L 的三、四阶混合时间幂被相同的 $m_{rs}$ 消去。有限次 Itô 展开在多项式上由全阶稳态矩保证余项阶，未使用真实生成元幂级数收敛。

## 4　独立有理复算

[gaussian.py](gaussian.py) 从相互作用的有序卷积重建 Wick 作用，不读取参考响应系数。设 $\Phi_S$ 是动量多重集 S 的 Wick 单项式，$Q(S)=\sum_{i\in S}q_i$。OU 作用为 $-Q(S)$。记 $V_i=DY_i$，各阶有序 Wick 核为
$$
 v_0=-\beta-\beta^3/6+\sum_k(9g|k|^2-\beta/2)/q_k,\quad
 v_1=m-1-\beta^2/2-\frac12\sum_k1/q_k,\quad
 v_2(k,l)=-9g k\cdot l-\beta/2,\qquad v_3=-1/6.
$$
$\beta=.824,m=2.974,g=.02$。对 S 的每个指定槽 i 求导，选它之外要与新核配对的旧槽子集 C，令 R 为旧槽余集，U 为新生未缩并腿，$n=|C|+|U|\le3$，$\sum U=i+\sum C$。则 $\Phi_{R+U}$ 的增量为
$$
 v_n(-C,U)\frac{n!}{\prod_{k}m_k(U)!}\prod_{c\in C}q_c^{-1}.
$$
这里 $m_k$ 是重数。乘曝光腿则用 $Y_i\Phi_S=\Phi_{S+i}+m_{-i}(S)\Phi_{S-(-i)}/q_i$。以上规则亦给出 T 的直接计算方法。只取高斯平均时，末次插入从目标多重集反向匹配，避免列出所有八次单项式。已保留全部 123 模，包括两次三次力的闭环。

一个时间段里的衰减率序列 $r_0,\ldots,r_j$ 贡献 $\prod_\ell(z+r_\ell)^{-1}$ 的逆 Laplace 变换。重复率保留相应的时间幂。两个段分别乘入，使用 I 的减法后合并同率项。有理级数独立从完全齐次对称多项式重算至五阶。所有剩余指数的参数在 $[-10,0]$，用 72 与 73 阶 Taylor 夹住，再以 $10^{-68}$ 向外定点保护。原点同刻项由 $\gamma D G$ 的直接 Wick 作用独立复核。

[reduced.py](reduced.py) 另由 $\gamma\mathcal B\Phi_S$ 和 $\gamma\mathcal B^2\Phi_S$ 计算准备段。直到比对最终区间，原参考表都未用于定价。结果单位 $10^{-6}$。

| 等时分量 | 有限间距减原点 |
|---|---:|
| $\gamma P_1$ | 39.08680350019 |
| $\gamma\mathcal B P_0$ | −39.08680350019 |
| $\gamma P_2$ | 37.78559380644 |
| $\gamma(\mathcal B P_1+\mathcal B^2 P_0)$ | −36.97624224576 |
| $\gamma T_h$ | [0.8093515606822851286, 0.8093515606822851288] |

裸 $\gamma\sum P_j$ 为 $76.87239730663\times10^{-6}$，对其先取模会掩盖表中抵消。首阶 $h^3$ 项的裸值为 $144.22347226703\times10^{-6}$，也不能代表有限时距。

## 5　八次最高零模与可选的等价代表

达到八次需要两个三次核且无缩并。四个非零外根各至少保留一条非零叶，故四零腿只可能是 $Y_0^4 H$，$H=X_aX_cX_d^2$。已生出 $2j$ 个零模、仍在传播 n 条非零外根时，下一次插入给系数 $-n/2-j/3$ 并使速率增加 $2m$。准备段先除当前总频率，再插入。按两段和静态准备的所有位置求和，[top.py](top.py) 给
$$
 [Y_0^4 H]T_h\in[.0110530370557449820428130,.0110530370557449820428131].
$$
按两次插入中动态插入数为 0、1、2，三部分近似 $.0041946094,-.0167516309,.0236100586$。静态准备这里不可省略。

记 $\phi=X_\perp$，$\phi^r$ 代表任意 r 个非零动量腿的乘积。最高零模作用严格满足
$$
 L(Y_0^\ell\phi^r)=-\frac{\ell+3r}{6}Y_0^{\ell+2}\phi^r
   +\text{零模次数至多 }\ell+1\text{ 的项}.
$$
因此在 $\mu$ 平均下可按零模次数递减，向 T 加 $L$ 作用的多项式消去所有至少含两条零腿的项，唯独 $Y_0^2$ 的常数原像系数为零。总次数不会上升。若只对总次 7、8 做此事，用 Wick 化原像，总次数至少 5，故 $\gamma L$ 也为零。Wick 缩并降两次，不影响目标次数的首项，按总次递减再按零模次数递减操作即可。例如上面系数为 c 时，加 $(3c/7)L[(Y_0^2-1/m)H]$ 恰好消去 $Y_0^4H$ 而不动 $\gamma$ 中心。等价变换会改变其他项的代价，未据此认定误差收紧。

## 复算与局限

在根目录按顺序运行，与 [bridge.json](bridge.json)、[gaussian.json](gaussian.json)、[reduced.json](reduced.json)、[top.json](top.json) 比对。

~~~powershell
python -B -X utf8 goal03_dynamic/static_bridge/bridge.py
python -B -X utf8 goal03_dynamic/static_bridge/gaussian.py
python -B -X utf8 goal03_dynamic/static_bridge/reduced.py
python -B -X utf8 goal03_dynamic/static_bridge/top.py
~~~

没有新采样、轨迹或离散步进。组合恒等式不需要抽样条件。代入已有物理下界和动态上端时仍沿用各自条件。这里没有给物理 $\mu T_h$ 的完整上端或下端，亦没有解决其他动态通道、初态与步长费用，不能重开 Phase 03。
