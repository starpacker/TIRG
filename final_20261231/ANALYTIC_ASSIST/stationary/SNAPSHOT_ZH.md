# 只看一次非零模快照，双向判定原零模易感度发散

这是原 M1 的一个体积一致等价定理。保持固定物理驱动、零外场、尖球及 $0\le\beta\le.234$。令 $V=R^3,\ D=1/V$。记
$$
 X=q+\psi,\qquad q=\int X,\quad \int\psi=0,\quad A=\int\psi^2,\quad
 F=a\|\nabla\psi\|^2-\int\psi^3/18,\qquad s^2=\operatorname{Var}_\mu q .
$$
以下 $\mu$ 是原稳态。只用非零模的稳态统计选锚点 $c$，即任选下列实根
$$
                (\beta-EA/6)c-c^3/18+EF=0 .
$$
定义单个中心化的隐藏力
$$
 B_c(\psi)=(\beta-A/6)c-c^3/18+F,\qquad E B_c=0 .
$$
$P_t$ 为原全场半群，将 $B_c$ 视为只读取非零模的场函数。对固定小 $h>0$ 置
$$
 \mathcal B_h(\psi)=\frac1h\int_0^h e^{-(h-t)}
                      (P_t B_c)(c+\psi)\,dt .                         \tag{1}
$$
这是给定一份非零模快照的确定函数。只在求这个函数时把**起点**零模设为锚点，此后用原全动力学取短时条件期望。真实快照的抽样律始终是 $\mu$ 的边缘，没有用固定零模生成快照。定义 (1) 不要求读取该快照后实际发生的任何噪声或未来状态。

**定理。** 存在与体积和质量无关的 $h_0>0$。对任一固定 $0<h\le h_0$，全部充分大的盒有
$$
 \boxed{\quad
       \chi_q=V\operatorname{Var}_\mu q\ \asymp_h\
       1+V\operatorname{Var}_\mu\mathcal B_h(\psi) .\quad}             \tag{2}
$$
上下比较常数仅需依赖 $h$ 与固定模型参数。无慢化、无分布极限、无平衡或静态响应前提。另有对**任意固定** $h>0$ 的原真实时间窗等价式
$$
 \chi_q\ \asymp_h\ 1+V E\left|
       \frac1h\int_0^h e^{-(h-t)} B_c(\psi_t)\,dt\right|^2.             \tag{3}
$$
时间积分中的两个隐藏源、二阶质量项和主动项的符号全部保留。单独对每项作方差上界无法给出这个双向结论。

## 1. 锚点和统一矩

记 $\lambda_t=\lambda_t(c)=A_t/6-\beta+(q_t^2+q_t c+c^2)/18$ 和 $x=q-c$。由[真实割线证明](../new_normal/SECANT_ZH.md)第 2、3 节，$\lambda\ge\ell=(q^2+4A)/24-\beta$，$E\ell\ge\delta>0$，并有正权 $H$ 满足该文式 (7)。三次方程有实根且全部实根一致有界，因 $E A,E|F|$ 一致有界。由
$$
 dx=(B_c-\lambda x)dt+\sqrt{2D}\,dW_0,\qquad E[\lambda(q-c)]=0
$$
得 $|c-Eq|\le \|\lambda\|_2 s/\delta\le C s$，从而 $s^2\le E x^2\le C s^2$。

使用[尖球外壳证明第 4 节](../new_normal/WICK_SHELL_ZH.md)的原稳态尾界。取固定大 $M$，$Q=\int X^4$，则 $\Pr_\mu(Q>M)\le C e^{-c_*V}$，所有固定阶 $Q$ 矩统一有界。$q,A,\lambda,B_c$ 的任意固定阶矩也统一有界。故对任意可能与 $X$ 相关、四矩一致有界的标量 $U$，
$$
 E[(1-\lambda)^2 U^2]\le C E U^2+C_U e^{-c'V}.                     \tag{4}
$$
在 $Q\le M$ 直接有界，在补集用 Hölder。最后，$\chi_q$ 有统一正下界。对零模作长度 1、形状 $\theta(t)=t$ 的[真实终端平移](../fixed_bias/BIAS_ZH.md)得分 $Z_0^{\rm sc}$，$E[(q-Eq)Z_0^{\rm sc}]=1$ 且 $E|Z_0^{\rm sc}|^2\le CV$，后式只用 $E Q$ 有界，因 $Db(X)1=\beta-PX^2/6$。Cauchy 即证。

## 2. 对两个方向使用同一个因果滤波

取原过程双边平稳版本，置 $J_t=\int_0^\infty e^{-u}B_c(\psi_{t-u})du$，则 $E J=0$，全部固定阶矩由 Jensen 一致有界。令 $y=x-J$，逐路径
$$
 dy=-\lambda y\,dt+(1-\lambda)J\,dt+\sqrt{2D}\,dW_0 .
$$
用[真实割线式 (7)–(8)](../new_normal/SECANT_ZH.md)对 $H(X)y^2$ 作同一 Itô 计算，保留共用噪声的交叉项 $4D y\partial_q H$。只需要漂移系数 $\lambda\ge\ell$。取平稳期望及 Young，再用 (4)，
$$
 E y^2\le C E[(1-\lambda)^2 J^2]+C D\le C(E J^2+D).
$$
因此 $s^2\le C(E J^2+D)$。反向则用
$$
 dy=-y\,dt+(1-\lambda)x\,dt+\sqrt{2D}\,dW_0.
$$
直接对 $y^2$ 用平稳公式和 (4)，得 $E y^2\le C(s^2+D)$，故 $E J^2\le C(s^2+D)$。没有把未来的随机衰减因子乘进 Itô 被积函数。

有限窗积分恰为 $J_h-e^{-h}J_0$，其二范数在 $(1-e^{-h})\|J\|_2$ 与 $(1+e^{-h})\|J\|_2$ 之间。结合 $\chi_q\ge c_0>0$ 得 (3)。特别地，若把 (3) 中的归一积分记作 $I_h$，则在 $0<h\le1$ 有
$$
            s\le C(\|I_h\|_2+\sqrt D)                                \tag{5}
$$
且这里的 $C$ 不依赖 $h$。这一点是下节删除初始零模时的关键。

## 3. 删除所有未来噪声与初始零模

令 $G_h(X_0)=E[I_h\mid X_0]$。由全场共同度量中的流导数界，在 $0\le t\le1$ 的任意真实流上，初值至 $t$ 的导数范数一致有界。且
$$
 \|\partial B_c(X)\|\le C(1+\sqrt Q),\qquad
 E_\mu\|\partial P_t B_c\|^2\le C .
$$
第一式用投影压缩和 $K$ 带限，第二式用平稳性与 Jensen。半群鞅等距给 $E\operatorname{Var}(B_c(X_t)\mid X_0)\le C D t$，再对 $I_h$ 用 Jensen，得
$$
                    \|I_h-G_h(X_0)\|_2\le C\sqrt{Dh}.
$$
这条 $G_h$ 仍看到了真实初值零模，不能在此停止。

沿固定的 $\psi$ 使初始零模从 $q$ 走到 $c$。对每个中间初值 $z$，有 $Q(z)\le C(1+Q(X_0))$。真漂移的四矩 Lyapunov 计算见[真实矩界](../new_hypo/ROUGHNESS_ZH.md)式 (4) 之前，给出 $\sup_{0\le r\le1}E_z Q(X_r)\le C(1+Q(z))$。令 $v_t$ 为从常量 1 出发的初值切向。由线性变分公式，
$$
 v_t-1=\int_0^t\mathcal J_{t,r}\,Db(X_r)1\,dr,\qquad
 \|Db(X_r)1\|\le C(1+\sqrt{Q(X_r)}).
$$
因 $\partial B_c\cdot1=0$，Cauchy 和流导数界给
$$
 |\partial_q P_t B_c(z)|=|E_z\langle\partial B_c(X_t),v_t-1\rangle|
                  \le Ct(1+Q(z)).
$$
积分该初值变化，及对大 $Q(X_0)$ 的指数尾分割，得到
$$
 \|G_h(X_0)-\mathcal B_h(\psi_0)\|_2
 \le C h\,\|(1+Q(X_0))(q_0-c)\|_2
 \le C h(s+\sqrt D).
$$
中心化是二范数收缩，$EI_h=0$。把这两项代入 (5)，取固定 $h_0$ 使右侧 $C h_0 s$ 可被吸收，得到 (2) 的一个方向。另一个方向直接用 (3) 上界和最后两个误差式即得。

**结论边界。** 这个等价式将原问题转成一个不读零模、也不等候临界弛豫的静态涨落问题。$\mathcal B_h$ 一般是非线性函数，不能用不相关的高斯高模或固定某个高带的结果代替。尚无原非零模稳态边缘下 $\operatorname{Var}\mathcal B_h$ 是否为 $O(1/V)$ 的证明。
