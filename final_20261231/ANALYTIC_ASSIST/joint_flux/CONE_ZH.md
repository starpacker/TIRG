# 从有号时钟门槛到只用稳态密度的排除条件

原 M1，零外场，固定 $\beta=-\tau$ 与驱动，承接 [有号混合梯度界](../joint_flow/CENTERED_ZH.md) 与 [反对称分块](SCHUR_ZH.md)。记 $\mu$ 为真实稳态，$L_s=(L+L^\dagger)/2$，$L-L_s=j\cdot\partial$，其中 $j=b-D\partial\log\rho,\ D=1/V$。取 $q=\int X,\ f=q-E q,\ \chi=V E f^2$。本文不使用边缘 Stein 核，不假设外场响应 $R_F$ 的符号、增长或恢复关系。

对每个固定 $\lambda>0$，只用真实的**静态**稳态定义
$$
 r_\lambda=\lambda(f/\chi+L_s q)+\lambda^{-1}j_0,\qquad
 H_\lambda=V\langle r_\lambda,(-L_s)^{-1}r_\lambda\rangle_\mu.
$$
尤其 $r_1=f/\chi+b_0$，不需要求得分。$H_1$ 与 [原路径时钟](../joint/DRIFT_ZH.md) $\mathcal D_{1/\chi}$ 用的是同一观测，但前者取对称静态能量逆。两者都在固定盒有限。以下二次型可直接用广义 Rayleigh 比定义，
$$
 H_\lambda=\sup_F\frac{(V E[r_\lambda F])^2}{E\|\partial F\|^2},
$$
对所有非常量光滑紧支撑测试取上确界即可。本篇不要求把真实 q 当成一维 Markov 过程。

**定理。** 沿任意 $\chi\to\infty$ 的候选序列，若 $\limsup R_a/\chi\le0$，则对每个固定 $\lambda>0$ 同时有
$$
 \boxed{\qquad
 \liminf H_\lambda\ge
 \frac{(2\sqrt B-\lambda-\lambda^{-1})_+^2}{B-1}.
 \qquad}                                                     \tag{1}
$$

| 固定 $\beta$ | 使用的门槛 B | $\liminf H_1$ 下界 |
|---|---:|---:|
| .234 | 4.16 | $4(\sqrt B-1)/(\sqrt B+1)>1.368$ |
| .15625 | 8.36 | $4(\sqrt B-1)/(\sqrt B+1)>1.944$ |

反过来，若任一个固定 $\lambda$ 的 $\limsup H_\lambda$ 严格低于 (1) 的门槛，则同时有 $\liminf R_F/\chi>0$ 和 $\liminf R_a/\chi>0$。每当实际的混合梯度检验有更强门槛时，本定理可原样代入。表中没有把 B 称为原模型时钟的上界。

## 1. 两个方向的乘积恒等式

在 [SCHUR_ZH](SCHUR_ZH.md) 第 3 节的真实梯度空间中取 $e=e_0$，反对称算子 $\mathcal K$ 同该文式 (4)。令
$$
 M=\partial(-L_s)^{-1}(f/\chi)=e+m,\qquad
 d=\mathcal K e=\partial(-L_s)^{-1}j_0.
$$
这里 m 是向量，只在本篇使用此记号。由 $VE[q f]/\chi=1$ 与反对称性，有 $m,d\perp e$。且 $v_\lambda=\lambda m+\lambda^{-1}d=\partial(-L_s)^{-1} r_\lambda$ 满足 $\|v_\lambda\|^2=H_\lambda$。

设 $u=\partial(-L)^{-1}f$，$\mathcal N=\|u\|/\chi>0$，$w=u/\|u\|$，$p=(w,e)$。梯度内积仍含真实稳态平均。由
$(I-\mathcal K)u/\chi=M$，分别与 w、e 作内积得到
$$
 (M,w)=\mathcal N,\qquad (e+d,w)=1/\mathcal N .                  \tag{2}
$$
这里 $e+d$ 是逆向算子作用于 e 得到的方向。式 (2) 同时消去了实际 Poisson 解的绝对幅度和隐藏反对称块。设 $c=\lambda+\lambda^{-1}$。取正权和，得
$$
 2\le\lambda\mathcal N+(\lambda\mathcal N)^{-1}
  =c p+(v_\lambda,w)
  \le c p+\sqrt{H_\lambda}\sqrt{1-p^2} .                       \tag{3}
$$
只要固定 $\lambda$ 下 $H_\lambda$ 沿某个子列有界，该子列上 $\mathcal N$ 即有正下界和有限上界。无需事先证明 $T_q/\chi$ 的任何界。

## 2. 代入真正的有号信息

只需看 $H_\lambda$ 沿子列有界的情形。若 $\limsup R_a/\chi\le0$，则由 [CENTERED_ZH](../joint_flow/CENTERED_ZH.md) 式 (1)，
$$
 \limsup p\le p_*:=1/\sqrt B .
$$
否则在更小子列有 $p>p_*+\epsilon$，故 $R_F/\chi=p\mathcal N$ 有严格正下界。将原有号界除以 $R_F^2$，用 $\chi T_q/R_F^2=1/p^2$ 和该文脚本所证的准确截距得 $\liminf R_a/R_F>0$，矛盾。

若 $c\ge2\sqrt B$，(1) 已自动成立。否则对 $-1<p\le p_*$，$(2-cp)/\sqrt{1-p^2}$ 严格递减，因为其导数符号由 $2p-c<0$ 决定。结合 (3) 即得 (1)。充分条件的反向论证也由 (3) 给出。若 $H_\lambda$ 上极限低于门槛，则 $p\ge p_*+\epsilon$ 且 $\mathcal N$ 有正下界，按前述有号界即可。

特别地，$H_1$ 是真实静态得分缺陷 $V E[r_1 F]$ 的最优平方常数，且
$$
 V E[r_1 F]=V E[(f/\chi)F]-E[\partial_0 F]+V E[j_0 F].
$$
这整条判据联合约束 q 的涨落响应偏离与不可逆输运。即使 $R_F$ 接近零，(1) 依然适用。

## 3. 可叠加的静态有号检验

令 $\mathcal A=\partial\Phi=A-j/a$，$A=P|\nabla X|^2$，见 [主动项投影](HODGE_ZH.md)。另取 $\mathcal C=PX^2-6\beta e$，常平移 Ward 给 $(\mathcal C,u)=6$。沿 $\chi\to\infty,\ \limsup R_a/\chi\le0$ 的序列，对每个固定 $\lambda>0$、$a_1,a_2\ge0,\ a_3\in\mathbb R$，必有
$$
 \boxed{\quad
 \liminf\big\|(c-a_1)e+v_\lambda-a_2\mathcal A-a_3\mathcal C\big\|
 \ \ge\ 2-a_1/\sqrt B .
 \quad}                                                      \tag{4}
$$
若 $R_a/\chi\to0$，$a_2$ 也可任意取实数。

事实上只须处理左端向量范数有界的子列。由于 $\mathcal A,\mathcal C$ 的二范数一致有界，这使 $H_\lambda$ 有界，从而 $\mathcal N$ 有正下界。对 (3) 中的等号表达式在方向 w 上减去三项。第一项损失至多 $a_1 p_*+o(1)$，第二项因 $(\mathcal A,w)=R_a/(\chi\mathcal N)$ 而至多损失 $o(1)$，第三项为 $O(1/(\chi\mathcal N))$。取 Cauchy 得证。式 (4) 的左端完全是静态二次型，含 $v_\lambda$ 的混合项可直接用 $V E[r_\lambda F]$，取 F 为对应势函数即可。只优化 $a_1$ 且置其余两项为零，恢复 (1)。

**适用边界。** 未取得真实 $H_\lambda$ 的体积一致上界，故未据此排除两点的实际联合抵消。下一步只需证明某个指定静态二次型上界即可应用此项充分条件。全程没有新增物理积分或确认集访问。数字见 [check_cone.py](check_cone.py)。
