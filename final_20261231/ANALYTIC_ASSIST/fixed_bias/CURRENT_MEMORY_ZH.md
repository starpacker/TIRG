# 真实 Poisson 梯度的频率约束与 R113 的条件电流记忆

原三维 M1，零外场、$a=.18\sqrt3$、$\beta=-\tau\in[0,.234]$，$D=1/V$。采用 [R113](https://github.com/starpacker/TIRG/blob/3cbf03789c0f9b93ee5aba876ff0b96ed2359236/final_20261231/ROUND_113_CONDITIONAL_MAGNETIC_FLUX/REPORT_ZH.md) 的真实零模 $q$，$m=Eq$，$s^2=\operatorname{Var}_\mu(q)$，$\chi=Vs^2$，以及 $k(q),J_\psi(q),\Omega(q)$。先在每个固定盒定义
$$
 \psi=(-L)^{-1}(q-m),\qquad u=\partial_X\psi,\quad
 \mathcal N^2=E\|u\|_2^2,\qquad d_u^2=E\|\nabla_y u\|_2^2/\mathcal N^2.
$$
这是**先积分有号响应、再平方**，与 [PROJECTED_WARD_ZH](PROJECTED_WARD_ZH.md) 对 $\partial P_t q$ 先平方、再积分的 d 不同。下文 $L^2(q)$ 取真实 q 边缘概率。$\ell=1+\log V$。

## 1. 主要结果

对全部充分大的 R 有统一常数
$$
 \boxed{\quad
 d_u\ge cR^{-13/24}\ell^{-3},\qquad
 E\left(\int |u|\right)^2\le C\mathcal N^2 d_u^{1/25},\qquad
 V\|J_\psi-k\|_{L^2(q)}\le C\mathcal N d_u^{1/50}.\quad}         \tag{1}
$$
最后一式控制差，单独的 $J_\psi,k$ 不需要先有体积一致二矩。定义实际零频相关时间
$$
 \tau_{\rm int}=s^{-2}\int_0^\infty E[(q(X_0)-m)(q(X_t)-m)]dt .
$$
稳态平方恒等式给 $\mathcal N^2=\chi\tau_{\rm int}$。因此

$$
 \boxed{\quad
 \left\|\frac{J_\psi-k}{s^2}\right\|_{L^2(q)}
 +\frac{|R_F|}{\chi}
 +\frac{|E[\Omega(k-J_\psi)]|}{s^2}
 \le C\sqrt{\tau_{\rm int}/\chi}\,d_u^{1/50} .\quad}              \tag{2}
$$

这里 $R_F=E\langle e_0,u\rangle$，$e_0=1$。不假设涨落与静态响应相等。对 [ORTHOGONAL_WARD_ZH](ORTHOGONAL_WARD_ZH.md) 的 $\lambda(q)$ 可用完全相同的右端。更一般地，任意 R 依赖的 $L^2(q)$ 单位测试都可替代 $\Omega$，因为 (1) 直接控制完整条件差。

**条件含义。** 若 $\tau_{\rm int}=O(\chi)$ 且 $d_u\to0$，则 $J_\psi/s^2$ 在二次平均中追踪 $k/s^2$ 至误差 $o(1)$，包括非典型尾部的差。此时 [R113 的正载荷](ORTHOGONAL_WARD_ZH.md) 在电流记忆项中以相同首阶重现。反过来，若 $|R_F|/\chi$ 有正下界，或正载荷没有被该电流项抵消且 $|E[\Omega(k-J_\psi)]|/s^2$ 有正下界，必须有
$$
 \tau_{\rm int}/\chi\ge c d_u^{-1/25}.                          \tag{3}
$$
特别，在 $\tau_{\rm int}=O(\chi)$ 的情形，任何这类非退化都要求一部分真实静态梯度能量停留在固定正物理波数以上。

## 2. 固定盒极限，取有限时间近似消除正则性问题

固定盒的可积性、时间端点消失可用 [静态响应的固定盒论证](../fixed_test/RESPONSE_WARD_ZH.md) 第 1 节。取 $\psi_T=\int_0^T P_t(q-m)dt$，$u^{(T)}=\partial\psi_T$。对每个固定 R，$u^{(T)}\to u$ 在场坐标 $H^1(\mu)$ 中成立，$\partial P_T q\to0$ 在二范数中成立，且
$$
 (L+Db^*)u^{(T)}=-e_0+\partial P_T q .
$$
与 $e_0$ 配对，取稳态平均，再取 $T\to\infty$。因 $Db\,e_0=\beta e_0-PX^2/6$，
$$
 1=E\int (X^2/6-\beta)u .                                       \tag{4}
$$
由 $E\int X^4\le C$ 及 Cauchy 知 $\mathcal N\ge c_0>0$。另一方面
$E\psi(q-m)=-E\psi L\psi=D E\|u\|^2$，证明前述时间关系。

下面先用 $Y=u^{(T)}/\mathcal N$，$b_T=\partial P_Tq/\mathcal N$，$\varepsilon_T=\|b_T\|_{L^2(\mu)}$。只取足够大的 T 使 $1/2\le E\|Y\|^2\le2$，$\varepsilon_T\le1$。于是
$$
 LY=-Db^*Y-e_0/\mathcal N+b_T,\qquad
 E\big[\|X Y\|^2+\|Y\nabla X\|^2+D\|\partial Y\|_{\rm HS}^2\big]\le C .   \tag{5}
$$
第二式由第一式与 $(I-.15K)Y$ 作稳态配对得出，主动项如 [双频带证明](TWO_BAND_WARD_ZH.md) 第 2 节保留 $\|Y\nabla X\|^2$。右端外源配对至多 $C\sqrt{E\|Y\|^2}$。所有常数独立于选取的足够大 T。取固定盒极限，Fatou 将二次估计传给 $u/\mathcal N$。

## 3. 对原随机归一化证明的逐项改动

令 $\delta=(E\|\nabla Y\|^2)^{1/2}+\varepsilon_T$，$\sigma=\delta^{1/25}$，只需处理 $0<\delta\le1$。这里 Y 是实值空间场，采用 [PROJECTED_WARD_ZH](PROJECTED_WARD_ZH.md) 第 2–5 节同样的壳符号、条件转移和光滑时间密度。以下列出全部改动。

**条件尺度。** $G=I-.065K$，$S=\langle Y,GY\rangle$。由 (5)、Young 和共同度量，
$LS\ge-C(S+1+\|b_T\|^2)$。故取
$$
 N(x)^2=1+\sigma^{-1}\int_\sigma^{2\sigma}P_v S(x)\,dv
                 +\int_0^{2\sigma} P_v\|b_T\|^2(x)\,dv .
$$
仍有 $E_\mu N^2\le C$ 且 $P_s S(x)\le C N(x)^2$ 对 $s\in[\sigma,3\sigma/2]$ 成立。后者用 $P_s S$ 的微分下界与更晚时刻比较再平均，最后一项正好支付积分余量。以 $N^2$ 倾斜，取 $\widetilde U=Y/N$，$M=\Gamma Y/N$，$A=\Lambda Y/N$。每个 s 下二次齐次估计仍由稳态和 (5) 给出。真实条件矩估计不变。

**生成元恒等式。** 前文式 (7) 的时间 Hilbert 边界项 $\mathcal T\phi$ 消失。$F=(\Gamma Db^*Y,\Lambda Db^*Y)/N$，另有
$$
 R_M=\Gamma b_T/N,\qquad R_A=(-e_0/\mathcal N+\Lambda b_T)/N.
$$
因为 $\Gamma e_0=0$，故 $\|R_M\|_{2,*}\le C\varepsilon_T$，而 $\|R_A\|_{2,*}\le C$。等式右边新增 $E_* h\phi'(M,A)[R_M,R_A]$。对原来的三个测试分别作界。

* $\phi_1=\sqrt{1+|M|^2}-1$ 不含 A，代价至多 $C\varepsilon_T$。
* $\phi_2=T_M\psi_J(A)$ 的 M 导数至多 $CJ$，A 导数至多 $C\min(1,|M|^2)$。代价至多 $C(J\varepsilon_T+\delta)$。
* $\phi_3=\langle C_M,\Psi(A)\rangle$ 的 M 导数有界，A 导数至多 $C\min(1,|M|)$，代价至多 $C\delta$。

三项都被原证明的幂次吸收。条件时间密度的导数、MM、MA、AA 项及场交叉导数估计完全使用 (5) 及条件转移矩。对 $B=\Gamma(2aKX-X^2/6)$ 的三实方向薄层概率只用 $X$ 的条件分布，也保持不变。因此前文式 (9)–(11) 仍成立，回到未倾斜的 $f(X)=\int |Y|$，得
$E f^2\le C\delta^{1/25}$。当 $\delta=0$ 可给它加任意小量，最后令该量趋零。固定 R 取 $T\to\infty$，即得 (1) 第二式。

**双频带强化。** 若第一式不成立，沿违反序列 $A_R\ell^3 d_u\to0$，$A_R=R^{13/24}$。逐盒取 T 使 $Y-u/\mathcal N$ 的二范数和 $\varepsilon_T$ 均至多 $V^{-3}$。带宽保证 $A_R\ell^3\|\nabla Y\|_{L^2}\to0$。在 [双频带证明](TWO_BAND_WARD_ZH.md) 中以标量 $U_s=Y(X_s)$ 取代时间向量，仍有 $E\|U_s\|^2=1+o(1)$，且 (5) 支付全部导数和场乘积代价。沿真实过程方程多 $(-e_0/\mathcal N+b_T)ds$，只有以下三处受影响。

1. $m'_s$ 多 $-e_0/\mathcal N+E_x b_T$，二范数有界。局部 $F_s$ 加上 $C\int W_y(r)(1+E_x|b_T(r)|^2)dr$ 后，仍有 $E\int F_s\le C$ 及 $|n'_s|^2\le C\Phi_s F_s$。双壳的条件协方差估计由此不变。
2. $M_s=\Pi U_s$ 受力只多 $\Pi b_T$。其平方恒等式中新增配对至多 $C\varepsilon_T\|M_s\|_{L^2}$。
3. 配对 $H_s n_s$ 在壳内，与 $e_0$ 正交。其与 $b_T$ 的期望配对至多 $C\varepsilon_T$，因为条件固定 $n_s$、$H_s$ 的条件二矩有界。

故该文式 (12) 的两项仍不能同时消失，证明第一式。此过程没有把静态梯度的范数当成时间梯度平方积分。

## 4. 条件电流与联合形变协方差

由 (1) 第二式，$\|u_0\|_{L^2(\mu)}\le C\mathcal N d_u^{1/50}$，其中 $u_0=\int u$。代入 R113 的真实通量 $k-J_\psi=D E[u_0\mid q]$ 即得 (1) 最后一式。为用 $\Omega$ 配对，注意其多项式部分的条件二矩由 R108 和 $\|PX^2\|^2\le\int X^4$ 给出。得分部分 $D q(\log p)'(q)$ 也有统一二矩。确实，边缘得分是全态方向得分的条件均值，方向 $e_0$ 用单位时间终端平移和鞅四矩不等式有
$$
 E|\partial_{e_0}\log\rho|^4\le C V^2 E[1+(\int X^4)^2]\le C V^2 .
$$
再用 $E q^4\le C$ 即可。因此 $\|\Omega\|_{L^2(q)}\le C$。$\lambda$ 的同阶界见 ORTHOGONAL_WARD。由 Cauchy 和 $E k=s^2$ 得 (2)。

还能同时约束 R113 的**另一条**隐反馈。以 $w=u-E[u_0\mid q]e_0$，$\widetilde C,c(q)$ 完全按 R113。记 $R_2=E\int X^2 u$，$R_\tau=-E\int Xu$，$R_a=E\int |\nabla X|^2u$。则
$$
 \boxed{\quad
 1+|R_2|+|R_a|+|R_\tau|+
 \left|E\langle\widetilde C-c(q)e_0,w\rangle\right|
 \le C\mathcal N d_u^{1/150}.\quad}                            \tag{6}
$$
令 $v=u/\mathcal N$。对 $Z=X$ 或 $|\nabla X|$，由 (5) 及真实四阶矩，
$$
 E\int Z^2|v|
 \le (E\int Z^2|v|^2)^{1/3}
      (E\int Z^4)^{1/3}
      (E\int |v|)^{1/3}\le C d_u^{1/150}.
$$
$|X|\le1+X^2$ 给质量通道。式 (4) 将固定常数也吸收到右端。最后 R113 式 (3) 给
$$
 E\langle\widetilde C-c(q)e_0,w\rangle
   =18R_a+6\tau+E\int X^2-V E[\Omega(k-J_\psi)] .
$$
用 (1) 和 $\|\Omega\|_2\le C$ 即得 (6)，没有要求未投影六阶矩或单独的得分乘法算子界。由同一论证，ORTHOGONAL_WARD 式 (4) 中的条件协方差以 $C\mathcal N d_u^{1/50}$ 控制，其余的 $\mathcal H_B$ 由 $C\mathcal N d_u^{1/150}$ 控制。

所以在 $\tau_{\rm int}=O(\chi),\ d_u\to0$ 下，R113 中真实联合形变协方差为 $o(\chi)$，电流记忆承担标量载荷的全部首阶。反之若该形变项或主动通道有 $\chi$ 阶的非零下界，则必须 $\tau_{\rm int}/\chi\ge c d_u^{-1/75}$。以上是原模型的定量条件分流。没有证明 $d_u\to0$、$\tau_{\rm int}=O(\chi)$ 或当前路径不允许电流抵消。未给出固定负质量的完整临界判定。全程无新物理积分、无确认集访问，同目录 `check_current_memory.py` 核对幂次与系数。
