# 真实条件电流和跨模反馈的一条联合有号下界

承接 [R115](https://github.com/starpacker/TIRG/blob/aba10671a8fbf7422c9c4874fd83311060b83908/final_20261231/ROUND_115_TRUE_CLOCK_HIDDEN_FLUX_ENERGY/REPORT_ZH.md)。原三维 M1、尖球、零外场、固定 $a=.18\sqrt3$，$\beta=-\tau$，$V=R^3$，$D=1/V$，$K=-\Delta$。空间积分均归一。令 $q=\int X$，$\chi=V{\rm Var}(q)$，$u=\partial(-L)^{-1}(q-Eq)$，$R_F=E\int u$，$R_a=E\int|\nabla X|^2u$。真实有号 Green–Kubo 时钟满足 $\chi T_q=E\|u\|^2$。固定盒静态存在性见[响应证明](../fixed_test/RESPONSE_WARD_ZH.md)。

**定理。** 每行在对应闭区间的全部充分大盒成立。若 $R_F\ne0$，令 $\mathcal B=\chi T_q/R_F^2$。常数 $s,\theta,\nu,t,\ell$ 在[有理脚本](check_joint.py)内逐行给定。令 $C=(1-4s)/6,\ p=(1-s)(9-6a^2/s)$，$\omega=\ell[\beta+p\theta^2/(1-2\theta)]/2$，$h=6\ell Ct-3\theta-\ell/2$。则有
$$
 \boxed{R_aR_F\ \ge\ [c+\omega B_*]R_F^2-\omega\,\chi T_q+hR_F.} \tag{1}
$$
式 (1) 也覆盖 $R_F=0$。不要求 $T_q=T_m$、响应同号、典型窗口、密度极限或实际 FDT。

| $\beta$ | $B_*$ | $c$ | $\omega$ 上界 |
|---|---:|---:|---:|
| $[0,.234]$ | 1.45 | .005 | .359 |
| $[0,.20]$ | 1.60 | .010 | .277 |
| $[0,.15625]$ | 2 | .010 | .178 |
| $[0,.10]$ | 3 | .010 | .092 |
| $[0,.05]$ | 6 | .010 | .039 |

因此若 $|R_F|\to\infty$ 且 $\limsup\mathcal B\le B_*$，则 $\liminf R_a/R_F\ge c$。反之在外场响应发散时 $R_a/R_F\to0$ 强制 $\liminf\mathcal B\ge B_*+c/\omega_{\max}$。在 .234、.15625 两点，这至少分别给出 1.4639、2.0561。该量约束条件电流与耦合项之和。事实上令 $g(q)=E[\int|\nabla X|^2\mid q]$、$A=P|\nabla X|^2$、$w=u-E[u_0\mid q]e_0$，则[实际条件通量式](../fixed_test/CONDITIONAL_ACTIVE_ZH.md)给
$$
 R_a=VE[gk]-\left(VE[gJ_\psi]-E\langle A-ge_0,w\rangle\right).
$$
在 $R_F>0$ 时，以 (1) 的右端除以 $R_F$，再从 $VE[gk]$ 中减去，就给出了括号的有号上界。

## 1. 三个同时成立的能量约束

非零 $R_F$ 时记 $v=u/R_F$，$z=E\int X^2$，$d=E\int X^4-z^2$，$G=E\int|\nabla X|^2$，$r=z-6\beta$。常平移 Ward 及[共同度量](../tangent/SYNC_HARDY_ZH.md)给
$$
 E\int X^2 v=6\beta+6/R_F,\quad
 C E\|Xv\|^2+p E\|\nabla v\|^2+(1-s)D E\|\partial v\|_{\rm HS}^2
 \le \beta\mathcal B+1/R_F .                                  \tag{2}
$$
后一式直接将 $-(L+Db^T)v=e_0/R_F$ 与 $(I-sK)v$ 配对，$b$ 是实际漂移。将 $Xv$ 换成 $X(v-t)$ 后，右端增加 $C(t^2 z-12t\beta-12t/R_F)$。此外 $E\int v=1$ 且 $K$ 谱在 $[0,1]$，故
$$
 E\|(K-\theta)(v-1)\|^2
 \le (1-2\theta)E\|\nabla v\|^2+\theta^2(\mathcal B-1).
$$

## 2. 以同一个末端得分分解主动项与径向平衡

沿用[单点证书](../fixed_bias/BIAS_ZH.md)第 2 节。可直接用 $U=-D\sum_i d_i S_i e_i$，$S_i$ 为实际稳态得分，因末窗平移量在给定终态下条件期望为 $-S_i$。于是 $E[U_i F]=D d_i E[\partial_i F]$。$K e_i=k_i e_i$，取 128 壳同一组 $\omega_i,d_i$，使用所在行质量上端及 $Q_{\rm ref}=14$。令 $g_0=D\sum k_i d_i$，$M=D\sum k_i^2d_i^2$，$e=G-H$。以下对任意大盒子列在矩收敛后书写，$H=H_0+H_1z+H_2(d+z^2)+H_3G$ 使用该证书的外包下界。有限盒格点误差趋零，最后回到充分大盒。
$$
 E\|K(X-U)\|^2\le E\|\nabla(X-U)\|^2\le e .
$$
空间分部及场坐标分部给
$$
 \frac{R_a}{R_F}
 =g_0+t(G-g_0)+\frac\theta2(r-6/R_F)
   +E\langle K(X-U),X(v-t)\rangle
   +D\sum_i k_i d_i E\langle X e_i,\partial_i v\rangle
   -\frac12 E\langle X^2-z,(K-\theta)(v-1)\rangle .
$$
关键是 $\int|\nabla X|^2v=\int (KX)Xv-\int X^2 Kv/2$。得分项中 $\sum_i k_i d_i e_i^2$ 逐位置为常数。三项余量分别用 (2) 的三项支付，$2ab\le a^2/\ell+\ell b^2$。得到
$$
\begin{split}
\frac{R_a}{R_F}\ge {}&
 (1-t)g_0+tG+\theta r/2+\frac{h}{R_F}
 -\frac{1}{2\ell}\left(\frac eC+\frac{Mz}{1-s}+
                 \frac{(1-2\theta)d}{4p}\right)\\
 &-\frac\ell2\left[\beta\mathcal B+C(t^2z-12t\beta)
             +\frac{p\theta^2}{1-2\theta}(\mathcal B-1)\right].
\end{split}                                                   \tag{3}
$$
取极限只为核对 (3) 右侧扣掉 $h/R_F-\omega(\mathcal B-B_*)$ 之后的静态常数。无需假定 $\mathcal B$ 或 $1/R_F$ 有界。

## 3. 解析消元与脚本所检查的不等式

令 $\alpha=1/(1-H_3)$，$h_i=\alpha H_i$，$G=h_0+h_1 z+h_2(z^2+d)+\alpha e$。由单点证书式 (1) 和 $E\langle X^2,KU\rangle=2(Eq)g_0$，用 $Eq\le3/4+z/3$ 及 $9a\sqrt{de}\le\nu e+81a^2d/(4\nu)$，
$$
 \begin{aligned}
 d_d d+d_e e&\le B(z),\\
 d_d &=1-81a^2/(4\nu)+162h_2,\qquad d_e=162\alpha-\nu,\\
 B(z)&=18n+18\beta z-z^2-162(h_0+h_1z+h_2z^2)
       +18a(3/4+z/3)g_0,\qquad n=4\pi/3 .
 \end{aligned}
$$
在 (3) 中用上式，取
$$
 W=\max\{(1/C-2\ell t\alpha)/d_e,\ ((1-2\theta)/(4p)-2\ell t h_2)/d_d\}>0.
$$
则含 $e,d$ 的总扣减至多 $WB(z)/(2\ell)$。其余部分关于 $z$ 为二次式。脚本以 $g_0$ 下端乘 $1-t$、上端用于 $B(z)$，M 用上端，余下多项式在 $z\ge0$ 上的最小值用顶点或零点求出。$h_2,\alpha,W$ 不依赖区间内的质量，$h_0$ 对 $\beta$ 凹、$h_1$ 仿射，两个端点的下包可线性插值。故只需核对两端点处的全部 z。表中所有 c 均留有严格余量，方可从极限返回有限大盒。没有重新运行物理积分或访问确认集。

**未决点。** 若响应的状态依赖部分远大于均值，或外场响应本身不发散，(1) 仍允许完全抵消。仅凭 $\chi$ 发散不能将它们排除。
