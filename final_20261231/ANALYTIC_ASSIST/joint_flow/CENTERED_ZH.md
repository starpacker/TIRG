# 两次得分平移与完整 Fisher 迹，全窗静态、全频和时间积分的有号界

沿用[混合梯度证明](MIXED_ZH.md)的原 M1、稳态、算子及记号。仍是三维真实尖球、零外场、$a=.18\sqrt3$，$\beta=-\tau$。本篇改进该文的两点阈值并覆盖全窗。未加入任何物理积分、确认集或对称化动力学。

**结论。** 对各行全部充分大盒，设 $c=.0105+\omega B_*$。$\omega>0,\ h<0$ 在式 (10) 给出。真实静态外场和主动响应满足
$$
 \boxed{\quad R_aR_F\ \ge\ c R_F^2-\omega\,\chi T_q+h R_F.\quad} \tag{1}
$$

| $\beta$ | $B_*$ | $\omega$ 上界 | $h$ 下界 |
|---|---:|---:|---:|
| $[.19,.234]$ | 4 | .062319 | −.207232 |
| $[.15625,.19]$ | 5.5 | .042076 | −.194831 |
| $[.12,.15625]$ | 8 | .029030 | −.182353 |
| $[.10,.12]$ | 11 | .019941 | −.177383 |
| $[.06,.10]$ | 14 | .015450 | −.163635 |
| $[.03,.06]$ | 25 | .008277 | −.154462 |
| $[0,.03]$ | 50 | .003930 | −.137880 |

端点可任取适用行。特别地若 $|R_F|\to\infty,\ R_a/R_F\to0$，则 $\liminf\chi T_q/R_F^2\ge B_*+.0105/\omega_{\max}$，在 .234 超过 4.16，在 .15625 超过 8.36。若取[漂移残差](../joint/DRIFT_ZH.md)的 $\mathcal D_{1/\chi}$，在 $\chi\to\infty$ 且 $R_a/\chi\to0$ 时，两点的残差下极限分别超过 75.9%、88%。后一句不预设 $R_F/\chi$。

沿用[全频与时间窗](../joint_ward/DYNAMIC_ZH.md)的记号，令 $u_t=\partial P_t q,\ F_t=E\int u_t,\ A_t=E\int|\nabla X|^2u_t,\ N_t^2=E\|u_t\|^2$，帽表示因果 Fourier 变换。对任意 $T\ge0$ 和任意实频率 $\zeta$，同一行还给出
$$
\begin{split}
 \int_0^T F_t A_t\,dt
 &\ge c\int_0^T F_t^2\,dt-\omega\int_0^T N_t^2\,dt+h/2,\\
 \Re(\overline{\widehat F}\widehat A)
 &\ge c|\widehat F|^2-\omega E\|\widehat u\|^2+h\Re\widehat F .
\end{split}                                                     \tag{2}
$$
因此 $\chi\to\infty$ 且 $\limsup\int_0^\infty F_t A_t\,dt/\chi\le0$ 时，积分灵敏度平方中随状态变化的比例下极限在 .234 超过 75.9%，在 .15625 超过 88%。这些条件与静态响应相消不同。结论允许实际时钟更慢或真实外场响应偏弱。

## 1. 两个平移对应的分部项

采用前篇 (2)–(5) 的 $X,Z=X-U,U,g,z,m,Q,d=Q-z^2,G,B_X,v,w,\lambda,\eta=1-\lambda,\theta,\alpha,b,M,s=1/4,C,\ell,f$。每行末端壳权选择 [weights](../joint_ward/check_residual.py)，ref 为区间上端 $t_+$。若区间下端为 $t_-$，全行共用
$$
 p=(1-s)\big[9-6a^2(1-s)/s\big]+s\min((1-s)t_+,t_-) .
$$
这满足前篇 (2) 实际梯度系数在 $k=0,1$ 的两个端点下界。保留度量 $M$ 在场导数项上的作用，不先取最小特征值。记 $J=D\sum_i d_i,\ U_0=E\|U\|^2,\ U_1=E\|\nabla U\|^2,\ e=E\|\nabla Z\|^2=G-2g+U_1$。本篇 $U_0$ 是平方期望。

先设 $R_F\ne0$。第一处把前篇 (2) 的 $P[X(v-f)]$ 再平移成 $P[X(v-f)]-r U$。因
$$
 E\langle Xv,U\rangle=J+D\sum_i d_i E\langle X e_i,\partial_i v\rangle ,
$$
能量右侧增加
$$
 C\big[r^2U_0-2r(1-f)J-2r D\sum_i d_i E\langle X e_i,\partial_i v\rangle\big].
$$
前篇 (3) 的对应配对补回 $\eta r(g-U_1)$。第二处把该式 $\mathcal D$ 中的 $B_X$ 换为 $B'=B_X-2jU$，补回 $-\eta j E\langle w,(K-\theta)U\rangle$。它也是场坐标分部项。于是 Young 不等式中场导数的对偶向量在第 i 个输入方向变成
$$
 d_i[(a_k X+b_k)e_i+\lambda\nabla X\cdot\nabla e_i],
 \qquad a_k=\ell C r+\eta k,\qquad b_k=j\eta(\theta-k),\quad k=k_i .
$$
这里 $\ell C r$ 来自能量右侧在最终下界中的负系数 $-\ell/2$。这些平移均作用于实际末态得分，不要求平衡。

## 2. 场导数的带权代价

记 $\rho=s/(1-s)$。对保留输出频率 $0\le k'\le1$，
$1/(1-sk')\le1+\rho k'$。右侧在所有球外频率也非负，故可在这个上包中去掉输出 P。写 $\int_* F=4\pi\int_0^1 y^2F(y^2)\,dy$，$d_k$ 是该半径位置所取壳权，区别于标量 d。有限盒以格点和代替 $\int_*$。对偶代价上界为 $C_0+C_m m+C_z z+C_G G$，其中
$$
\begin{split}
 (C_0,C_m,C_z)&=\int_*d_k^2(1+\rho k)(b_k^2,2a_k b_k,a_k^2),\\
 C_G&=\int_*d_k^2\left[\lambda^2 k/3+
  \rho\left(a_k^2-4\lambda a_k k/3+\lambda^2(k^2+k)/3\right)\right].
\end{split}                                                     \tag{3}
$$
为核对交叉项，复指数输入频率 $\xi$ 作用到场频率 $l$ 时，X 的系数为 $a_k-\lambda \xi\cdot l$，输出频率平方为 $k+2\xi\cdot l+|l|^2$。同一球壳奇次项消失，二次项平均为 $k|l|^2/3$。唯一四次场频率项以 $|l|^4\le |l|^2$ 上包。实正交基与复指数基给相同平方和。

## 3. 保留径向交叉项，再用一个自由参数

以前篇 (4) 的 $m_0,\gamma$ 定义
$$
\begin{split}
 D_*&=\eta^2(1-2\theta)/(4p)+u_*,\\
 E_*'&=6\lambda^2/s+\max_{k=0,1}
      \{\eta^2 k/C+\lambda^2 b^2\gamma(k)/p\}+u_* \nu^2,\\
 W&=\eta\lambda b m_0/(9ap)+2u_* \nu/(9a),\qquad
 q_* =18a W j-2\ell\eta r,\\
 U_*&=E_*'-q_*,\qquad K_*=4j^2D_*+\ell^2 C r^2,\qquad T_*=\xi_*+K_*J^2.
\end{split}                                                     \tag{4}
$$
$u_*>0,\nu<0,\xi_*>0$ 为脚本参数。这里 $\xi_*$ 是 Fisher 乘子。验证 (4) 时，前篇 (4) 使用 $B'$。记 $l'=E\langle B',KZ\rangle$，径向恒等式中的 $l=l'+2j(g-U_1)$。把 $W[18n+18\beta z+18amg+9al-Q-162G]=0$ 加入代价，剩下的 $l'$ 项为 $2u_*\nu l'$，它至多
$u_* E\|B'\|^2+u_*\nu^2e$。还用
$$
 E\|B'\|^2\le d-8jmJ+4j^2 U_0,\qquad
 q_*(g-U_1)=q_*(G-g-e).
$$
这些等式解释了为何 (4) 中的 $U_*$ 和 $K_*$ 都必须随两次平移改变。

## 4. Fisher 迹只扣减一次

用前篇的单点四次势检验，其下端记 $E_{\rm low}$，四个系数为 $p_1,\ldots,p_4$。在用末端得分上包之前，直接有
$$
 0\le U_0/J^2-E_{\rm low}+(p_1+18\beta p_3)m+p_2z+p_4Q+18a p_3 G .
$$
把它乘 $\xi_*$ 加入代价后，所有得分平方项合成 $U_*e+T_*U_0/J^2$。实际稳态的[全 Fisher 迹](../response/RESPONSE_ZH.md)给
$$
 D^2\sum_i E S_i^2=D\sum_i(9k_i-\beta+z/6).
$$
终端平移的上端函数 $I(k)$、$B$、$H$ 取[单点证书](../fixed_bias/BIAS_ZH.md)式 (3)–(4)。定义
$$
 \Delta=\int_*[I(k)-(9k-\beta+z/6)] .
$$
对满足所有壳及各壳左端
$$
 d_k^2[U_*k+T_*/J^2]\ge\sigma>0,\quad U_*>0                      \tag{5}
$$
的参数，有极限上包
$$
 U_* e+T_* U_0/J^2 \ \le\ U_*(G-H)+T_* B-\sigma\Delta .         \tag{6}
$$
确切地，先在有限盒从每个得分平方的权中减去同一个 $\sigma$，只对非负余权用终端平移上界，再按真实迹加回原来的部分。脚本对 (5) 留有正余量，故权的格点极限不会改变这个操作。亦可先取略小 $\sigma$ 再送到表中所选数值。$\Delta$ 展开时，写 $y=9k-\beta$，被积式为
$$
 \frac{(\omega_k-y)^2}{4\omega_k}
  +\frac{y-\omega_k}{12\omega_k}z+\frac{Q}{144\omega_k}
  +\frac{a^2 k G}{3\omega_k}.
$$
此处 $\omega_k$ 是壳控制率。减去的 $\sigma\Delta$ 不可重复用于另一条单项界。

## 5. 各段的有理复算

以 $B_i,H_i,\Delta_i$ 表示三个仿射式在 $(1,z,Q,G)$ 的系数，序号从 0 起。令
$$
 M_*=\max\{0,C_m-8jJD_*+18a Wg+\xi_*(p_1+18\beta p_3)\}.
$$
使用 $0<m\le3/4+z/3$，得到代价上包
$$
 \mathcal P_{\rm new}\le A_0+A_1 z+A_2 z^2+(D_*+A_2)d+A_3G,       \tag{7}
$$
其中
$$
\begin{split}
 A_0={}&C_0-2\ell^2 C r(1-f)J-q_*g-U_*H_0+T_*B_0-\sigma\Delta_0\\
   &-\xi_*E_{\rm low}+18n W+3M_*/4
      +\ell^2[\beta B_*-12C\beta f+p\alpha(B_*-1)]\\
   &+6\ell\eta\theta\beta-2\ell(1-\eta f)g,\\
 A_1={}& C_z-U_*H_1+T_*B_1-\sigma\Delta_1
         +\xi_*p_2+18\beta W+M_*/3+\ell^2 Cf^2-\ell\eta\theta,\\
 A_2={}&-U_*H_2+T_*B_2-\sigma\Delta_2+\xi_*p_4-W,\\
 A_3={}& C_G-2\ell\eta f+E_*'-U_*H_3+T_*B_3-\sigma\Delta_3
                 +18a\xi_*p_3-162W .
\end{split}                                                     \tag{8}
$$
[check_centered.py](check_centered.py) 对每行在两个端点核验
$$
 D_*+A_2<0,\quad A_3<0,\qquad
 -(A_0-A_1^2/(4A_2))/(2\ell)>.0105.                            \tag{9}
$$
各行内部 $A_2,A_3$ 固定。$M_*$ 为凸函数。对固定的 $z\ge0$，(7) 的其余质量依赖中，$I(k)$ 前的总权为 (5) 左边减 $\sigma$，非负，且 $I(k)$ 对质量参数凸。其余项仿射，故两个端点足够。这里凸性先用于未作有理舍入的精确壳积分，端点再用脚本的定向外包。各行表中
$$
 \omega=\ell(\beta+p\alpha)/2,\qquad h=6\ell C f-3\eta\theta-\ell/2 .
                                                                    \tag{10}
$$
与前篇一样，所有格点余量只作用于静态截距。按任意子列取极限及 (9) 的统一严格余量返回所有充分大盒。$R_F=0$ 时 (1) 直接成立。

## 6. 同时作用于真实脉冲和任意频率

为表明无需对相位假设正性，考虑 $\dot u=(L+DF^*)u+b_{\rm in}e_0$，F 在此处导数中指实际漂移。用 $F_t,A_t$ 表示该解的外场与主动平均，$M_t=E\langle u,Mu\rangle$。令 $H_t=b_{\rm in}-\dot F_t$。如[时间窗证明](../joint_ward/DYNAMIC_ZH.md)第 2 节，$E\int X^2 u=6(\beta F_t+H_t)$，能量式中的实源项为 $\Re(\overline F_t b_{\rm in})-\dot M_t/2$。把上述平移分别乘 $F_t$，使用 $u-F_t$ 代替 w。所有对偶测试向量取 $F_t$ 倍，再配对取实部。各项静态代价都是原式乘 $|F_t|^2$，包括 (4) 中额外的 $2u_*\nu l'$。无须除以 $F_t$。这给出
$$
\begin{split}
 \Re(\overline F_t A_t)\ \ge\ &
 c |F_t|^2-\omega E\|u\|^2+
 (h+\ell/2)\Re(\overline F_t H_t)\\
 &-\ell\Re(\overline F_t b_{\rm in})/2+\ell\dot M_t/4 .
\end{split}
$$
对频域取 $u=e^{i\zeta t}\widehat u,\ b_{\rm in}=e^{i\zeta t}$ 即得 (2) 第二式。对原脉冲取 $b_{\rm in}=0,\ u_0=e_0$，端点原函数为 $\ell M_t/4-(h+\ell/2)|F_t|^2/2$，由 $M_t\ge|F_t|^2,\ h<0$ 非负，初值 $-h/2$。得到 (2) 第一式。再用 $E u_t=F_t e_0$ 及 $\int N_t^2dt=\chi/2$ 即得比例结论。证明只给压力下界，尚未证明实际时钟或残差满足足以排除相消的上界。
