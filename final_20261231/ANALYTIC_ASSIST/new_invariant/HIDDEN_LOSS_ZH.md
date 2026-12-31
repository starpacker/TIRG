# 低坐标的连续完整历史仍丢失固定比例的驱动信息

原 M1，三维尖球、固定 $a=.18\sqrt3$、$\beta\in[0,.234]$。观测任意实 Fourier 坐标组 $L$，只要求所含波数 $|k|\le1/4$。可以只取零模，也可以取整个低球，坐标数随体积增长。沿用[有号创新](INNOVATION_ZH.md)的双边平稳记号，$Y=P_LX,\ h=P_Lb,\ r=h-E[h\mid\mathcal Y_t]$，$B$ 为原低 Brownian 驱动，$\mathcal Y_{\mathbb R}$ 表示全部过去和未来的低轨道。

**主结论。** 存在与盒长、质量、观察秩无关的 $\kappa>0$，对一切充分大盒及任意确定性 $f\in L^2(\mathbb R;L)$，
$$
 \boxed{\quad E\operatorname{Var}\left(\int f\cdot dB\ \middle|\ \mathcal Y_{\mathbb R}\right)
 \ \ge\ \kappa\int_{\mathbb R}\frac{\|\widehat f(\omega)\|^2}{1+\omega^2}
                                    \frac{d\omega}{2\pi}.\quad}        \tag{1}
$$
这里取 $\widehat f(\omega)=\int e^{-i\omega t}f(t)dt$。即使对低记录使用任意非线性、可看未来的估计量，也有不可消除的均方误差。其来源是空间局部三次项的曲率，在联合主动漂移的真实环境中仍严格可见。下界没有对隐藏切向稳定性的要求。

## 1. 一个有确定符号的真实空间配对

以下空间积分一律为归一化 Haar 平均，$D=R^{-3}$，$K=-\Delta$。记
$$
 c(X)=-X^2/6+2aK X .
$$
取非负、径向、非零的 $C_c^\infty$ 乘子 $t(k)$，支撑在 $.55<|k|<.65$，$T=t(-i\nabla)$。其真实空间卷积和一阶导数的 $L^\infty$ 算子界均与体积无关。确实，连续 Fourier 逆变换及导数是 Schwartz 函数，周期化后以普通体积测度卷积，绝对积分至多为全空间绝对积分。$T$ 自伴。

我们先证对于 $F(X)=(Tc(X))(0)$，
$$
 \inf_{R,\beta} E[F\tanh F]>0                                         \tag{2}
$$
其中只取充分大的 $R$。选非负、偶、光滑、支撑在 $|k|<.5$ 且在 $|k|\le .4$ 严格正的 $\psi$，以 $k\in R^{-1}\mathbb Z^3$ 置
$$
 w(x)=D\sum_k \psi(k)e^{ik\cdot x}.
$$
有 $\|w\|^2+\|Kw\|^2+\|\nabla w\|^2=O(D)$，$w,\nabla w$ 一致有界。Riemann 和给
$$
 T(w^2)(0)=D^2\sum_{k,l}t(k+l)\psi(k)\psi(l)
 \longrightarrow \iint t(k+l)\psi(k)\psi(l)\,dk\,dl>0.
$$
因此 $F(X+w)+F(X-w)-2F(X)=-T(w^2)(0)/3$ 与 $X$ 无关且绝对值统一离零。这里 $2aK X$ 被两次差分严格消去，原稳态仍为有主动驱动的稳态。

设 $\mu$ 为该稳态，$\mu_\pm$ 为平移 $\pm w$ 后的律。则
$$
 \operatorname{Ent}(\mu_\pm\mid\mu)
 \le\frac1{4D}\int_0^1 E\|\pm w+b(X_s)-b(X_s\pm sw)\|^2ds \le C.         \tag{3}
$$
第一步把真实稳态路径在 $[0,1]$ 上变为 $X_s\pm sw$。新漂移为 $\pm w+b(x\mp sw)$。两条路径都不爆炸，逐球停止换测度再去停止，其熵为右侧第一式，末端投影只降低熵。第二步只用投影压缩、$w,\nabla w$ 的界和平移不变性。例如 $E\|X_s^2w\|^2=(E\int X^4)\|w\|^2$，$E\|\nabla X_s\cdot\nabla w\|^2\le(E\|\nabla X\|^2)\|\nabla w\|^2$。所需二、四次矩及梯度矩见[真实滤波](FILTER_ZH.md)第 5 节。

取固定小 $\delta>0$，由两次差分，$|F|,|F(X+w)|,|F(X-w)|$ 至少一个大于 $\delta$。对事件 $A=\{|F|>\delta\}$，三种测度之一满足概率至少 $1/3$。由二点熵下界 $\operatorname{Ent}(\nu\mid\mu)\ge \nu(A)\log(1/\mu(A))-\log2$，得 $\mu(A)\ge e^{-3(C+\log2)}$，故 (2) 成立。

## 2. 从单点配对到任意低频方向

令 $U_s=T\tanh(Tc(X_s))$，再取固定小 $\epsilon>0$，
$$
 u_s=\epsilon^{-1}\int_{s-\epsilon}^s U_l\,dl.
$$
$u_s,\dot u_s,\nabla u_s$ 一致有界，适应原全历史，Fourier 支撑仍在所选环上。由 (2)、平移不变性和自伴性，$E\int c(X_s)U_s=E[F\tanh F]$。对 $0\le s-l\le1$，由原 SDE 和 [R108](https://github.com/starpacker/TIRG/commit/1d4a1f39f20d6435494888085a0eabccc301c3af) 的 $E\|b\|^2$ 一致界，
$$
 E\|X_s-X_l\|^2\le 2(s-l)^2 E\|b\|^2+4DN(s-l),\qquad
 E\|c(X_s)-c(X_l)\|_1\le C\sqrt{s-l}.
$$
以第二式乘 $\|U_l\|_\infty$ 控制平滑误差。故可将 $\epsilon$ 与体积无关地固定，使
$$
 m_R=E[c(X_s)(x) u_s(x)]\ge m_*>0,\qquad E[u_s(x)\nabla X_s(x)]=0 .    \tag{4}
$$
最后一式用平稳路径的空间平移和反射不变性，来自方程对称性与有限盒稳态唯一性。

取任意确定性 $\phi\in C_c^\infty(\mathbb R;L)$，以场乘积置 $d_s=u_s\phi_s$。其频率严格介于 $.30$ 和 $.90$，故留在原尖球内，且 $P_L d_s=0$。对任意低向量 $e$，
$$
 E\langle e,Db(X_s)d_s\rangle
 =E\int d_s\{e c(X_s)-2a\nabla e\cdot\nabla X_s\}
 =m_R\langle e,\phi_s\rangle .                                        \tag{5}
$$
线性项因频带不交消失，主动项按空间分部原样保留。令 $p_s=\dot d_s-Db(X_s)d_s$。由 $u$ 及其导数的界，
$$
 E\int\|p_s\|^2ds\le C_0\int(\|\phi_s\|^2+\|\dot\phi_s\|^2)ds .        \tag{6}
$$
为明确秩的一致性，$\|Kd_s\|\le\|d_s\|$，三次微分项平方按 $E\int X_s^4|\phi_s|^2\le C\|\phi_s\|^2$ 控制。主动微分项按 $E\int|\nabla X_s|^2(|\phi_s|^2+|\nabla\phi_s|^2)\le C\|\phi_s\|^2$ 控制。整个估计没有用 $\|\phi_s\|_\infty$。

## 3. 与低记录正交的真实噪声方向

置 $M_\phi=\int p_s\cdot d\mathcal W_s$，其中 $\mathcal W$ 为全噪声。由[低得分分部](LOW_SCORE_ZH.md)式 (4)，
$$
 E[M_\phi\mid\mathcal Y_{\mathbb R}]=0 .
$$
确实，对任意有限时刻的低柱测试，在其最早时刻和 $\phi$ 支撑之前开始，给定完整过去。变分 $d$ 适应且初值为零，$u$ 使用的更早历史也已给定，所有低记录的变分都为零。再用柱测试稠密性。对 $W_f=\int f\cdot dB$，Itô 等距与 (5) 给
$$
 E[W_f M_\phi]=-m_R\int\langle f_s,\phi_s\rangle ds .
$$
由 Cauchy 和 (6)，$E\operatorname{Var}(W_f\mid\mathcal Y_{\mathbb R})$ 至少为
$m_*^2|\int\langle f,\phi\rangle|^2/(C_0\|\phi\|_{H^1}^2)$。取上确界，由 Plancherel 即得 (1)，可取任何 $0<\kappa\le\min(1/2,m_*^2/C_0)$。复测试按实虚部分扩张。

## 4. 驱动、反馈残差与静态响应的严格缺口

**残差谱。** $I_f=\int f\cdot dI$ 可由低记录恢复，$\int f\cdot r\,dt=\sqrt{2D}(I_f-W_f)$，且 $I_f,W_f$ 的二矩均为 $\|f\|_2^2$。因此 $I_f-W_f$ 和 $I_f+W_f$ 的方差都至少等于 (1) 的右侧，由平行四边形恒等式，
$$
 \frac{2D\kappa}{1+\omega^2}I_L
  \preceq S_r(\omega)
  \preceq\left(8D-\frac{2D\kappa}{1+\omega^2}\right)I_L
 \qquad\text{几乎处处}.                                                \tag{7}
$$
特别是在任意趋向零频的带宽内，隐藏残差和热噪声之间存在体积一致的严格有号抵消，同时达不到最大可能抵消。

**给定完整起点的传递。** 对 $z=\sigma+i\omega,\ \sigma>0$ 和单位低向量 $e$，令 $f_s=\sqrt{2\sigma}e^{-zs}e\,1_{s\ge0}$，$\phi_s=(1-e^{-s})f_s$ 在正半轴定义，负半轴为零。取支撑在正半轴内的光滑紧支函数作 $H^1$ 逼近。上一节的正交性此时也适用于 $\sigma(X_0,\mathcal Y_{\mathbb R})$，因为起始时刻可以取 0。$\int\langle f,\phi\rangle=1/(1+2\sigma)$，$\|\phi\|_{H^1}^2\le3(1+|z|^2)$。亦可直接用 (6) 得到极限。结合[隐藏初值响应](SMOOTHER_ZH.md)式 (1)，
$$
 E\|A_\infty(z;e)\|^2
 =E\operatorname{Var}(W_f\mid X_0,Y_{[0,\infty)})
 \ge \frac{\kappa}{3(1+2\sigma)^2(1+|z|^2)} .                         \tag{8}
$$
这里复内积与配对按共轭延拓。用可观测的 $I_f$ 与 $W_f$ 的协方差同时得到 $I_L-H(z)$ 的算子范数平方至多为 $1$ 减去 (8) 右侧，$H$ 见[复频率公式](INNOVATION_ZH.md)。这对秩增长的整个低块成立。

**零模外场响应。** 取 $L$ 含零模 $q$，$e$ 为零模方向，$f=e\,1_{[0,T]}/\sqrt T$。令 $Z_T=\int_0^T(q_s-Eq)\,ds/\sqrt{2DT}$。$Z_T$ 是低记录函数，故由 (1)，
$$
 |E[Z_T W_f]|^2\le E|Z_T|^2
 \left(1-\kappa\int\frac{\|\widehat f(\omega)\|^2}{1+\omega^2}
                          \frac{d\omega}{2\pi}\right).
$$
每盒先令 $T\to\infty$，括号内的积分趋于 1，而 $E|Z_T|^2\to\chi T_q$，$E[Z_T W_f]\to R_F$。这里 $R_F=\int_0^\infty E\langle e,\partial P_t q\rangle dt$ 为真实静态均匀外场响应，$\chi T_q=D^{-1}\int_0^\infty\operatorname{Cov}(q_t,q_0)dt$。后一配对在有限 $T$ 下正是响应积分加权 $1-t/T$，由全 Brownian 分部得到。固定盒 Poincaré 给中心化半群二范数指数衰减，逐整数窗用能量等式也给 $\int_0^\infty\|\partial P_t q\|_{L^2(\mu)}dt<\infty$。故
$$
 \boxed{\qquad R_F^2\le (1-\kappa)\,\chi T_q .\qquad}                  \tag{9}
$$
即使只取零模、只看零频，热噪声线性解释的时钟份额也离 1 有体积无关的严格距离。

(1)–(9) 约束真实噪声与非线性反馈同时出现时的极端退化。下界常数可很小。它们不排除可预测漂移具有长记忆，也未给 $R_F$ 一个正下界或 $\chi$ 一个统一上界。特别地，(8) 离 0 有界，与离 1 有界是不同要求，后者仍需分析。
