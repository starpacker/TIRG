# 零模真实驱动的每个固定频带在零模轨道中严格可见

沿用[单零模算式](SCALAR_ZH.md)。这里不观察任何非零模。记 $B$ 为原零模 Brownian 驱动，$\mathcal Q=\sigma(q_t:t\in\mathbb R)$。固定任一个有限盒和 $0\le\beta\le.234$。对任意 $\Omega<\infty$，存在 $c_{R,\beta,\Omega}>0$，使所有 $f\in L^2(\mathbb R)$ 满足
$$
 \boxed{\quad
 E\left|E\left[\int f\,dB\ \middle|\ \mathcal Q\right]\right|^2
 \ge c_{R,\beta,\Omega}\int_{-\Omega}^\Omega
                    |\widehat f(\omega)|^2\,\frac{d\omega}{2\pi}.
 \quad}                                                              \tag{1}
$$
因此原场即使在某个频率的均值响应为零，也仍有可见的动力学响应。特别是固定盒零频外场的整条零模路径信息率严格正。[隐藏损失](HIDDEN_LOSS_ZH.md)给出反向的体积一致严格上界。这里的正下界允许依赖盒长。

## 1. 产生一个外场测试量，同时消去起始态的主项

把[式 (3)](SCALAR_ZH.md)第一行展开为有序乘积，按该文第 4 节把每次生成元替成前向差分，作用到常函数 1。由此得到物理时长 $\ell=17\epsilon$ 的零模测试量 $F_\epsilon(t)$。选 $0<\epsilon<1/17$。令 $g_\epsilon(x)=E_{x,t}^{0}[F_\epsilon(t)]$ 为原零场的条件预报，原稳态为 $\mu$。有
$$
 \|g_\epsilon\|_{L^2(\mu)}\le C_{R,\beta}\epsilon .                       \tag{2}
$$
再只在该窗口内添加测试外场 $\theta(s)=\lambda v(s-t)$，其中 $v(u)=\cos(\omega u)$ 或 $\sin(\omega u)$，$|\omega|\le\Omega$，窗口初态仍取原稳态。则
$$
 \left.\frac{d}{d\lambda} E_\mu^{\lambda v}F_\epsilon(t)\right|_{\lambda=0}
 =v(0)+O_{R,\beta,\Omega}(\epsilon).                                   \tag{3}
$$

证明同时适用于每个含 $n$ 次生成元的有序乘积。把每个 $(\mathcal P_\epsilon-I)$ 展开，对每一项右起依次以
$$
 \mathcal P_\epsilon p=\sum_{j=0}^m
             \frac{\epsilon^j}{j!}\mathcal L^j p+
 \int_0^\epsilon\frac{(\epsilon-u)^m}{m!}\mathcal P_u
                    \mathcal L^{m+1}p\,du
$$
展开，$p$ 为时间光滑的状态多项式，$m$ 取剩余总阶数 $n$ 减去已展开的阶数。生成元含时间前移，故时间依赖已包括在内。每个首次出现的积分余项保留其左侧全部乘法与转移，按 Markov 性看成至多 1 个物理时间单位内的状态多项式乘积。起点取 $\mu$ 时，其二范数有固定盒上界。对 $\lambda$ 在零处微分时，显式多项式系数的导数仍有界，路径律项只多一个确定漂移的 Gaussian 得分 $\int v\,dB/\sqrt{2D}$，仍有统一矩。故所有余项在除以 $\epsilon^n$ 前都是 $O_{R,\beta,\Omega}(\epsilon^{n+1})$，二范数及一阶扰动均适用。相消后每个差分必须至少贡献一阶，留下的唯一总阶数 $n$ 项就是原有序乘积。对总和用算子恒等式 $M_\theta 1=\theta(t)$，即得 (2)–(3)。

## 2. 原热驱动的双边响应核

记居中后的测试过程 $U_t=F_\epsilon(t)-E F_\epsilon(t)$。用
$$
 E\!\left[U_t\int f(s)dB_s\right]=\int k_\epsilon(u) f(t+u)\,du
$$
定义配对核。因 $U_t$ 平方可积，Riesz 表示给出二范数核，平稳性给出平移形式。此核在 $u>\ell$ 时为零。对 $0\le u\le\ell$，由 (3) 和真实外场的 Brownian 得分，
$$
 \int_0^\ell k_\epsilon(u)e^{i\omega u}\,du
       =\sqrt{2D}\,[1+O_{R,\beta,\Omega}(\epsilon)],
             \qquad |\omega|\le\Omega .                              \tag{4}
$$
负半轴必须单独控制，因为外场在测试开始前已经改变了隐藏分布。全 Markov 性和 Brownian 鞅表示给
$$
 k_\epsilon(-s)=\sqrt{2D}\, E[\partial_q P_s g_\epsilon(X_0)],
             \qquad s>0 .                                             \tag{5}
$$
这里 $P_s$ 表示原全状态半群。固定盒的 Poincaré 常数有限，见[有限盒证明](../moving_static/CONTINUE_ZH.md)。因此中心化半群二范数按 $e^{-\rho_R s}$ 衰减，$\rho_R>0$ 也允许依赖 $\beta$。在每个 $[j,j+1]$ 上，
$$
 2D\int_j^{j+1}E\|\partial P_s g_\epsilon\|^2ds
 \le e^{-2\rho_R j}\operatorname{Var}_\mu g_\epsilon .
$$
由 Cauchy、求和与 (2)，$\int_0^\infty |k_\epsilon(-s)|ds\le C_{R,\beta}\epsilon$。这一步保留了真实低模和所有隐藏模的共同历史。在固定盒先选 $\epsilon$ 足够小，由 (4) 得
$$
 \left|\int_\mathbb R k_\epsilon(u)e^{i\omega u}\,du\right|
      \ge \sqrt{2D}/2 \qquad (|\omega|\le\Omega).                      \tag{6}
$$

## 3. 从配对核转成整条低轨道的严格下界

因 $U_t$ 只使用长度 $\ell$ 的有限窗，该盒有
$$
 |\operatorname{Cov}(U_0,U_s)|\le E|U_0|^2
                   \exp[-\rho_R (|s|-\ell)_+] .
$$
对 $s\ge\ell$ 在 $\ell$ 和 $s$ 两端条件化用 Markov 性与半群衰减，其余用 Cauchy 即得。于是对于 $v\in L^2(\mathbb R)$，$\int v(t)U_tdt$ 是 $\mathcal Q$ 可测变量，二矩不超过 $C_{R,\beta,\epsilon}\|v\|_2^2$，其余定义均可先取紧支再用二范数逼近。与 $\int f\,dB$ 配对，对 $v$ 取上确界，用 Plancherel 和 (6)，得 (1)，可取 $c_{R,\beta,\Omega}=D/(2C_{R,\beta,\epsilon})$。

对单边支撑的 $f$，改成条件 $X_0,q_{[0,\infty)}$ 也有 (1)。因给定 $X_0$ 后，过去和未来独立，加入 $X_0$ 再删去过去不会降低投影二矩。因此对[隐藏初值传递](SMOOTHER_ZH.md)的 $A_\infty(z)$，若 $0<\Re z\le M,\ |\Im z|\le M$，取 $f(t)=\sqrt{2\Re z}\,e^{-zt}1_{t\ge0}$，至少一半 Fourier 能量在 $[-2M,2M]$，故
$$
 E\|A_\infty(z)\|^2\le1-c_{R,\beta,2M}/2 .
$$
这一严格缺口控制到实部任意接近零。取 $f=T^{-1/2}1_{[0,T]}$ 时，(1) 也直接给出双边完整记录对长窗常力得分的非零保留率。若只给出 $[0,T]$ 内零模记录，可把上面的测试取作 $(T-\ell)^{-1/2}\int_0^{T-\ell} U_tdt$。其配对由 $k_\epsilon$ 的可积性趋于 $\int k_\epsilon$，绝对值由 (6) 离零，二矩仍有同一固定盒上界。于是有限记录形式的长窗下极限也严格正。

**仍缺的步骤。** 选 $\epsilon$ 时用到了每个固定盒的衰减率，差分统计本身也可能有随盒长增长的方差。上述结论不允许把正下界直接带到热力学极限，更不意味着均值外场响应的符号或静态易感度已确定。
