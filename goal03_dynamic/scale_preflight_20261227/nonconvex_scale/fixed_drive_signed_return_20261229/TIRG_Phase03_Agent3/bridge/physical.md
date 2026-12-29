# 原五帧正倒差的静态奇响应公式

任意 A 或共同两模电影的正倒差可以写成一个单时刻静态配对。第一因子是完整场的驱动后验 $d$，第二因子是下文的 $\Xi$。构造 $\Xi$ 只需从同一个状态出发的两种**物理正向**传播和一个被动椭圆问题。无需逆向稳态分数、单场驱动饱和或小驱动展开。$\Xi$ 在零驱动消失，并有一个显式主动顶点因子。$d$ 可能接近饱和，不能直接识别为 $\mathfrak p$。

## 1　精确配对

在完整实正交有限维 Fourier 场上，$\rho_\pm$ 是两个真实稳态。取
$$
 L_\pm=L_0\pm F\cdot\nabla,\qquad L_0=\Delta-\nabla U\cdot\nabla,\quad
 \mu_0\propto e^{-U},\quad F=g_R P|\nabla_{\!x}\phi|^2 .
$$
$U$ 为原硬球下带质量的动能和正四次势。$P$ 是原截断，$\nabla_{\!x}$ 为空间导数，$\nabla$ 为场坐标导数。记 $m=(\rho_++\rho_-)/2,\ d=(\rho_+-\rho_-)/(2m)$，则
$$
 \langle L_0 q\rangle_m=-\langle d F\cdot\nabla q\rangle_m,\qquad
 \langle F\cdot\nabla q\rangle_m=-\langle d L_0 q\rangle_m . \tag{1}
$$
这两条来自实际平稳方程的和、差。$\mathscr R\phi(x)=-\phi(x+\pi e_1)$ 以工程角坐标表示，交换正负驱动，固定所有 A 模和两条共享边缘。$m$ 在此对合下不变，$d$ 为奇。

设测试为各帧读数函数的乘积 $O$，$f_j$ 表示已平均独立原仪器噪声的单帧函数。也可直接固定全部读数，把 $f_j$ 取为该帧条件高斯密度，此时下式给出完整带噪的联合方向密度差。允许 spatial.md 的部分精度。取 $t_j=jh,\ h=.004,\ 0\le j\le4$，$T=4h$。对 $t_i<t<t_{i+1}$ 定义
$$
 A_t=P^-_{t-t_i}(f_i P^-_h(f_{i-1}\cdots P^-_h f_0)),\qquad
 B_t=P^+_{t_{i+1}-t}(f_{i+1}P^+_h(\cdots f_4)).
$$
两者从切点向外，均为物理正向，左负右正。切点碰到曝光时，乘子从右转给左，$A_tB_t$ 逐场连续。令
$$
 C_t=A_tB_t,\quad W=\int_0^T(B_t\nabla A_t-A_t\nabla B_t)\,dt,\qquad
 V=C_0+C_T-\int_0^T L_0 C_t\,dt .
$$
对任意光滑多项式增长的试探标量 $\psi$（导数也具多项式增长），下标 $\mathrm{o}$ 为关于 $\mathscr R$ 取奇部，定义
$$
 \Xi_\psi=(V+F\cdot\nabla\psi)_{\mathrm{o}},\qquad
 \mathscr E_\psi=\operatorname{div}_{\mu_0} W-L_0\psi,\quad
 \operatorname{div}_{\mu_0}W=\operatorname{div}W-\nabla U\cdot W .
$$
有精确公式
$$
 \boxed{\Delta_O=E_{+,\rm fwd} O-E_{+,\rm rev} O
       =\langle d\,\Xi_\psi\rangle_m-\langle\mathscr E_\psi\rangle_m .} \tag{2}
$$
特别取 $L_0\psi=\operatorname{div}_{\mu_0} W$，余项逐点消失。用 $\mathcal G_{\mu_0}$ 表示 $L^2(\mu_0)$ 下到梯度闭包的正交投影，
$$
 \boxed{\Delta_O=\langle d,\Xi\rangle_m=E_{\rho_+}\Xi,\qquad
 \Xi=(V+F\cdot\mathcal G_{\mu_0}W)_{\mathrm{o}}.} \tag{3}
$$
也可只对 $W$ 的向量偶部 $(W(x)+\mathscr R W(\mathscr R x))/2$ 求解，标量余项的奇部在 $m$ 下积分为零。若 $O=S_b(0) S_c(nh)$，切到 $T=nh$，则 $\Delta_O$ 就是完整 $F(nh)$，无需另乘 2。取读数密度时，方向后验分子是 $\Delta_O/2$。

## 2　证明和试探误差

逐段微分有
$$
 \partial_t C_t=(L_- A_t)B_t-A_t L_+ B_t
 =\operatorname{div}_{\mu_0}(B_t\nabla A_t-A_t\nabla B_t)-F\cdot\nabla C_t .
$$
故 $C_0-C_T=-\operatorname{div}_{\mu_0}W+\int_0^T F\cdot\nabla C_t\,dt$。真实两端分别取 $\rho_+$ 和 $\rho_-$，因为对合固定 A，负驱动的倒放与正驱动的倒放在这些读数上同律。于是
$$
 \Delta_O=\langle C_0-C_T+d(C_0+C_T)\rangle_m .
$$
对时间积分用 (1) 第二式，对 $\operatorname{div}_{\mu_0}W=L_0\psi+\mathscr E_\psi$ 用第一式，得 (2)。没有把 $m$ 当成某一臂的稳态。若令投影为零而又遗漏 $\mathscr E_\psi$，一般会得出错误结果。

有限盒的解析细节如下。先取单帧光滑有界且导数有界的读数核或多项式。固定有限维时 $\int\phi^2\eta^2\ge c_R\|\phi\|^2\|\eta\|^2$，因为两个非零三角多项式的乘积不能恒零，并对两个单位球取紧致最小值。负四次势的导数控制所有线性增长的 Jacobian 项。故一阶流导数在有限时窗有界，更高阶用变分式和漂移多项式矩，得到所需空间导数至多多项式增长。常数依赖 $R$。

$L_0$ 的梯度 Poisson 解可以取多项式增长。$f=\operatorname{div}_{\mu_0}W$ 的被动均值为零。以 $e^{-U/2}$ 共轭，$-L_0$ 化为势 $|\nabla U|^2/4-\Delta U/2$ 的 Schrödinger 算子，势在无穷远至少按六次幂增长。二次型在大球外控制尾，在球内用紧嵌入，故常数零模外有正间隙，存在均值零弱解。对足够大的 $k$，$B=C(1+|x|^2)^k$ 在球外满足 $-L_0 B\ge |f|$，调大 $C$ 使球面 $B\ge|\psi|$。用 $(\pm\psi-B)_+$ 在球外作加权能量测试，得 $|\psi|\le B$。局部椭圆估计在半径 $(1+|x|)^{-3}$ 的球上缩放，给一、二阶导数多项式增长。因而 (1) 可通过紧支截断使用，投影解在真实 $m$ 下也合法。不要求被动态与主动态密度比有统一界。

任意多项式 $\psi$ 都给
$$
 |\Delta_O-E_{\rho_+}\Xi_\psi|\le \|\mathscr E_{\psi,\mathrm{even}}\|_{2,m}.
$$
更精确时直接算 $E_m\mathscr E_\psi$ 的有符号区间。因 $\operatorname{div}_{\mu_0} W=C_T-C_0+\int F\cdot\nabla C_t\,dt$，评估 Poisson 源无需二阶数值差分。$L_0 C_t$ 也可用两臂时间导数与 $2\nabla A_t\cdot\nabla B_t$ 改写。若采用近似传播，还须另付传播误差。完整 B 不被 $\mathscr R$ 固定，不能直接使用 (2) 的单臂解释。

## 3　固定驱动下因子从何而来

$F=g_R\beta$。令 $C_t^{\rm swap}$ 表示两个传播号互换，$C_t(\mathscr R x)=C_t^{\rm swap}(x)$。逐一替换消息链中的半群，有
$$
 P^+_\tau-P^-_\tau=2g_R\int_0^\tau P^-_{\tau-r}(\beta\cdot\nabla)P^+_r\,dr .\tag{4}
$$
因此 $V_{\rm o}$ 是每个受影响传播段插入一个主动顶点的有符号和，另一个项为 $g_R\beta\cdot(\mathcal G_{\mu_0}W)_{\rm even}$。这是实际驱动下的等式，所有传播保留完整的非线性。没有把 $g_R$ 单独计为有效小参数。$\Xi$ 不依赖实际未知的 $d$ 或反向物理核。与瞬时无散概率流公式相比，(3) 针对整片并额外保留了 $V$ 的有号传播。

若被动点的静态响应可微，$\rho_{\pm g}/\mu_0=1\pm g s_1+O(g^2)$，则 $\Delta_O$ 的二次系数为 $\langle s_1,\partial_g\Xi|_0\rangle_{\mu_0}$，第二个静态响应不出现。此句只作固定盒系数核对，(2)–(4) 不使用展开。若纯被动无散扰动保持两臂同一稳态，$d=0$，整片差为零。若 $F$ 纯梯度，各自可逆，(3) 要求 $\Xi$ 对 $d$ 的积分为零，无须逐场为零。

## 4　接回真实 B、全部混合块和隐藏残差

取任一原 B 单帧 $Y$ 由 $x\sim m$ 加独立原噪声产生，$u=E[d|Y]$，$\|u\|_2\le p$。时间平稳和四臂定义保证这一点。这是分析同一静态配对，不将该读数并入 A。对任意真实配对的 $\Xi$，有
$$
 \Delta_O=E[u\,E[\Xi|Y]]+E\operatorname{Cov}(d,\Xi|Y).
$$
更实际的是任选 B 读数试探 $q(Y)$，$q^\sharp(x)=E[q(Y)|x]$。有
$$
 |\Delta_O|\le p\|q\|_2+|\langle d,\Xi_\psi-q^\sharp\rangle_m|
                              +|E_m\mathscr E_\psi| .\tag{5}
$$
若 $\|q\|_2\le CJ$，第一项已达到 $CpJ$。第二项只须控制指定的有号配对。对整台 A 的统一上端须取所有单位二范电影测试的上确界。

接回 spatial.md，在部分精度 $s,t$ 下用 $f_j$ 为逐帧原读数密度，取 $m_y$ 为相应实际正倒混合密度。则
$$
 w(y)=\frac{\langle d,\Xi_y\rangle_m}{2m_y},\qquad
 \sqrt s\,u=\nabla_{y_x} w,\quad\sqrt t\,v=\nabla_{y_z}w,\quad
 \sqrt{st}\,T=\nabla_{y_x}\nabla_{y_z}^{\top}w,\quad
 \sqrt{st}\,S=\nabla_{y_x}\nabla_{y_z}^{\top}\log m_y .
$$
这里使用单位高斯噪声形式的部分读数，$u,v$ 指 spatial.md 的两个预测梯度。最后一式来自两块独立噪声，混合导数无高斯对角常数。分母 $m_y$ 只需正负放映的物理正向计算。导数按商法则实行，分子读数导数可直接替换相应单帧高斯因子并重新用 (3)。对于只取部分时刻的测试，未用帧乘以 1，反序指相同五帧的反放。

结论未给出 (5) 两个余项的临界幂。即便整片 $H_A$ 与 $p^2H_B$ 保幂，来源分辨还须排除同阶竞争项。
