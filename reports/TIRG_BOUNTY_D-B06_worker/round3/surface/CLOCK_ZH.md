# D-B06　从真实五帧的方向信号反推必要弛豫时间

对原三维 M1、任意有界质量序列、零外场固定驱动，若冻结帧距下方向信号有有限幂下端，则全状态的预测弛豫时间至少是 $R^2/\log R$ 阶。这个条件比仅有 $\xi/L$ 匹配所得的下界强得多。它来自原五帧的结构，对非可逆动力学成立，甚至无需假定读出噪声有下界。它仍然只是一条必要条件。

## 1　定理

取 MATCHED_ZH 的 $P_t,\mu,\mathcal T_R,\psi$，时间 $s=9t_{\rm phys}$。令 $d=.004R^2$，$r_d=\|P_d\|_{L^2_0(\mu)\to L^2_0(\mu)}$。固定一台相机，$\mathcal V$ 为原三条复模在单帧给出的六个实正交坐标的映射，取 $\psi$ 单位。定义较弱的单帧预测范
$$
 \rho_d=\sup_{f:\ {\rm Var}(f(\mathcal V\psi))=1}
 \|P_d(f\circ\mathcal V-\mu(f\circ\mathcal V))\|_2\le r_d .
$$
这里允许初时刻用全场，只在未来读无噪单帧。写 $H_C$ 为已知正符号的两方向后验二矩。对 $d\ge1$，
$$
 \boxed{\quad J_\times^2\le H_C
 \le C V^{3/8}\rho_d^{1/4}
 \le C R^{9/8}\,2^{-\lfloor d/T\rfloor/4}.\quad} \tag{1}
$$
$T$ 为任意使半群范不超过 $1/2$ 的时间。对 B，$J_\times$ 按 EXCLUSIVE_ZH 的四臂定义。若实际发现 $H_C\ge R^{-M}$，有
$$
 \rho_d\ge c R^{-4M-9/2},\qquad
 \mathcal T_R\ge\frac{.004\,R^2}{(4M+9/2)\log_2 R+C'} .
 \tag{2}
$$
若下界以 $\xi$ 的幂给出，$\xi/L$ 有上下正界时只需换常数。由 MATCHED 的 (3) 反向关系，$C_P\ge\mathcal T_R/\log 2$。式 (2) 不声称这个慢方向正是首壳线性模。

## 2　先把单帧的条件律对平移作平滑估计

记 $Z_t=\mathcal V\psi_t$，$\nu_x={\cal L}(Z_d\mid\psi_0=x)$，$\nu$ 为稳态边缘。对 $h\in\mathbb R^6$，将最后一个单位时间内的原路径在时刻 $l\in[0,1]$ 平移 $l\mathcal V^*h$。新路径以旧布朗为输入，加的漂移是
$$
 v_l=\mathcal V^*h+b(\psi_l)-b(\psi_l+l\mathcal V^*h),
$$
这里省略了时间原点 $d-1$。$w=\mathcal V^*h$ 满足 $\|w\|_\infty+\|Dw\|_\infty+\|D^2w\|_\infty\le C|h|$。由三次漂移展开、二范正交投影和 $E\int\psi^4\le C$，
$$
 E\int_0^1\|v_l\|^2dl\le C(|h|^2+|h|^6).
$$
对初值与路径的联合律作 Girsanov，上界为 $V/4$ 乘该能量。若只知有限能量，先在累计能量到 $n$ 时停掉附加控制，再用原漂移继续。每个停时问题指数可积，受控解与显式平移路径在停时前相同，停时概率趋零，熵下半连续给同样上界。保留初值和末端六坐标后取 Pinsker，得到
$$
 E_{x\sim\mu}\,{\rm TV}(\nu_x(\cdot-h),\nu_x)
 \le C\sqrt V(|h|+|h|^3).
$$
对 $\nu$ 同样成立。令无量纲平滑尺度 $0<\varepsilon\le1$，对独立 $h\sim N(0,\varepsilon^2 I_6)$ 平均，两边的平滑费用合计至多 $C\sqrt V\varepsilon$。此噪声将在估计中消去，不改变实际读出。

## 3　从可预测性到总变差

记 $\phi_\varepsilon$ 为上述高斯核，$f_y(z)=\phi_\varepsilon(y-z)$。平滑后的两种密度差是 $P_d(f_y\circ\mathcal V)(x)-\nu f_y$。对 $x$ 先取二范再对 $y$ 积分，有
$$
 E_x{\rm TV}(\nu_x*\phi_\varepsilon,\nu*\phi_\varepsilon)
 \le\tfrac12\rho_d\int_{\mathbb R^6}(\nu f_y^2)^{1/2}dy
 \le C \rho_d \varepsilon^{-3}.
$$
最后一步在积分中用权 $(1+|y|^2)^4$ 作 Cauchy，逆权在六维可积。高斯平方积分为常数乘 $\varepsilon^{-6}$，权由 $E|Z|^8\le C$ 支付。径向稳态矩这一点也可直接得到。令 $z=\|\psi\|^2$，有 $Lz\le C-cz^2$，噪声二次变差率 $8z/V$，故对整数幂作稳态测试可归纳得到一切固定矩。

取 $\varepsilon=(\rho_d/\sqrt V)^{1/4}$，零时用极限。以上得到
$$
 E_x{\rm TV}(\nu_x,\nu)\le C V^{3/8}\rho_d^{1/4}.
$$
五帧顺次与独立稳态帧比较，每一步给定已知电影历史的预测是给定上帧全状态预测的混合。由稳态和 TV 凸性，总费用不超过上述界的四倍。反放与同一个独立参考比较。加任何相同的原逐帧读出只缩小距离。等先验下，方向后验二矩至多其绝对一矩，恰为正反 TV 的是后者。故得 (1)，再用半群性得 (2)。

**直接涉及 KL 的版本。** 若在 $\psi$ 单位下实际读出噪声最小特征值 $\lambda_R\ge c R^{-m}$，对无噪正反片取最大耦合。与 FILM_ZH 末段相同，
$$
 I_C\le C R^{m+9/16}\rho_d^{1/8}.
$$
故只要真五帧方向 KL 有有限幂下端，也推出 $\mathcal T_R\gtrsim R^2/\log R$。被动总体 RMS 规则下可取 $m=3$，由 MATCHED 第 4 节的小时间下界对每条固定可见波照用即可，此时 $E\|J^*e_j\|^2$ 仍由四阶矩控制。冻结的有限样本标定表另行核对。该式不对启动协议、未定的读出校准或积分器误差提供证书。

## 4　加强版，直接给出真实方向二矩的平方界

若只求全状态时间，甚至可省去平滑参数。以下证明
$$
 \boxed{\quad H_C\le C V^3 r_{d-1}^2,\qquad
 H_C\ge R^{-M}\ \Longrightarrow\
 \mathcal T_R\ge\frac{2(.004R^2-1)}{(M+9)\log_2 R+C'}.\quad} \tag{3}
$$
这里的 $J_\times$ 只用于 B，A 仅使用 $H_A$。不要求真实读出噪声有下界。这里用了 $r_{d-1}$ 而非 $\rho_d$，因而 (1) 中保留观测投影的部分仍另有用处。

**最后单位时间的单帧密度。** 设 $q_x(y)$ 为从任意全状态 $x$ 出发一单位时间后 $\mathcal V\psi$ 的六维密度。对任何固定 $N$ 有
$$
 \sup_x q_x(y)\le C_N V^3(1+|y|^2)^{-N}. \tag{4}
$$
先对 $z=\|\psi\|^2$ 用 $L z\le C-c\int\psi^4$ 与径向括号。对每个整数 $k\ge1$，
$\partial_t E_x z_t^k\le C_k-c_k(E_x z_t^k)^{1+1/k}$，所以 $t\ge1/2$ 时各阶矩与初值无关。再用径向方程积分和鞅矩不等式，有
$$
 \sup_x E_x\left(\int_{1/2}^1\int\psi_s^4\,ds\right)^k\le C_k .
$$
该积分由常数、$z_{1/2}$ 和径向鞅增量的绝对值控制，括号用已证各阶矩。此处不需要逐时的空间八阶矩。

对任一可见实方向 $e$，令 $w_s=(2s-1)_+\mathcal V^*e$，$u_s=\dot w_s-b'(\psi_s)w_s$。由第 2 节同样的估计，
$$
 \int_0^1\|u_s\|^2ds\le C(1+\int_{1/2}^1\int\psi_s^4\,ds).
$$
从而对光滑紧支撑 $f$ 有
$$
 E_x\partial_e f(Z_1)=E_x[f(Z_1) M_e],\qquad
 M_e=\sqrt{V/2}\int_0^1 u_s\cdot dW_s,\qquad
 [M_e]_{p,x}\le C_p\sqrt V .
$$
直接证明是对噪声取导，适应方向 $\sqrt{V/2}\,u_s$ 与噪声导数作内积产生切线方程解 $w_s$，末端投影正是 $e$。再用适应简单过程的高斯分部积分和二范逼近即可。导数存在性由 MATCHED 式 (2) 的切线界和局部化给出。此法只做一次变分。

于是密度得分为 $-E_x[M_e|Z_1=y]$。密度存在可由有限维加性非退化噪声在漂移截断后对布朗运动的绝对连续性，再令停止半径趋无穷得到。令 $g(y)=(1+|y|^2)^N q_x(y)$，取 $p=8>6$。用条件 Jensen、上面的 $2p$ 阶鞅界及 $Z_1$ 各阶矩，得
$$
 \|g^{1/p}\|_p\le C_N,\qquad
 \|\nabla g^{1/p}\|_p^p
 \le p^{-p}\int g\,|\nabla\log g|^p\le C_N V^{p/2}.
$$
弱导数版本可把 $g^{1/p}$ 先换成 $(g+\eta)^{1/p}-\eta^{1/p}$，再送 $\eta$ 到零。对半径 $\ell=V^{-1/2}$ 的六维球，缩放的 Sobolev 嵌入给
$$
 \|g^{1/p}\|_\infty\le C(\ell^{-6/p}\|g^{1/p}\|_p+
 \ell^{1-6/p}\|\nabla g^{1/p}\|_p)\le C_N V^{3/p}.
$$
得到 (4)。可用密度的连续版本，或仅用 $\mu$ 几乎处处界。

**五帧的熵界。** 写 $q(y)=\mu q_\cdot(y)$，$p_x(y)=P_{d-1}q_\cdot(y)(x)$。式 (4) 给
$$
 E_\mu\int (p_x-q)^2/q
 \le r_{d-1}^2\int\frac{\mu q_\cdot(y)^2}{q(y)}dy
 \le C V^3 r_{d-1}^2 ,
$$
取 $N>3$。分母零处按零处理。上式控制单步预测与独立帧的平均 KL，给定电影过去再取混合只会变小。链式法则给五帧正放与独立乘积参考的 KL 至多右式四倍，反放同理。用 $H_C\le 2\,{\rm JS}$ 即得 (3)。也可用 $\tfrac12\int(p-q)^2/(p+q)\le\int(\sqrt p-\sqrt q)^2$，再经共同参考用 Hellinger 三角不等式。真实读出是后处理。

**强于平均半群范的实际投影条件。** 令 $P_d^{\mathcal V}$ 把末帧 $\nu$ 的中心函数送到由初时刻全状态作的最优预测。上式左端正是其 Hilbert–Schmidt 范平方。因此 $H_C\le8\|P_d^{\mathcal V}\|_{\rm HS}^2$。这保留对原相机模态的选择。若要将此必要条件变成充分条件，还需剔除可逆而可预测的部分。
