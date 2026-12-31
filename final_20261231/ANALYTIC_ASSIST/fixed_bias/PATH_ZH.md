# 一条真实噪声路径上的选择性门槛与易感度必要事件

原 M1、$a=.18\sqrt3$、$\beta=-\tau\in[0,.234]$、零外场与原尖球。用 [角度证书](ANGLES_ZH.md) 的 $G=I-.065K\ge gI,\ g=.935,\ c=37/300$ 与 $H=G^{-1}$。$J_{t,r}$ 是同一真实轨道上的切向流。本文所有空间和时间平均用原始均匀测度。以下常数与体积和质量一致，不给出最小盒长和等待时间的数值。

**定理。** 对充分大的 $R,T$ 和每个给定初态 x，存在同一个概率至少 $1-e^{-c_* VT}$ 的事件。在此事件上，任意非零的前向初向量或反向末向量（允许看完路径后选取），取相应的
$$
 w_t=H J_{t,0}v\quad\text{或}\quad w_t=J_{T,t}^{\,*}v,\qquad
 p_t=|w_t|^2/\|w_t\|^2 .
$$
在前向取增益 $L_v=\|J_{T,0}v\|_H/\|v\|_H$，在反向取 $L_v=\|J_{T,0}^{\,*}v\|_G/\|v\|_G$。若 $L_v\ge e^{-.001 T}$，则必须**同时**有
$$
 \fint_0^T {\rm TV}(p_t,1)dt>.035,\qquad
 \fint_0^T \int(\sqrt{p_t}-1)^2dt>.006,\qquad
 \fint_0^T\left(1-\sup_\xi
 \frac{|\langle e_\xi,w_t\rangle|^2}{\|w_t\|^2}\right)dt>.003 .       \tag{1}
$$
$e_\xi$ 为单位复指数。下述必要事件还能直接在初态的**真实时间积分灵敏度测度**下检验，不要求 Lyapunov 指数与涨落等价。

## 1. 体积乘时间速度的路径界

对 [零场均值](BIAS_ZH.md) 与两个角度代价的空间平均，分别取
$$
 F=q,\quad Y_9,\quad Y_\lambda\ (\lambda=16\text{ 或 }24),\qquad
 b_F=.04,\quad\beta/c+.35,\quad\beta/c+.0072\lambda .
$$
这里 q 为原零模，$\lambda$ 按质量段选取。前述有限组严格有理证书保证存在共同 $L<\infty,\delta>0$，使所有充分大盒、任意初态
$\bar F_L=L^{-1}\int_0^L P_t F\,dt\ge b_F+2\delta$。对 q 的严格余量可由取违反序列趋于 .04、在极限用原相同的严格矛盾得到。取
$$
 \Theta=L^{-1}\int_0^L(L-t)P_tF\,dt,\qquad
 L_{\rm gen}\Theta=\bar F_L-F.
$$
$L_{\rm gen}$ 为原生成元。$\|\Theta\|_\infty+\|\partial\Theta\|_\infty\le C_L$。q 虽无界，但 $E_x|q(X_t)|\le C(1+t^{-1/2})$ 在零时可积。导数由共同切向上界和三个 F 的全局 Lipschitz 性控制。截断折点可先作一致平滑逼近，保留余量。沿真实路径用 Itô 得
$$
 \int_0^T F(X_t)dt\ge (b_F+2\delta)T-2C_L+M_T,\quad
 [M]_T\le 2 C_L^2 T/V .
$$
故任意起点、充分长 T 有
$$
 \Pr_x\{\fint_0^T F(X_t)dt<b_F\}\le e^{-c_* VT}.               \tag{2}
$$
有限项并集后可缩小 $c_*$。结论包含 $\Pr_x(\fint q<.04)$ 的指数上界，且在 $\beta=.15625$ 可用 .47。它同时给出路径相对熵代价。任何同初态的路径律 $\mathbb Q$ 都满足
$$
 E_{\mathbb Q}\fint_0^T F(X_t)dt
 \ge b_F+2\delta-2C_L/T-2C_L\sqrt{{\rm KL}(\mathbb Q\Vert\mathbb P_x)/(VT)} .
$$
这是将鞅指数界放进熵变分公式后优化正参数的结果。没有把原驱动移到新的校准点。

## 2. 对整张 Jacobian 统一成立

对每个轨道，切向矩阵在有限时可逆。对上述两种 w 求对数增益，前向对 $J_{t,0}v$ 的 H 范数微分，反向对 $w_t$ 的 G 范数微分后从 T 积到 0，均得
$$
 \log L_v=\int_0^T
 \frac{\Re\langle w_t,Db(X_t)G w_t\rangle}{\|w_t\|_G^2}dt .
$$
[共同度量配方](../response/RESPONSE_ZH.md) 和 $\int X^2 p_t\ge Y_\lambda-\lambda A_\lambda(p_t)$ 给被积项上界
$$
 \beta-cY_\lambda+\frac{c\lambda}{g}A_\lambda(p_t) .
$$
确实 $\|w\|^2-\|w\|_G^2=.065\|\nabla w\|^2$，$Y_\lambda\ge-.29$，且 $(9-6a^2/.065)g>c\cdot.065\cdot .29$。由 (2)，如果增益达到门槛，则
$$
 \fint A_\lambda\ge(g/\lambda)(\sigma_\lambda-.001/c).
$$
对 9、16、24 分别代入 $\sigma_9=.35,\ \sigma_\lambda=.0072\lambda$ 得 (1)，最后一项同角度证书。这里时间平均没有指数权，也没有按向量振幅加权。事件由轨道本身决定，与方向个数无关。

## 3. 真实灵敏度必须经常看到这种路径

在每条路径选择反向最大增益的一个可测单位末向量（重根时可按谱投影后选第一个非零坐标并归一化）。设 $p_T(x)$ 是从 x 出发该向量满足 (1) 全部三项的概率。若存在某个固定 $T$ 充分大，使大盒一致满足
$$
 \sup_x p_T(x)\le b_T:=\tfrac14(1-e^{-.002T})e^{-2\beta T},
$$
则真实 $L^2(\mu;G)$ 向量半群在 T 后有体积一致净收缩，特别所有 $E\|\partial f\|^2=O(1)$ 的观测都有体积一致的 $\chi_f$ 上界。更强地，若 $\chi_f\to\infty$，令
$$
 u_s=\partial P_s f,\quad S(x)=\int_0^\infty \|u_s(x)\|_G^2ds,\qquad
 \nu_f(dx)=S(x)\mu(dx)/(E_\mu S).
$$
则每个充分大的固定 T 都必须满足
$$
 \liminf \nu_f\{x:p_T(x)>b_T\}\ge\tfrac12(1-e^{-.002T}).        \tag{3}
$$

证明。由一般上界 $\|J^*\|_G\le e^{\beta T}$，在 $p_T(x)\le b_T$ 上，
$$
 E_x\|J_{T,0}^*\|_G^2\le e^{-.002T}+e^{2\beta T}(b_T+e^{-c_*VT})
 \le \rho_T=(1+e^{-.002T})/2<1
$$
对充分大盒成立。由条件 Cauchy，
$\|S_T^{\rm vec}v(x)\|_G^2\le\rho_T P_T(\|v\|_G^2)(x)$，其中 $S_T^{\rm vec}$ 是真实向量半群。若对全部 x 成立，稳态积分即可迭代缩小，余下有限时用共同度量粗界。一般地，取 $v=u_s$ 再对 s 积分，得到在该好集合上
$$
 S(x)\le \int_0^T\|u_s(x)\|_G^2ds+\rho_T P_T S(x).
$$
对好集合积分，首项至多为 $C_T E\|\partial f\|^2$，第二项至多 $\rho_T E S$。由 $E S\ge g\chi_f/2$ 得 (3)。

因此只依靠非典型的整体低均方或低均值历史，无法让易感度发散。剩余的关键是实际最大增益方向对空间势的动态选择。式 (3) 涉及 $\nu_f$，并不保证相应集合有相同的未倾斜稳态概率。这里没有认定该事件在原过程上已被排除。
