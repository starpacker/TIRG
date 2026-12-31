# R160 的延伸，单个低频的振幅可以任意依赖真实微观态

[主线 R160](https://github.com/starpacker/TIRG/blob/be594f1c3f3cc8ab381c707b209c2eda882686fb/final_20261231/ROUND_160_TRUE_DEEP_DETERMINISTIC_SCHUR/REPORT.md)证明了状态无关的低频输入得到真实高频回传后仍有严格回复。本篇证明在原 M1 全窗 $0\le\beta\le.234$、充分大盒、同一真实稳态中，一个低 Fourier 方向上的**振幅允许是任意全场函数**，高频响应也保留全部状态依赖，此时投影演化在二范数中仍一致指数衰减。证明不要求给微观态依赖的振幅套用无权稳态矩。关键是先求逐场二阶矩阵的较小特征值，再用原场热噪声沿真实时间积累其符号。

## 1. 精确结论

采用 $G=I-.24K$，空间范数 $\|\cdot\|_G$，$\mathcal L$ 为原标量生成元，$\mathcal A=\mathcal L+J(X)^*$，$J=Db$。高频 $H$ 取 $.93\le|p|\le1$，$L=H^\perp$。原物理尖球不变。$e_\xi$ 表示规范复 Fourier 平面波，$|\xi|\le.1$，零模允许。$\Pi$ 是到 $\mathbb C e_\xi\oplus H$ 的空间投影。则有体积、质量、波数一致的 $C,\gamma>0$ 使
$$
 \boxed{\quad \|\exp(t\Pi\mathcal A\Pi)\Pi\|_{L^2(\mu;G)\to L^2(\mu;G)}
                 \le C e^{-\gamma t}.\quad}                           \tag{1}
$$
故这一扇区的真实 resolvent 在整个闭右半平面一致有界。这里空间投影只作用于向量值，状态生成元仍在全场上作用。复平面波只是一个复方向，不能把两个可独立选择振幅的实正余弦方向一并算进去。

对于**未投影**的真实半群，$U_t=\partial P_t f$，定义
$$
 d(u)=\min_{|\xi|\le.1}\|(P_L-P_{\xi})u\|_G ,
$$
$P_\xi$ 为单个复模的投影。可逐场逐时选择最佳频率。有
$$
 \boxed{\quad V\operatorname{Var}_\mu f\le
 C\left(E_\mu\|\partial f\|_G^2+\int_0^\infty E_\mu d(U_t)^2\,dt\right).\quad}      \tag{2}
$$
由梯度能量恒等式，右方积分自身也不超过 $V\operatorname{Var}_\mu f/2$。取 $f=q$，若 $\chi_q$ 发散，灵敏度能量必有固定正比例出现在 $0<|p|<.93$ 内。该结论已容许零模灵敏度随整个真实场任意变化，未假定只依赖 $q$。它没有排除这一大片非零低频彼此协同。

## 2. 逐场两块配方

置 $Z=\int X^2,\ Q=\int X^4,\ g=\int|\nabla X|^2$，
$$
 x^2=(Q-Z^2)/36,\quad y=2a\sqrt g,\quad u_*=4a^2(.1)^2g,\qquad
 C_X^2=\frac2{.76}(x^2+u_*)+
       \frac2{1-.24(.1)^2}\big[(x+y)^2+u_*\big],
$$
其中 $x\ge0$。定义
$$
 d_0=Z/6-\beta,\qquad \lambda=6.57(.93)^2-\beta,
 \qquad W(X)=\max\{-\beta,\ (d_0+\lambda-
               \sqrt{(d_0-\lambda)^2+C_X^2})/2\}.
$$
有 $-\beta\le W\le6.57$，且对每个复向量 $v$
$$
 -\operatorname{Re}\langle G v,J^* v\rangle
 \ge W(X)\|v\|_G^2-6.57\, d(v)^2 .                                  \tag{3}
$$
固定候选频率，将 $v=l+b$，$l=P_\xi v$，$b\perp e_\xi$。$l$ 对角商恰为 $9|\xi|^2+d_0$，因平面波模长恒为 1，梯度乘积主动项的空间均值为零。对 $b$ 用 [R153 完整配方](https://github.com/starpacker/TIRG/blob/9a5fe32218ff07c0ac9603591d84b199d1927b95/final_20261231/ROUND_153_SIGN_CONTROLLED_LOW_SCHUR/REPORT.md)，得 $\lambda\|b\|_G^2-6.57(.93)^2\|P_L b\|_G^2$ 的下界。

交叉项绝对值不超过 $C_X\|l\|_G\|b\|_G$。直接核验如下。$J e_\xi$ 去掉本模后是
$[-(X^2-Z)/6+2ai\xi\cdot\nabla X]e_\xi$ 的投影。$J^*e_\xi$ 则为
$[-(X^2-Z)/6+2aKX-2ai\xi\cdot\nabla X]e_\xi$ 的投影。实虚项分别求平方，$K$ 带限给 $\|KX\|^2\le g$。$J G l$ 在对偶度量的代价至多 $\sqrt{(x^2+u_*)/.76}\,\|l\|_G$，$GJ^* l$ 的相应代价至多 $\sqrt{((x+y)^2+u_*)/(1-.24(.1)^2)}\,\|l\|_G$。两项求和再平方得到上包。二阶矩阵对角为 $d_0,\lambda$，非对角为 $-C_X/2$。取其较小特征值，并用 R153 对全向量的下界 $-\beta$，最后对每个 $v$ 取最优候选，即得 (3)。

## 3. 真实热浴使这个随机标量在长窗为正

对充分大 $R,T$，从任意完整初态出发，
$$
           \Pr_x\left\{\fint_0^T W(X_t)dt\le.003\right\}\le e^{-c VT}.       \tag{4}
$$
否则有 $R,T\to\infty$ 的违例，条件化熵为 $o(VT)$。照[真实占有证明第 1 节](OCCUPATION_ZH.md)去掉占比趋零的时段，因 $W$ 有界不影响结论。括号表示在保留段上按时间和条件路径平均后取子列极限。写
$$
 z=\langle Z\rangle,\quad r=z-6\beta,\quad t_0=r-1.04\in[0,11],\qquad
 \bar Q=\langle Q\rangle .
$$
由同一证明，$\bar Q-z^2\le12.5+3.5 t_0,\ \langle g\rangle\le.5$。令 $D_0=r/6$，$v_Z=\langle(Z-z)^2\rangle/36$。用平方根凹性，
$$
 \langle W\rangle\ge
 \frac{D_0+\lambda-\sqrt{(D_0-\lambda)^2+v_Z+\langle C_X^2\rangle}}2 .
$$
关键是 $v_Z+\langle x^2\rangle=(\bar Q-z^2)/36$，不需要知道空间平均平方本身是否自平均。即便放宽成分别使用上界，令 $b=(12.5+3.5t_0)/36$，Cauchy 仍给
$$
 v_Z+\langle C_X^2\rangle
 \le b+\frac{2(b+.001944)}{.76}
      +\frac{2[(\sqrt b+.442)^2+.001944]}{1-.24(.1)^2}
 <4(D_0-.003)(\lambda-.003).
$$
最后一步由[有理核验](check_adaptive.py)给出。于是 $\langle W\rangle>.003$，矛盾。这里没有对选择后的 $v$ 与场作独立假设。

## 4. 由符号返回真实演化

令 $K_t^W$ 是原场权 $\exp(-\int_0^t W(X_s)ds)$ 的 Feynman–Kac 半群。由 (4)，固定充分大的 $T$，再取充分大的盒，
$$
 \sup_x E_x e^{-2\int_0^T W}\le e^{-.006 T}+e^{.468 T-cVT}<1/2 .
$$
时间分段、Cauchy 和 $\mu$ 不变性得
$\|K_t^W\|_{2\to2}\le C e^{-\gamma t}$。沿真实场作压缩矩阵传播，$\Pi$ 与 $G$ 交换，在值域内 $d=0$，故 (3) 给出以 $K_t^W$ 为上包的向量半群，从而得 (1)。矩阵可按反向有序乘积定义，每段用 (3) 的范数界，有限维连续系数下再取分段极限。

对全梯度有 $(\partial_t-\mathcal L)U=J^* U$。由范数凸性及 (3)，令 $r_t=\|U_t\|_G$，则
$$
             (\partial_t-\mathcal L)r_t\le-Wr_t+6.57\,d(U_t).
$$
可先取 $\sqrt{r_t^2+\epsilon^2}$，只多 $O(\epsilon)$，用 $d(U)\le\|U\|_G$。由有界 $W$ 和有限时真实流导数界，可在固定盒上按停止、Duhamel 和去正则化得到
$$
 \|r_t\|_{L^2(\mu)}\le C e^{-\gamma t}\|r_0\|_{L^2(\mu)}
   +6.57 C\int_0^t e^{-\gamma(t-s)}\|d(U_s)\|_{L^2(\mu)}ds .
$$
时间二范数 Young 与 $V\operatorname{Var}f=2\int_0^\infty E_\mu\|U_t\|^2dt$ 得 (2)。先取光滑有界导数观测即可覆盖所有线性读出，固定盒的能量恒等式允许再作梯度范数逼近。
