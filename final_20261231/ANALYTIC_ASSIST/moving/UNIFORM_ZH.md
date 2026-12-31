# 原三维 M1 在一段固定质量窗的体积一致对数 Sobolev 界

存在 **与体积无关的** $\beta_*>0,\ C_*<\infty$，使对所有充分大 $R$ 和 $0\le\beta=-\tau\le\beta_*$，原零外场、固定主动驱动、尖球投影的真稳态 $\mu$ 满足
$$
 {\rm Ent}_\mu(g)\le C_* D\int |\partial\log g|^2g\,d\mu .                 \tag{1}
$$
这里 $g$ 为概率密度，$\partial$ 为场坐标导数。因而所有归一 Fourier 模（包括围绕真均值的零模）有 $V\,{\rm Var}_\mu X_i\le 2 C_*$，全部中心化 $L^2$ 观测量在原动力学下有体积一致的指数弛豫。这使此前的[收缩窗](../fixed_local/POLYLOG_ZH.md)从随 $V$ 缩至零变为固定宽度。本文不给出足以覆盖 $.15625$ 或 $.234$ 的常数。也不以易感度有界单独推断任意定义的二阶矩长度有界，尤其保留尖球边界时。

证明用到的[时空选点估计](MASK_ZH.md)另列。核心做法是在接近最坏的熵密度下，使随机选择的位置携带有限信息，再把原噪声的独立变差与每个位置能获得的热噪声比较。大控制由原三次漂移的四次耗散吸收。所有过程均在有限盒内，未用平衡分布、详细平衡、额外物理积分或确认集。

## 1. 两种归一和真实耗散

用 $dy$ 表示边长 $2\pi R$ 环面的概率 Haar 测度，$d\lambda=V\,dy$，$V=R^3,\ D=1/V$。无下标的空间内积与范数按 $dy$。$K=-\Delta$，$P$ 为物理波数 $\le1$ 的球投影，在其实正交坐标中
$$
 dX=b(X)\,dt+\sqrt{2D}\,dW,\qquad
 b(X)=(-9K+\beta)X-PX^3/18+aP|\nabla X|^2,\qquad a=.18\sqrt3.
$$
取 $G=I-.065K,\ M=G^{-1}$，下文 $k>0,\ K_0,K_1,\ldots$ 是与体积无关的常数，可逐行改变。$P_t$ 为原标量半群。由[共同度量配方](../response/RESPONSE_ZH.md)式 (1) 的漂移部分，
$$
 \langle Gv,Db(X)^Tv\rangle
 \le\beta\|v\|_G^2-k(\|Xv\|^2+\|\nabla v\|^2).
$$
沿 $Z+\theta d$，$d=Y-Z$ 积分并取 $v=Md$，利用 $\int_0^1(Z+\theta d)^2d\theta\ge d^2/12$，得到
$$
 \langle Md,b(Y)-b(Z)\rangle
 \le \beta \|d\|_M^2-k\|d\|_4^4 .                                      \tag{2}
$$
这里 $\|d Md\|_2\ge(1-3\cdot.065)\|Md\|_4^2$ 和 $\|d\|_4\le(1+3\cdot.065)\|Md\|_4$ 用 $\|Kf\|_4\le3\|f\|_4$，见[四次费用](../fixed_local/POLYLOG_ZH.md)第 2 节。另有 $E_\mu X(y)^4\le K_0$，由空间平移和[四阶矩界](../fixed_bias/BIAS_ZH.md)第 1 节。所有估计均在 $0\le\beta\le .234$ 内。

## 2. 反证序列和熵速度

记 (1) 的最优常数为 $C=C(R,\beta)$。先证明不存在
$$
 R\to\infty,\qquad C\to\infty,\qquad \beta C\le 1/4.                    \tag{3}
$$
固定盒的有限性和由这里推出固定窗见第 5 节。选严格正、有上下界的光滑概率密度 $g$，在大球外为常数，使 $H={\rm Ent}_\mu g>0$ 且 $D E_\mu g|\partial\log g|^2\le 2H/C$。这类函数足以试探最优值，由平方根的有界截断、加小正数、空间截断和平滑即可。$H$ 可以随序列趋零或无界，下面误差都相对 $H$。

置 $F_t=P_tg,\ \nu_t=F_t\mu,\ H_t={\rm Ent}_\mu F_t,\ v_t=D\partial\log F_t$。用 $\|\cdot\|_\lambda^2=V\|\cdot\|^2$，令
$$
 J_t=E_{\nu_t}\|v_t\|_\lambda^2,\qquad
 B_t=E_{\nu_t}\int (|X v_t|^2+|\nabla v_t|^2+D|\partial v_t|^2)\,d\lambda .
$$
原不变性给 $H_t'=-J_t$，故 $H_t\le e^{-t/C}H$。对于任意固定 $A\ge1$ 和 $T=AC$，
$$
 \sup_{0\le t\le T}J_t\le K_A H/C,\qquad
 \int_0^T J_t\,dt\le H,\qquad
 \int_0^T B_t\,dt\le K_A H/C.                                           \tag{4}
$$
证明时将平稳正向路径按 $g(X_T)$ 倾斜，时刻 $r$ 的边缘是 $\nu_{T-r}$，漂移为 $b+2v_{T-r}$。沿此过程的 $U_r=v_{T-r}(X_r)$ 满足
$$
 dU_r=-Db(X_r)^T U_r\,dr+\sqrt{2D}\,\partial v_{T-r}(X_r)\,dW_r' .       \tag{5}
$$
这是对 $\log F$ 方程求导后抵消控制平流项。于是 $J_{G,t}=V E_{\nu_t}\|v_t\|_G^2$ 满足 $J_{G,t}'\le2\beta J_{G,t}-k B_t$，给出 (4)。有界正密度可逐盒局部化做以上计算。共同度量给有界一阶流导数，二阶流导数由变分公式和多项式矩控制，故可去掉停时。

[时空选点估计](MASK_ZH.md)证明沿 (3)，对每个固定 $A$，
$$
 \int_0^T E_{\nu_t}\int |v_t|^2\,{\bf1}_{|v_t|\le 1/C}\,d\lambda\,dt=o(H). \tag{6}
$$

## 3. 大速度不能搬运足够的概率质量

用 $\mathcal W^2$ 表示代价 $V\|Y-Z\|_M^2$ 的最优耦合代价。由 (1) 以最优 $C$ 使用，有
$$
 \mathcal W^2(\nu,\mu)\le K_0 C\,{\rm KL}(\nu\|\mu).                     \tag{7}
$$
这里给出独立推导。对有界 Lipschitz 函数 $f$，令 $Q_s f(x)=\inf_y[f(y)+|x-y|^2/(2s)]$，$l(s)=s/(2CD)$。由极小点公式，几乎处处 $\partial_sQ_s f=-|\partial Q_sf|^2/2$。将 (1) 用于归一化的 $\exp(l Q_s f)$，直接微分可得 $l^{-1}\log E_\mu\exp(l Q_s f)$ 非增。令 $s$ 从零到一，用熵的变分公式即有 $\nu Q_1 f-\mu f\le2 CD\,{\rm KL}(\nu\|\mu)$。取上确界用二次运输对偶，再用 $M\le I/.935$ 得 (7)。

在时刻零按 (7) 耦合 $\nu_T,\mu$，之后用相同新布朗运动驱动 (5) 对应的受控过程 $Y$ 与无控制过程 $Z$。写 $d=Y-Z,\ R_r=VE\|d_r\|_M^2$。由 (2)，控制项为 $4VE\langle Md,v_{T-r}(Y)\rangle$。逐物理点按 $|v|\le1/C$ 与否分开。在小幅部分用二次 Young，在大幅部分用四次 Young 和 $\|Md\|_4\le (1-3\cdot.065)^{-1}\|d\|_4$，得到
$$
 R_r'\le (2\beta+1/(AC))R_r +K_0 AC\,J^{\rm small}_{T-r}
                    + K_0 C^{2/3} J_{T-r} .
$$
大幅部分用了 $|v|^{4/3}\le C^{2/3}|v|^2$。小幅积分是 (6)。初态由 $H_T\le e^{-A}H$ 控制。因此对 $0\le t\le T$，
$$
 \mathcal W^2(\nu_t,\mu)\le R_{T-t}
 \le K_1 e^{-A/2} C H + o_A(C H),                                      \tag{8}
$$
其中 $K_1$ 与 $A$ 无关，先固定 $A$ 再令序列走向极限。

## 4. 回到原非可逆半群

[同噪声 Harnack](../fixed_local/ENTROPY_ZH.md)第 2 节给
$$
 2\log P_t\sqrt g(x)\le\log F_t(y)+e^{2\beta t}V\|x-y\|_M^2/(2t).
$$
按 $g(z)P_t(x,dz)/F_t(x)$ 用 Jensen，左端至少为 $2\log F_t(x)-P_t(g\log g)(x)/F_t(x)$。按 $\nu_t,\mu$ 最优耦合积分，$\int\log F_t\,d\mu\le0$，故
$$
 2H_t\le H+ e^{2\beta t}\mathcal W^2(\nu_t,\mu)/(2t).
$$
取 $t=cC$，由 $J_{G,s}\le e^{2\beta s}J_{G,0}$，$0<c\le1/20$ 时 $H_t\ge .85 H$。取固定 $c=1/20$，再取固定 $A$ 充分大，(8) 导致矛盾。这证明 (3) 不可能。

## 5. 从序列到固定窗

[有限盒和常数延拓](../moving_static/CONTINUE_ZH.md)证明固定盒的常数有限并给出跨越论证，故存在上文的 $\beta_*,C_*$。在常数密度附近作二阶扰动即得 Poincaré 界 $2C_*D$，结合 $\frac d{dt}{\rm Var}_\mu(P_t f)=-2D E_\mu|\partial P_t f|^2$，得中心化二范数衰减率至少 $1/(2C_*)$。这控制绕真正稳态均值的任意方向。
