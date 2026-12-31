# 全部非零波数的静态排除，不要求慢化

沿用[第一壳有号界](SHELL_SIGNED_ZH.md)的原模型及 $u,e,Y,B_e,\sigma$ 记号。任取非零保留波数 $k$，不要求趋于零。记 $v$ 为同频率实正弦坐标，$\rho^2=u^2+v^2$，$Z=\int X^2$。

**定理。** 沿任一大盒序列，只要
$$
 V\sigma^2\longrightarrow\infty,\qquad
 \liminf E\min\{u^2/\sigma^2,1\}>0 ,
$$
就有
$$
 \boxed{\qquad\liminf\frac{\operatorname{Var}_\mu B_e}{\sigma^2}>0 .\qquad}               \tag{1}
$$
没有慢时标、方差趋零或 Binder 比有界的假设。第二个条件只排除归一化变量依概率塌缩到零而方差由稀有大值承担的子列。相对于 $u$，$B_e$ 是完全不含该实坐标的力。结论排除仅靠该坐标的随机乘性增长与直接热噪声，正交力本身没有同级起伏的临界机制。相比前篇这里不指定协方差符号。

## 1. 删去任意一对 Fourier 坐标后的热下界

记 $A_{-k}=Z-\rho^2$。对任意完整初态、任意非零 $k$ 和充分大盒、充分长时间有
$$
 E_x\fint_0^T (Z_t+A_{-k,t})dt > 12\beta+.68 .                         \tag{2}
$$
沿用[割线证书](SECANT_ZH.md)第 2 节，求 $A_{-k}$ 的热下界时可在得分测试中同时去掉零模及 $\pm k$。去掉的每个坐标在下界线性项中只减去 $O(1/V)$，因为壳权固定有界，负的平方项仍可保守保留原来全部非零模的上包。故任意初态长窗极限里，舍掉首个单位时长后仍有 $\langle A_{-k}\rangle\ge A_{\rm th}$，其中 $A_{\rm th}$ 为割线证书式 (6) 右端。由该篇
$$
 z\ge6\beta+1.04,\qquad z+3A_{\rm th}\ge24\beta+.004 .
$$
前者乘 $2/3$ 加后者乘 $1/3$ 得 $z+A_{\rm th}\ge12\beta+.694$。非负量的首段可弃，反证即得 (2)。

## 2. 若正交力过小，是否为零在极限中就不再变化

反设存在子列 $\operatorname{Var} B_e=o(\sigma^2)$。因平移半个相位使 $e$ 反号，去该坐标的投影与这一平移对易，$E B_e=0$。置 $U=u/\sigma,\ P=\rho/\sigma$。原方程给
$$
 dU_t=-d_e(X_t)U_tdt+\frac{B_e(X_t)}{\sigma}dt+
             \sqrt{\frac2{V\sigma^2}}dW_{e,t},
$$
其中
$$
 d_e(X)=9|k|^2-\beta+\tfrac16\int e^2 X^2
         -\tfrac16u\int e^3X+\tfrac1{18}u^2\int e^4
         -2a\int e\nabla e\cdot\nabla X .
$$
有 $|d_e|\le C(1+Z)$，各固定阶矩一致有界。对每个固定 $t$，
$$
 U_t-\exp\!\left(-\int_0^t d_e(X_r)dr\right)U_0\ \longrightarrow\ 0
                 \quad\text{依概率}.                                  \tag{3}
$$
确实，积分方程的误差由 Grönwall 上界为
$\exp(\int_0^t |d_e|)$ 乘以 $B_e/\sigma$ 绝对值时间积分和热噪声最大增量之和。乘因子在概率上紧，后两项均依概率趋零。故无需对随机乘因子预设统一指数矩。

由 $E P_0^2=2$ 可取子列使 $(u_0/\sigma,v_0/\sigma)$ 依分布收敛，极限记为 $(U_*,V_*)$，$P_*^2=U_*^2+V_*^2$。极限有旋转不变性，因此除零概率事件外 $\{U_*\ne0\}=\{P_*\ne0\}$。假设保证 $p=\Pr(P_*>0)>0$。取
$$
 w_\delta(r)=r^2/(r^2+\delta^2),\qquad \delta>0 .
$$
对每个固定 $t$，有
$$
 \lim_{\delta\downarrow0}\limsup_R
  E|w_\delta(U_t)-w_\delta(P_0)|=0 .                                \tag{4}
$$
为保证极限次序，固定 $K>1$。式 (3) 的乘因子在 $[1/K,K]$ 外的概率至多 $C_t/\log K$。在此范围，由单调性可用 $w_\delta(U_0/K)$ 和 $w_\delta(K U_0)$ 夹住乘后的值。误差项在每个固定 $\delta$ 上由有界 Lipschitz 性消失。先送 $R$ 到无穷，再送 $\delta$ 到零，两个端点和 $w_\delta(P_0)$ 在极限律下均趋向同一个指示函数。最后送 $K$ 到无穷即得 (4)。同一论证在固定有界时间段上对时间平均成立，因 $\int_0^t |d_e|$ 可统一用整段上界。

## 3. 原相位平均与对数测试给出相反结论

用二矩一致可积性和 (4)，在任意固定长窗 $[0,T]$ 上有
$$
 E[w_\delta(U)d_e(X)]
      = E\!\left[w_\delta(P_0)\fint_0^T d_e(X_t)dt\right]+o(1),
$$
其中误差按先取大盒上极限、再送 $\delta\downarrow0$ 的意义趋零。$w_\delta(P_0)$ 对全部空间平移不变，所以右侧可在真实轨道上作相位平均。固定场时
$$
 \fint_\theta \int e_\theta^2 X^2=Z,\quad
 \fint_\theta u_\theta\int e_\theta^3X=\tfrac34\rho^2,\quad
 \fint_\theta u_\theta^2\int e_\theta^4=\tfrac34\rho^2,\quad
 \fint_\theta e_\theta\nabla e_\theta=0 .
$$
第二式用 $e_\theta^3=(3/2)e_\theta+(\sqrt2/2)\cos(3k\cdot y-3\theta)$，三倍角在平均后不贡献。代回 $d_e$ 得相位平均精确等于
$$
 9|k|^2-\beta+Z/6-\rho^2/12=9|k|^2-\beta+(Z+A_{-k})/12 .
$$
固定 (2) 的 $T$，在初态条件下使用该不等式，得到
$$
 \liminf_{\delta\downarrow0}\liminf_R E[w_\delta(U)d_e(X)]
      \ \ge\ (.68/12)\,p>0.                                         \tag{5}
$$

另一方面，对 $\tfrac12\log(U^2+\delta^2)$ 用稳态生成元，令 $h_\delta(r)=r/(r^2+\delta^2)$，有
$$
 E[w_\delta(U)d_e(X)]
 = E[h_\delta(U) B_e/\sigma]
     +\frac{1}{V\sigma^2} E h_\delta'(U) .
$$
每个固定 $\delta>0$ 时两个测试都一致有界，右侧趋零，与 (5) 矛盾，证明 (1)。

**界限。** 确切的原非线性力是否能持续提供这一量级，仍须另外证明。本文没有从乘性增长机制被排除跳到原模型没有临界点。
