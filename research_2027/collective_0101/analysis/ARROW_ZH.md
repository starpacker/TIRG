# 三帧的有号时间反演检验

**问题。** 如果长波真的发散，那么在一份剩余场快照中看不见的那部分涨落，是否与物理时间方向有关？下面给出原 M1 的有限间隔估计。除去显式单帧项后，整个长波块都可由一个**反转三帧就严格变号**的量预测。误差是 $O(h^2+D/h)$，常数对固定块与体积无关。它允许在 $V\operatorname{Var}\gg V^{1/3}$ 时作出有内容的条件性方向判断，且不要求四矩比或分布缩放假设。

## 1. 可观测量和结论

沿用[整块概率流分解](CURRENT_ZH.md)的 $x=LX,\ Y=HX,\ n,N,\ J_Y,\ F(Y)$。$J_Y$、$F$ 由中间帧的剩余场和原模型参数计算，**不需要稳态密度**。取 $0<h\le1$，置
$$
     A_h=J_{Y_0}\frac{Y_h-Y_{-h}}{2h},\qquad
     \varepsilon_{N,h}=e^{CN}(h^2+D/h).
$$
需要完整的中间帧剩余场。投影由中间帧选择，因此过去帧须先保留整个热环或可回读，随后才对两侧帧使用同一组投影。这里讨论离线统计量，不假设能在过去预知投影。将两侧帧对调后 $A_h$ 严格变号，$F(Y_0)$ 不变。充分大盒、$N\le c_*\log V$ 下，
$$
 \boxed{\qquad
 E\|x_0-F(Y_0)-A_h\|^2\le\varepsilon_{N,h},\qquad
 E\|A_h-J_{Y_0}v(X_0)\|^2\le\varepsilon_{N,h} .\qquad}            \tag{1}
$$
增大常数 $C$ 可使两式同时成立。第一式只用原场、相邻两帧间隔及确定的空间运算，不需模拟短时转移。第二式给出与稳态流的联系。

若只求重建，记录里可以完全没有 $x$。若要检验时间反演，再在中间帧读出一个待检验的实坐标 $\langle u,x_0\rangle$，$\|u\|=1$。定义
$$
 Z=\langle u,x_0-F(Y_0)\rangle,\qquad A=\langle u,A_h\rangle .
$$
令 $\mathbb P$ 为这两个数的联合律，$\mathbb P^\leftarrow$ 为反转三帧的联合律，即 $(Z,-A)$ 的律。两测度的重叠部分用关于其和的两个密度取较小者定义。则
$$
 \boxed{\qquad
  \int Z^2\,(d\mathbb P\wedge d\mathbb P^\leftarrow)
       \le\varepsilon_{N,h} .\qquad}                               \tag{2}
$$
因为重叠部分在 $A\mapsto-A$ 下不变，其上 $(Z-A)^2$ 的积分等于 $Z^2+A^2$ 的积分，而前者至多为正向总误差。若两律完全相同，便必有 $E Z^2\le\varepsilon_{N,h}$。因此在这个观测下，**可逆性会迫使单帧预测准确**。更具体地，对任意 $r>0$，在 $|Z|\ge r$ 的样本中用 $ZA$ 的正负判方向，两方向等先验的条件错误率不超过
$$
   \frac{\varepsilon_{N,h}}{r^2\Pr\{|Z|\ge r\}},
$$
分母需非零，判向平局可任意处理。直接从 (2) 还得
$$
 d_{\rm TV}(\mathbb P,\mathbb P^\leftarrow)\ge \Pr\{|Z|\ge r\}-\varepsilon_{N,h}/r^2 ,
$$
其中总变差按事件概率差的上确界计。若 $Z$ 的方差来自极罕见事件，(2) 并不自动保证无条件分类成功。

取 $h=V^{-1/3}=1/R$ 和固定 $N$，误差上界为 $C_N V^{-2/3}$。写 $s^2=\operatorname{Var}\langle u,x_0\rangle,\ \chi=Vs^2$。若 $\chi/V^{1/3}\to\infty$，且
$$
       E\operatorname{Var}(\langle u,x_0\rangle\mid Y_0)\ge c s^2 ,
$$
则 $E Z^2\ge c s^2$。此时 (2) 左侧除以 $E Z^2$ 趋零，反转重叠部分无法承担有分量的预测残差。若还能验证 $\Pr\{|Z|\ge c' s\}$ 一致离零，则上述条件错误率趋零，且总变差离零。所有这些推论对 $a=.18\sqrt3,\ \beta\in[0,.234]$ 的实际原稳态成立，发散及强度条件尚待判定。

## 2. 有限间隔证明

先取[概率流第 2 节](CURRENT_ZH.md)中任一光滑向量场 $\eta=\eta(X_0)$，其空间上确界、空间梯度上确界及场导数算子范数都至多 $K_0$。下文 $\partial_X$ 是场导数，$\mathfrak D$ 为 Brownian 导数。证明
$$
 \left\|\left\langle\eta,\frac{X_h-X_{-h}}{2h}-b(X_0)\right\rangle
              -D\operatorname{div}_X\eta(X_0)\right\|_{L^2}
            \le C K_0 \big(h+\sqrt{D/h}\big).                      \tag{3}
$$
**中间帧选择测试，所以过去半段的热噪声不独立。** 若将该项直接按 Itô 等距压小，会漏掉同阶的散度漂移。

记 $B_s=Db(X_s)$，$\Phi_{s,r}$ 为真实线性传播子，$\|\Phi_{s,r}\|_{\rm op}\le C$ 当 $0\le s-r\le1$。由稳态矩、带宽、[原势能估计第 2 节](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_normal/WICK_STATIC_ZH.md)得
$$
 E\|B_s\|_{\rm HS}^2\le C V,\quad
 E\|B_s^\top\eta\|^2\le C K_0^2,\quad
 E|\langle\eta,\mathcal L b(X_s)\rangle|^2\le C K_0^2.              \tag{4}
$$
这些界不要求 $\eta$ 独立。第二式用 $B_s$ 的三次线性化和空间梯度二范数界。第三式中 $\mathcal L b=B_s b+D\Delta_X b$；前者的配对由 $CK_0(1+\sqrt{Q(X_s)})\|b(X_s)\|$ 控制，$Q(X)=\int X^4$。$E[(1+Q)\|b\|^2]$ 的界由原势能的一次、二次幂得到。后者配对由 $C K_0(1+\|X_s\|)$ 控制，因为实基的平方和及物理梯度平方和乘 $D$ 均一致有界。

### 漂移增量

对任意 $|t|\le h$，
$$
 \|\langle\eta,b(X_t)-b(X_0)\rangle\|_2
          \le C K_0 (|t|+\sqrt{D |t|}).                            \tag{5}
$$
对 $b$ 逐坐标作 Itô 展开，漂移由 (4) 控制，未来鞅也直接用 (4)。过去时段 $[t,0]$ 用乘积公式
$$
 \left\langle\eta,\int_t^0 B_s\,dW_s\right\rangle
 =\delta_W(\mathbf1_{[t,0]}B_s^\top\eta)
   +\int_t^0 \operatorname{tr}(B_s^\top\mathfrak D_s\eta)\,ds .
$$
$\delta_W$ 是此前的 Gaussian 散度。$\mathfrak D_s\eta=\sqrt{2D}\,(\partial_X\eta)\Phi_{0,s}$，Hilbert–Schmidt 范数至多 $CK_0$，故迹项乘 $\sqrt{2D}$ 后的二范数至多 $C K_0 |t|$。为核对散度项，取 $[t,0]$ 上的噪声导数，起点独立。$B_s^\top\mathfrak D_r\eta$ 的 Hilbert–Schmidt 范数二矩由 $\|\mathfrak D_r\eta\|_{\rm op}\le C K_0\sqrt D$ 和 (4) 控制。另一个导数项 $(\mathfrak D_r B_s)^\top\eta$ 是双线性型
$$
 (z,w)\mapsto\int\eta[-X_s z w/3+2a\nabla z\cdot\nabla w]
$$
对应矩阵与 $\mathfrak D_r X_s$ 的复合。前者 Hilbert–Schmidt 范数平方至多 $C V K_0^2(1+\|X_s\|^2)$，用一槽求迹和另一槽的带内收缩即可。后者算子范数至多 $C\sqrt D$。故散度二矩由两次分部的等距上界控制在 $C K_0^2(|t|+t^2)$ 内。乘 $\sqrt{2D}$ 并合并各项即得 (5)。将 (5) 在两半段平均，给 (3) 所需的漂移误差。

### 热噪声及其散度修正

未来噪声按 Itô 等距给二范数上界 $C K_0\sqrt{D/h}$。过去噪声仍用乘积公式，
$$
 \frac{\sqrt{2D}}{2h}\langle\eta,W_0-W_{-h}\rangle
  =\frac{\sqrt{2D}}{2h}\delta_W(\mathbf1_{[-h,0]}\eta)
    +\frac D h\int_{-h}^0\operatorname{tr}((\partial_X\eta)\Phi_{0,s})\,ds.
$$
散度项用上面的导数界给同一 $C K_0\sqrt{D/h}$ 上界。由 $\Phi_{0,s}-I=\int_s^0 B_u\Phi_{u,s}\,du$ 和 (4)，
$E\|\Phi_{0,s}-I\|_{\rm HS}^2\le CV s^2$。因此迹项以 $D\operatorname{div}_X\eta$ 替换时，二范数误差至多
$$
 \frac{D}{h}\int_{-h}^0 C K_0\sqrt V\cdot \sqrt V |s|\,ds\le C K_0 h .
$$
从而 (3) 得证。

## 3. 返回真实观测

将 (3) 用于[概率流构造第 3 节](CURRENT_ZH.md)的所有 $\eta_i(Y_0)$，再左乘 $K_{Y_0}$。无需对矩阵逆或好坏事件求导。因每个 $\eta_i$ 都在高频热环，场增量可精确换成 $Y$ 增量。良态上
$$
 K_{Y_0}[\mathcal E_{Y_0} b(X_0)+D(\operatorname{div}_X\eta_i)_i]
      =x_0-F(Y_0).
$$
坏态两边的读数取零，剩下 $x_0$ 的误差由指数尾控制。由 (3) 得第一式，再用[概率流等式 (2)](CURRENT_ZH.md)及 $D\le D/h$ 得第二式。用相同方式对给定 $Y_0$ 的两个量分别中心化，也有
$$
 \left|\sqrt{E\operatorname{Var}(\langle u,x_0\rangle\mid Y_0)}
      -\sqrt{E\operatorname{Var}(A\mid Y_0)}\right|
          \le\sqrt{\varepsilon_{N,h}} .
$$
这是排除纯单帧背景的一种统计比较。

**适用边界。** 这里的检测要在中间帧同时见到待检验低模和完整剩余场，过去帧需要可回读的热环记录。它使用可变短物理间隔，没有测量噪声。并未证明原有限读数、有噪、固定预算的五帧相机也有这一能力。即使 (2) 有很小的重叠误差，也要区分普通稳态流和真正临界奇异部分。
