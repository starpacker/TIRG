# 真实尖球的局部四矩估计与二阶时间插值

沿用[瞬时漂移估计](GAMMA_ZH.md)的原模型和 $F(Y)=L b(Ex+Y)$。$\mathcal L$ 是完整场生成元，$Q=\int X^4$，空间范数默认概率 Haar。以下估计对 $0\le\beta\le .234$ 成立。存在一个与体积无关的 $0<\delta<1/4$ 使
$$
 \begin{aligned}
 \|X\|_\infty &\le C V^{1/4-\delta}\|P X^3\|^{1/3}
       &&\text{对每个实带内场},                                      \tag{1}\\
 E_\mu \|\mathcal L^2 F\|^2 &\le C V^{1/2-2\delta},                 \tag{2}\\
 \Gamma_B+V E\|b_x\|^2+V E\|F\|^2
     &\le C\big(\chi_B+V^{1/2-2\delta/3}(P_B^{\rm snap})^{2/3}\big).
                                                                        \tag{3}
 \end{aligned}
$$
第一式中 $P$ 为原尖球投影。特别地，真实稳态下 $\|X\|_\infty$ 的每个固定正阶矩根都至多 $C_p V^{1/4-\delta}$。与前一估计相比，(3) 在 $P_B^{\rm snap}\ll V^{4\delta}$ 时有改进。可以在两条估计中取较小者。这里没有得到体积无关的场上确界或长波易感度。

## 1. 从原球内部配对，排除过强的空间集中

令 $A=PX^3$。由 $Q=\langle X,A\rangle\le Q^{1/4}\|A\|$ 得 $Q\le\|A\|^{4/3}$。现在将 $X,A$ 作周期延拓，任取空间点作为原点。本节直到最后用欧氏空间 Lebesgue 积分，仍以 $\|A\|$ 表示原盒概率 Haar 范数。取
$$
 W_r(y)=(1+|y|/r)^{-8},\qquad E(r)=\int_{\mathbb R^3} W_r |X|^4\,dy .
$$
$2\le r\le R$ 时有
$$
 \int W_r |\nabla X|^4\le C E(r),\qquad
 \int W_r |A|^2\le C V\|A\|^2.
$$
第一式将物理梯度写成频率球上等于导数、球外光滑延拓的 Schwartz 核卷积，用 $W_r(y+z)\le (1+|z|)^8 W_r(y)$ 和 Minkowski。第二式将欧氏空间按以原点为中心的盒及其平移分割，逐盒取权的上确界后求和。

选偶非负 Schwartz 函数 $w$，$w(0)=1$，其 Fourier 支撑在半径 $1/2$ 内，例如取一个带宽 $1/4$ 的实 Schwartz 函数平方并规范化。记 $w_r(y)=w(y/r)$，$\alpha=1-1/r$。函数 $w_r(y)X(\alpha y)$ 的连续 Fourier 支撑在半径 $1-1/(2r)$ 内，所以
$$
 \int w_r X^3 X(\alpha y)\,dy=\int w_r A X(\alpha y)\,dy .           \tag{4}
$$
这是将有限 Fourier 级数逐项与欧氏测试配对。无需压缩后的频率仍落在格点上。右侧绝对值由 Hölder 和 $w_r\le C W_r$ 控制为
$$
 C \sqrt V\|A\|\, r^{3/4} E(r)^{1/4},
$$
因为 $\int W_r|X(\alpha y)|^4dy\le8 E(r)$。

固定小数 $0<\epsilon<1/4$，稍后一次选定。对 $|y|\le\epsilon r$，用
$$
 X(y)-X(\alpha y)=\int_\alpha^1 y\cdot\nabla X(ty)\,dt
$$
及上述梯度界，得到 $\int_{|y|\le\epsilon r}W_r|X(y)-X(\alpha y)|^4dy\le C\epsilon^4 E(r)$。区域外的误差由 $|s|^3|s-t|\le C(|s|^4+|t|^4)$ 与换元控制。于是
$$
 \left|\int w_r X^3 [X-X(\alpha y)]\,dy\right|
 \le C\epsilon E(r)+C\int_{|y|\ge \epsilon r/2} W_r |X|^4dy .      \tag{5}
$$
所有 $C$ 均不依赖 $\epsilon$。取 $\epsilon$ 使 $w\ge1/2$ 于半径 $\epsilon$ 内，且 (5) 的第一项系数小于 $1/8$。将 (4)、(5) 与
$\int w_r X^4\ge [E(r)-\int_{|y|\ge \epsilon r/2} W_r |X|^4dy]/2$
合并。对含 $E(r)^{1/4}$ 的项用 Young 吸收 $E(r)/8$，得到
$$
 E(r)\le C_1\int_{|y|\ge \epsilon r/2} W_r |X|^4dy
               + C_2 V^{2/3}\|A\|^{4/3} r .
$$
取 $0<\lambda<\epsilon/8$，在该外区 $W_{\lambda r}\le W_r/2$，故存在 $0<\theta<1$ 使
$$
 E(\lambda r)\le \theta E(r)+C V^{2/3}\|A\|^{4/3}r .                 \tag{6}
$$
例如先把 $C_1$ 增大到至少 $1$，再取 $\theta=1-1/(2 C_1)$。

从 $R$ 起按 $\lambda$ 缩小到最后一个 $r\ge2$。初值 $E(R)\le CV\|A\|^{4/3}$。任选 $0<\nu<1$ 满足 $\theta<\lambda^\nu$，则 $E(r)\le C V\|A\|^{4/3}(r/R)^\nu$。代入 (6) 作归纳即可，因 $r/R\le(r/R)^\nu$ 且 $V=R^3$。末尺度 $r<2/\lambda$，以频率球上恒等为 1 的光滑紧支乘子再现 $X(0)$，Schwartz 核和加权 Hölder 给出 $|X(0)|\le C E(r)^{1/4}$。原点任意，取 $\delta=\nu/12$ 即得 (1)。

## 2. 真实瞬时漂移的任意固定阶矩及耗散

以下回复概率 Haar 范数。写 $s=.12$，$G=I-sK$，$M=G^{-1}$，$J=Db(X)$，
$$
 B(u)=\beta\|u\|_G^2-\langle Gu,J^* u\rangle\ge c\big(\|Xu\|^2+\|u\nabla X\|^2\big).
$$
这是[原主动张量式 (2)](https://github.com/starpacker/TIRG/blob/06673cf582914e4674a14a7e2ea4f3b54862b884/final_20261231/ANALYTIC_ASSIST/new_hypo/ACTIVE_TENSOR_ZH.md)的逐态配方。令 $u=M b$，$W=1+\|b\|_M^2$，$U=1+9\|\nabla X\|^2/2+Q/72$。有
$$
 1+Q^{3/2}+\|A\|^2\le C W,\qquad
 \mathcal L U\le -cW+C,\qquad D\|\partial U\|^2\le C W .
$$
确实 $b=-A/18+O_{L^2}(Q^{1/4}+Q^{1/2})$，$\|A\|^2\ge Q^{3/2}$，故可吸收大 $Q$ 的低次项。$U$ 的估计见[瞬时漂移证明第 2 节](GAMMA_ZH.md)。

由 $\mathcal L b=Jb+D\Delta_X b$，以及 $\langle u,Jb\rangle=\beta\|u\|_G^2-B(u)$ 得
$$
 \mathcal L W\le -2B(u)+CW,\qquad
 D\|\partial W\|^2\le C W^2 .
$$
这里 $\|D\Delta_X b\|\le C(1+\|X\|)$，$D\|J\|_{\rm HS}^2\le C(1+Q)$，两者均由规范实带内基逐点求平方和。于是任意固定整数 $k\ge1$ 满足
$$
 \mathcal L(U W^k)\le -c W^{k+1} - 2k U W^{k-1} B(u)
                         + C_k U W^k + C_k W^{k+1/2}.
$$
末项是乘积的交叉扩散。由 $U\le C W^{2/3}$ 可吸收最后两项，仅余常数。对有限盒光滑多项式作稳态积分即得
$$
 E W^{k+1}+ E W^{k-1} B(u)\le C_k.                                   \tag{7}
$$

## 3. 由对偶度量控制二次生成元

记 $p=1/4-\delta$。取 $F$ 的一个实坐标 $f$，$v=\partial_X f$，$F$ 所用输入为 $x_*+Y$。由长波基有界、(1) 与 (7) 的逐态关系，
$$
 \begin{aligned}
 \|X\|_\infty+\|\nabla X\|_\infty+\|K X\|_\infty &\le C V^p W^{1/6},\\
 \|v\|+\|D\Delta_X v\| &\le CW,\qquad
 \|\partial_X^2 f\|_{\rm op}\le C V^p W,\qquad
 \|J\|_{\rm op}&\le C V^{2p}W .
 \end{aligned}
$$
其中 $K$ 及梯度的上确界用球外光滑延拓，$D\Delta_X v$ 只是三次力两槽收迹后的线性系数。

关键项 $\langle v,J b\rangle$ 不能直接使用 $\|J\|_{\rm op}$。线性项及主动项至多 $C(1+\|\nabla X\|_\infty)\|v\|\|b\|$。对三次项用 $b=G u$，
$$
 \int X^2 v b=\int u X^2 v -s\int u K(X^2 v),
 \qquad
 K(X^2 v)=X^2 K v+2 X v K X-2v|\nabla X|^2-4X\nabla X\cdot\nabla v .
$$
右侧所有配对至多 $C V^p W^{1/6}\|v\|(\|Xu\|+\|u\nabla X\|)$，因为 $v$ 带内，$\|K v\|+\|\nabla v\|\le2\|v\|$。这正是 (7) 中保留的耗散。

直接展开
$$
 \mathcal L^2 f
 =\partial^2 f[b,b]+\langle v,J b\rangle
    +2D\langle \Delta_X v,b\rangle+D\langle v,\Delta_X b\rangle
    +2D\operatorname{tr}((\partial^2 f)J).
$$
$f$ 为三次多项式，故没有四阶导数项。迹用 $D\sqrt{\operatorname{rank} P}\|J\|_{\rm HS}\|\partial^2 f\|_{\rm op}$ 控制。将上界代入并用 (7) 得
$$
 E|\mathcal L^2 f|^2\le C V^{2p},\qquad
 E\|\partial_X\mathcal L f\|^2\le C V^{4p}.
$$
第二式只用 $\partial\mathcal L f=\partial^2 f\, b+J^* v+D\Delta_X v$。由此得 (2)。

## 4. 时间插值与体积阶

对完整场作稳态乘积测试 $f\mathcal L f$，无需生成元自伴，
$$
 E|\mathcal L f|^2=-E[f\mathcal L^2 f]-2D E\langle v,\partial_X\mathcal L f\rangle
            \le C V^p(E f^2)^{1/2}+C V^{2p-1}.
$$
令 $Z=V E(\|F\|^2+\|b_x\|^2)$。在[交叉稳态式 (2)](GAMMA_ZH.md)中只更新 $\mathcal L F$ 的二矩估计，其他长波差项仍至多 $C\chi_B$。由此
$$
 Z\le C\big[\chi_B+\sqrt{P_*}\,
              (V^{1/4+p/2}Z^{1/4}+V^p)\big],\qquad P_*=P_B^{\rm snap}.
$$
Young 吸收 $Z^{1/4}$ 后的项为 $V^{1/3+2p/3} P_*^{2/3}$。若 $V^p\sqrt{P_*}\le1$ 则由 $\chi_B\ge c$ 支付，否则 $V^p\sqrt{P_*}\le V^{4p/3} P_*^{2/3}$，且 $4p/3\le1/3+2p/3$。用 $\Gamma_B\le Z+C$ 即证 (3)。

[核验脚本](check_spatial.py)精确检查连续 Fourier 配对中的带宽余量、尺度归纳涉及的代数、对偶度量分部和非自伴生成元插值的多项式恒等式。指数 $\delta$ 的存在来自第 1 节的解析递推，未把它指定成某个数值。

## 5. 两个深点上的零模推论

只删零模时，令 $P_*=P_{\{0\}}^{\rm snap}$。将 (3) 代入[有号割线去权式 (2)](../analysis/GROWTH_ZH.md)，得到
$$
 \chi_{\{0\}}\le C\left(1+\sqrt{P_*\chi_{\{0\}}}
                      +V^{1/4-\delta/3}P_*^{5/6}\right).
$$
若 $P_*\le V^{4\delta}$，则 $P_*\le V^{1/4-\delta/3}P_*^{5/6}$，故吸收几何均值项后成立
$$
 \chi_{\{0\}}\le C\left(1+V^{1/4-\delta/3}P_*^{5/6}\right).
$$
若 $P_*>V^{4\delta}$，直接用原有 $1+V^{1/4}P_*^{3/4}$ 上界。两者合并为
$$
 \boxed{\quad
 \Delta_{\{0\}}\le C\chi_{\{0\}}\le C'
 \left(1+\min\{V^{1/4}P_*^{3/4},\ V^{1/4-\delta/3}P_*^{5/6}\}\right).
 \quad}
$$
这个估计同时适用于 $\beta=.15625,.234$。空间递推给出的 $\delta$ 可能很小。特别地，预测量有界时，方向增量与易感度的上界指数严格低于 $1/4$。预测量本身仍未获得次体积上界，不能把该分支当成原模型的既定事实。
