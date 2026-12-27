# 真正静态 current form 的低方差路线：Hodge 残余证书与独立 root 交叉控制

使用此前已经完成的 6/6 unordered static roots；**无新增物理步、无读出 movie、R6 不动**。针对此前 raw static A form 的巨大 symmetric noise，做两件独立的事：有限梯度投影降低方差（有系统偏差），以及真实 stationary 零均值控制量（理论无偏，仍需 finite step/burn certificate）。

## 1. 精确的 Hodge 残余校验

实际 full stationary b，D，active nongradient source w=−g K P φ²，v=Π_divfree w。选择固定 scalar gradient space G_m，令 v_m=w−P_m w，真实误差 r=v_m−v 是梯度。由真实 stationary score 的分部及 v 正交于任意梯度，
\[
\boxed{E||v||²= E[b\cdot w+D\,\operatorname{div} w]
=E[b\cdot v_m+D\,\operatorname{div}v_m].}
\]
因此不需要真 stationary density 的导数即可校验
\[
\boxed{E||r||²=E||v_m||²-E[b\cdot v_m+D\operatorname{div}v_m].}
\]
这不是近似；任意固定的 smooth scalar gradient subspace 及任意固定拟合系数都成立。对目标 current form \(\langle v,\psi\rangle\)，有限投影的偏差≤\(\sqrt{E||r||²}\,\|(I-P_m)\psi\|_2\)。若真实残余上界未经过误差认证，不能把 v_m 当成真 v。

用实际 Fourier source、多项式 invariant gradients（能量 bands、cubic 与 K-weighted cubic、quartic composite、zero-energy、energy products、真实 A/B closure），两个独立 root 交叉拟合，不用自己的数据拟合自己。Lap 梯度控制项有真实 stationary \(E L F=0\)。静态同快照工程单位：

|R|原 J=E[b·w+div w] 点估计(SE)|跨 root control J 点估计(SE)|投影残差能量|missing-gradient 插值(SE)|
|---|---:|---:|---:|---:|
|3|1.415(1.080)|1.199(.106)|1.122|−.077(.100)|
|4|4.959(2.625)|3.823(.225)|4.128|.305(.210)|
|5|12.306(3.884)|12.711(.680)|13.990|1.279(.676)|

保留 R3 negative plug-in（不是负真实能量）；R4/5 missing gradient 不能忽略。控制量大幅降方差，但不是严格误差区间。Lap 解析公式 deterministic FD max relative 2.88e−9、全实际 basis translation-invariance gradient residual max3.74e−13。无新模拟。

## 2. Active graph 的低方差近似不能当真 A

用 v_m 估算实际低 closure + hidden polynomial basis 的 antisymmetric form 作为探索性近似，same static root crossfit, λ_eff=10。A/B finite graph U_01:
R3 −.000196/−.001572，R4 .000111/−.002312，R5 .000199/−.001653；B 符号稳定、A 接近0，SE B [.000682,.000455,.000743]，比先前 raw skew noisy form 约一个数量级小。反馈 correction 仍极小。**但 projection missing-gradient 能量的点估计非零、偏差无法用 nominal SE 替代**。其中 -H+A_m 的零 stationarity form defect 是人为代数构造，不是证据。结果不能证明真实完整 Schur signed response 或 θ。

## 3. 独立于 Hodge 近似的真实 stationary 零均值控制

真实低 pair skew 对 P={X_{q1},closure partner}，不需要拟合 v。原始
\[
Z_{ij}=\mathrm{Re}(\bar f_i L_+f_j-\overline{L_+f_i}f_j)/2 .
\]
平稳条件下任何固定 scalar F 的 \(E L_+ F=0\)。用相同 invariant basis 的 LF 在一个 independent root 上拟合 control coefficient，再在另一 root 评价 \(Z-\theta^T LF\)。因此在真 stationary 独立 root 条件下控制量不改均值（不需要有限 Hodge projection 正确），但本次有限 burn、步长及 sampling 尚无严格 coverage。固定 λ_eff=10，把真实2×2 P direct skew 用 \(G_P=\lambda C_P+H_P\) 归一；这是**direct projected block**而非完整 lifted response。

|R|A raw(SE)|A controlled(SE)|B raw(SE)|B controlled(SE)|
|---|---:|---:|---:|---:|
|3|.02832(.01790)|−.000238(.000473)|−.00599(.01390)|−.002697(.000448)|
|4|−.02236(.02039)|−.000095(.000378)|−.00999(.01021)|−.000995(.000893)|
|5|.03139(.01791)|+.000215(.000704)|−.03439(.01170)|−.002652(.000940)|

固定探索性测试的 B 方向 consistent negative，A 接近0；B 在 R3/R5 nominal distinguishable, R4 接近0。没有单调 κ 衰减、没有渐近指数、没有严格区间，且是已用过 static evidence 的 post-hoc control diagnostics，不能代替 frozen holdout。结果说明**真实 stationary antisymmetric form 的直接估计量方差不是不可避免的**，可供下一步正式预注册证明/复算使用。尤其把错误的巨大 raw symmetric noise 去除后，仍不能说完整 critical memory skew 被消去。

所有9+3 输出和4个脚本由同一6批 static 文件读出，原文件 SHA 在前期归档；无时间排序、无新轨迹、无新 R6。Gate D 仍 INCONCLUSIVE。下一步利用真实有符号 feedback 与 low critical directions；若需要新的 independent static/arrow validation，须单独授权。
