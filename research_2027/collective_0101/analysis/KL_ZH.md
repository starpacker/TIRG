# 静态长波涨落与单个时间反演统计量的 KL 下界

**主结论。** 原三维零场 M1，固定 $a=.18\sqrt3$，原尖球，$0\le\beta\le.234$。删除任一固定维数的长波块，包括零模和整个第一壳。若其中的涨落有一部分无法由其余模式的同刻快照预测，则能在**原真稳态路径**上构造一个反转时间就变号的实数，使其正反律之间的 KL 至少按这部分归一方差增长，减去体积一致的常数。没有慢化、相对四矩、分布极限或增长指数条件。该实数由完整场的连续路径计算，不能直接从原相机获得。

## 1. 可检验的不等式

沿用[整块删除](OBSERVER_ZH.md)和[概率流](CURRENT_ZH.md)的 $X=x+Y$，$x=LX$、$Y=HX$、$D=1/V$。固定 $n_*$，允许任意共轭闭合的 $B$，$1\le n=|B|\le n_*$、$|k|\le.15$。置
$$
 \chi_B=V E\|x-E x\|^2,\qquad
 P_B^{\rm snap}=V E\|E[x\mid Y]-E x\|^2,\qquad
 H_B=\chi_B-P_B^{\rm snap}=V E\operatorname{tr}\operatorname{Cov}(x\mid Y).
$$
常数可依赖 $n_*$。存在给定的光滑测试和由之定义的一个实 Stratonovich 积分 $\mathcal J_T$，对充分大盒和每个 $T>0$ 都有
$$
 \boxed{\qquad
 D_{\rm KL}\big(\mathcal L(\mathcal J_T)\,\|\,\mathcal L(-\mathcal J_T)\big)
                 \ \ge\ T(c H_B-C),\qquad c>0.\qquad}              \tag{1}
$$
这里 $\mathcal L(\cdot)$ 表示随机变量的分布，时间用原物理单位。反转记录保持所有场值的偶宇称约定。整段路径的 KL 由数据处理至少一样大。尤其
$$
 \chi_B\le P_B^{\rm snap}+C_1+C_2 T^{-1}
 D_{\rm KL}\big(\mathcal L(\mathcal J_T)\,\|\,\mathcal L(-\mathcal J_T)\big).
                                                                    \tag{2}
$$
所以一旦 $\chi_B$ 发散，要么同刻剩余场快照解释主阶，要么单个有号路径统计量的方向信息必须变大。更精确地，若沿某子列 $H_B\ge\delta\chi_B\to\infty$，固定 $T$ 下这个统计量的 KL 至少有 $\chi_B$ 量级的下界。若 $\mathcal J_T$ 的 KL 率有体积一致上界，则 $H_B=O(1)$，余下场的一帧已能做到热尺度均方误差。

## 2. 不需要稳态密度或任何逆矩阵的路径统计

取[概率流第 3 节](CURRENT_ZH.md)光滑热环向量 $\eta_i(Y)$，$1\le i\le d=n+|B+B|$。以下用到的是**求逆以前**的光滑向量，截断高度取该文固定块的数值范围。它们的空间上确界、空间梯度上确界、关于完整场的一阶导数算子范数均由常数控制。记
$$
 z_i(X)=\langle\eta_i(Y),b(X)\rangle+D\operatorname{div}_X\eta_i(Y),
 \qquad Z(X)=\sum_{i=1}^d z_i(X)^2.
$$
$\operatorname{div}_X$ 在保留的正交实坐标中取迹。只用已知物理漂移和确定函数，不用 $\partial\log\rho$ 或后验均值。取 $Q(X)=\int X^4$，光滑 $0\le\vartheta(Q)\le1$，在 $Q\le M_0$ 上为 1，在 $Q\ge2M_0$ 上为 0。由[势能尾界](RARE_ZH.md)固定充分大 $M_0$ 使 $Q>M_0$ 的概率至多 $Ce^{-cV}$。定义
$$
 \boxed{\qquad
 \mathcal J_T=\int_0^T\left\langle
       \vartheta(Q(X_t))\sum_i z_i(X_t)\eta_i(Y_t),\ \circ dY_t\right\rangle .
       \qquad}                                                      \tag{3}
$$
只有热环增量被积，但权重使用整个当前场。取固定二分网格上的对称端点和，反序时每项都严格取负。正向下依概率收敛，再选确定子列几乎处处收敛。对该子列不收敛的记录赋值零，得到反号对称的同一个可测路径函数。观测记录有一个实输出，输入不是一个实通道。这个区别对信息预算至关重要。

## 3. 真实速率中有多少不能被单帧抵消

令 $\mathcal E_Y u=(\langle\eta_i,u\rangle)_i$，$B_Y=\mathcal E_Y\mathcal A_Y$。由[热环漂移式 (2)](OBSERVER_ZH.md)和热环测试的频率支撑，逐态
$$
            z(X)=z_0(Y)+B_Y (x,x^2)^\top .                         \tag{4}
$$
这里 $(x,x^2)^\top$ 指在两组实基中拼接而成的列向量，$z_0$ 包含全部散度项。令 $\mathcal G$ 为[概率流第 3 节](CURRENT_ZH.md)的仅依赖 $Y$ 的良态事件。其上 $\sigma_{\min}(B_Y)\ge c_0>0$，例外概率至多 $Ce^{-c\sqrt V}$。从 (4) **先给定同一个 $Y$ 再中心化**，得到
$$
 E Z \ge E[{\bf1}_{\mathcal G}\operatorname{tr}\operatorname{Cov}(z\mid Y)]
    \ge c_0^2 E[{\bf1}_{\mathcal G}\operatorname{tr}\operatorname{Cov}(x\mid Y)] .
$$
没有将 $x^2$ 当作独立变量，也未将不同力的方差相加。$\|\eta_i\|_\infty+\|\nabla\eta_i\|_\infty\le C$，$D|\operatorname{div}_X\eta_i|\le C$（实模数为 $O(V)$），故 $Z\le C(1+Q^{3/2})$。由尾界和稳态矩可去掉例外集及 $1-\vartheta$，得
$$
                V E[\vartheta Z]\ge c_0^2 H_B-C .                  \tag{5}
$$
更具体地，(5) 中能保证的项来自条件协方差。$V E\|E[z\mid Y]\|^2$ 可以另有广延的规则背景，不能由 (5) 反推出临界性。

## 4. Stratonovich 修正和指数矩

先说明以下**逐态**导数估计，方向微分中的方向在该点冻结，
$$
             |\partial_{\eta_i} z_i|\le C
             \qquad\text{当 }Q(X)\le2M_0 .                         \tag{6}
$$
由[映射的构造](CURRENT_ZH.md)，$\eta_i=T w_i$，$w=\widetilde A/\sqrt{1+|\widetilde A|^2}$。$\widetilde A$ 对场的导数是带限投影、乘有界函数、物理梯度和固定光滑卷积的组合。唯一非线性的输入 $b_M(Y)^2$ 有全局有界的一、二阶导数，$M$ 随固定块选定。对任一 $j$，$\partial_{\eta_j}\widetilde A$ 的空间上确界一致有界，因为 $\eta_j=H\eta_j$ 且场与空间梯度上确界有界。$\partial_X\partial_{\eta_j}\widetilde A$ 取冻结方向的二阶微分时，从场二范数到输出空间二范数的算子界也一致有界。链式法则及上述向量归一化映射的有界一、二阶导数给
$$
 \|\partial_{\eta_j}\eta_i\|_\infty\le C,\qquad
 \|\partial_X^2\eta_i[\eta_j,\cdot]\|_{\rm op}\le C .
$$
故 $D|\partial_{\eta_j}\operatorname{div}_X\eta_i|\le C$。另外
$\langle\partial_{\eta_i}\eta_i,b(X)\rangle$ 由测试上确界和场四矩控制，此处漂移投影可消去；$\langle\eta_i,Db(X)\eta_i\rangle$ 同样由测试及其物理梯度的上确界控制。这证明 (6)。还有 $|\partial_{\eta_i}Q|\le4\|\eta_i\|_\infty Q^{3/4}$。

由于各 $\eta_i$ 位于 $H$ 中，对 (3) 的 Stratonovich 修正是全场散度乘 $D$。逐项合并，得到
$$
 \mathcal J_T=\int_0^T[\vartheta Z +D R](X_t)dt+\mathcal M_T,\qquad
 R=\sum_i\partial_{\eta_i}(\vartheta z_i),\qquad |R|\le C ,
$$
$$
 d[\mathcal M]_t=2D\|\vartheta\textstyle\sum_i z_i\eta_i\|^2dt
                         \le C_3 D\,\vartheta Z\,dt .              \tag{7}
$$
关键正项恰为同一份 $Z$。它包含了 $D\operatorname{div}_X\eta_i$，省略该项后这一配方一般失效。第二式只用 $\vartheta^2\le\vartheta$ 及固定维数的有界测试。

取固定 $0<\lambda\le 1/C_3$。由 (7) 和负向指数鞅，
$$
 E e^{-\lambda V\mathcal J_T}
 \le e^{C\lambda T} E\exp[-\lambda V\mathcal M_T
                            -\lambda^2 V^2[\mathcal M]_T/2]
 \le e^{C\lambda T} .                                              \tag{8}
$$
对正向分布与反号分布使用熵变分不等式，测试取 $r\mapsto\lambda V r$。由可积性及 (8) 可截断后取极限。因此
$$
 D_{\rm KL}\ge\lambda V E\mathcal J_T
                 -\log E e^{-\lambda V\mathcal J_T}
           \ge\lambda V T E[\vartheta Z]-C' T .
$$
代入 (5) 即证 (1)。这一步无需先证明均方意义的典型事件，也没有把平均方向信息等同于等先验一次分类成功率。由 (8) 还直接得到 $\Pr(\mathcal J_T\le-r)\le e^{C\lambda T-\lambda V r}$ 对 $r>0$ 成立。

## 5. 结论与限制

与[三帧检验](ARROW_ZH.md)相比，连续记录可以在每个时刻使用当时的场值和实际有号增量，因而 (1) 不再有 $V^{1/3}$ 的比较尺度。代价是需要全场路径及原模型参数。若仅记录被删块之外的 $Y$，(3) 中的 $z_i$ 仍缺失，它不能被当作 $Y$ 电影的 KL 证书。

原驱动下[整个路径耗散已知广延](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/ROUND_143_EXPLICIT_EPR_VOLUME/REPORT_ZH.md)，(1) 与此相容。即使 $\mathcal J_T$ 的 KL 广延，也可能来自与临界性无关的部分。尚未判定 $P_B^{\rm snap}$ 或 $H_B$ 的实际体积增长，未证明原候选质量存在移动临界点，亦未给出两台冻结相机的临界指数。
