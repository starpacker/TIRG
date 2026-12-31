# 固定负质量的联合有号界与原场复核入口

**判决仍为 INCONCLUSIVE。** 已把原条件电流和跨模反馈的联合抵消转成两个等价的纯标量判据。已严格排除原全质量窗的短时抵消，以及趋零负质量窗的无折扣静态抵消。两个固定深负点仍缺零频有号差的体积一致下界。即使该差为正，排除围绕正中心的移动临界点还需要证明候选族要求此差消失。

对应[主线 D1 检查点](https://github.com/starpacker/TIRG/blob/28ddafae9820dc346a6efd1858da2702435efcee/final_20261231/D1_CHECKPOINT_1715_ZH.md)与[九小时计划](https://github.com/starpacker/TIRG/blob/89f8fb41ab23c4d13fc066eb67f0b8c9e5168f3a/final_20261231/FINAL_NINE_HOUR_PLAN_ZH.md)。原三维 M1、真实尖球、零场、固定 $a=.18\sqrt3$，$\beta=-\tau\in[0,.234]$。$D=1/V,\ q=\int X,\ m=Eq,\ f=q-m,\ s^2=E f^2,\ \chi=V s^2$。$A=P|\nabla X|^2$。$R_a,R_F,R_\tau$ 分别对应原稳态对主动参数、外场及质量的静态响应。

## 1. 优先检验一个有号差

定义 $S=\|X\|^2/2,\ B=9\|\nabla X\|^2-\beta\|X\|^2+\int X^4/18$。
由 [R116 伸缩恒等式](https://github.com/starpacker/TIRG/blob/200ac43962dae65b4bf9b95ed1f93533788ba455/final_20261231/ROUND_116_JOINT_SCHUR_MULTIPLE_WARDS/REPORT_ZH.md)与[正向分部](POLARIZED_ZH.md)，
$$
 \boxed{\quad
 6a\,R_a/\chi=
 \frac{\operatorname{Cov}(B,q)-\int_0^\infty E[(LB)(X_0) f(X_t)]\,dt-2Dm}{s^2}.
 \quad}
$$
只用初时的显式多项式和未来的零模。[完整推导](DILATION_LAG_ZH.md)式 (3) 给出两条反馈之和，式 (4) 保留有限时长的端点。若需联合质量斜率 $\sigma$，只需换成 $B-3a\sigma S$，左侧换成 $6a(R_a+\sigma R_\tau)/\chi$。

第二种检验不需要定向滞后。置 $P_0=\int X^3/18-\beta q,\ W=B-m P_0$，取真实零频功率 $\mathcal P(Z)=\lim_{T\to\infty} V\,{\rm Var}(\int_0^T Z_s ds)/(2T)$，则
$$
 12a\,R_a/\chi=\mathcal P(f/\chi-LW)-\mathcal P(f/\chi+LW).
$$
见[两谱差与端点修正](POWER_PAIR_ZH.md)及[有理区间接口](INTERFACE_ZH.md)。两种判据均先取固定盒极限。若要拆解反馈，[正向分部式 (2)](POLARIZED_ZH.md)可恢复 $J_\psi(q)$ 整条条件曲线，式 (3) 用同一组多项式投影跨模残差。

[主线 R121](https://github.com/starpacker/TIRG/blob/366f2f03a2aacadfe5c42f630a44d5274ddeb5e0/final_20261231/ROUND_121_STATIC_EPR_CALIBRATED/REPORT_ZH.md)是独立共轭场的无序静态档案，不能当作原零场的连续时间统计。原冻结相机五帧也不提供这些完整场多项式。没有还原快照顺序、追加物理积分、读取确认集或启动 Phase 04。

## 2. 无条件覆盖到哪里

| 原物理对象 | 已证明，均为充分大盒 | 适用边界 |
|---|---|---|
| [原未折扣逐时脉冲](../joint_flow/IMPULSE_ZH.md) | $0\le t\le .23$ 时 $F_t>.68,\ A_t>.008$ | 完整原场均值的线性响应，不是相机 KL |
| [未折扣阶跃与复频圆盘](../joint_flow/DISK_ZH.md) | $0<T\le1.2$ 时 $\int_0^T A_tdt>.01T$。$\Re\zeta\ge\beta$ 时外场与主动响应相位差至多 30 度 | 固定正 $\beta$ 时该域不含零频 |
| [三角窗](../joint_flow/FEJER_ZH.md)及[趋零负质量](../joint_flow/POLYLOG_DISK_ZH.md) | $\beta\le c(1+\log V)^{-2206}$ 时 $1<R_F<16.01,\ .195R_F<R_a<.75R_F$ | 窗口随体积收缩 |
| [真实零模不可逆电流](../joint_flux/ZERO_CURRENT_ZH.md)及[软频积分](../joint_flux/SOFT_CURRENT_ZH.md) | 与显式多项式严格负配对。$V\int_0^\infty E[j_0(0)j_0(t)]dt\ge c_\epsilon V^{-85/36-\epsilon}$ | 下界趋零，不能按其符号推断与 $\psi$ 的配对 |
| [漂移功率谱](../joint_ward/DRIFT_SPECTRUM_ZH.md) | 所有单位方向的 $V S_b(\xi)/2\ge .0796/(1+(\xi/.614)^2)$ | 同篇可用两条自相关恢复平均隐流 |

## 3. 固定深负点，若仍消磁必须同时付出哪些代价

记 $u=\partial(-L)^{-1}f,\ \chi T_q=E\|u\|^2$，$T_q$ 保留真实协方差符号。[全窗有号界](../joint_flow/CENTERED_ZH.md)使用真实得分两次平移、径向恒等式和全 Fisher 迹，在[混合梯度配方](../joint_flow/MIXED_ZH.md)上给出
$$
 R_a R_F\ge (.0105+\omega B_*)R_F^2-\omega\chi T_q+hR_F .
$$
各行的 $\omega>0,h<0$ 仅依赖参数。以下每列按各自的条件读取。

| $\beta$ | 时钟比上限 $B_*$ | 抵消所需时钟比下极限大于 | 预测值平均绝对偏差下极限大于 | 两项损失之和下极限大于 |
|---|---:|---:|---:|---:|
| .234 | 4 | 4.16 | 2.94 | .5104 |
| .15625 | 8 | 8.36 | 5.91 | .6550 |

- 前两列时钟比指 $\chi T_q/R_F^2$。若 $|R_F|\to\infty$ 且该比值的上极限不超过 $B_*$，则 $\liminf R_a/R_F\ge .0105$。若 $|R_F|\to\infty$ 而 $R_a/R_F\to0$，下极限必须超过下一列。更强的[末态分组检验](BACKWARD_ZH.md)允许总时钟比发散，依据是[重加权证明](TILT_ZH.md)。
- 预测列假设 $\chi\to\infty,\ \liminf R_F/\chi\ge1,\ R_a=o(\chi)$，量为 $\inf_b E|(-L)^{-1}(f/s)/\chi-b|$。见[真实预测分层](LEVELS_ZH.md)、[最优常数](../joint_flow/LEVEL_SHARP_ZH.md)、[秩改进](../joint_flow/RANK_ZH.md)与[端点](../joint_flow/ENDPOINT_ZH.md)。
- 最后一列只假设 $\chi\to\infty,\ \limsup R_a/\chi\le0$。量为零模电流时钟 $J$ 加 $1-1/S_{\rm sym}$，其中 $S_{\rm sym}=V E[f(-L_s)^{-1} f]/\chi^2$。见[角度界](ANGLE_CLOCK_ZH.md)、[严格余量](../joint_flux/STRICT_LOSSES_ZH.md)、[平移联合式](../joint_flow/JOINT_ANGLE_ZH.md)与[滤波电流](../joint_flux/FILTERED_CURRENT_ZH.md)。这是必要条件，尚未测得这些实际值。

## 4. 接续主线 R123 的真实跨尺度耦合

[短边对易子与加权得分](LOW_HIGH_ZH.md)给 $E\|j_H\|^2\ge c a^2 R^{-2}E\|P_L X\|^2\ge c' a^2R^{-5}$。相对于 R123 的条件标度下界提高两个盒长幂，并去掉低壳四阶标度假设。若另有 $R\asymp\xi$ 和最低非零壳热标度，按关联时空单元计算的下界为 $c a^2\xi^{z-\eta}$。这是对含最低壳耦合的高模电流平方的下界，尚未扣除常规背景，不能当作奇异熵产生或静态响应的结论。[短边复算](check_low_high.py)只核查格点几何和幂次。

## 5. 复核顺序与限制

[固定盒矩规划](MOMENTS_ZH.md)、[精确区间计算](INTERVAL_ZH.md)及[R116 投影恢复](../joint_flux/R116_GRAM_ZH.md)给出只用生成元和静态矩的逐盒收敛途径，未得到统一的可用阶数。[全时矩误差](../joint_ward/TIME_POLY_ZH.md)能控制谱积分，不能直接控制零频点值。[指数窗电流](LAG_CURRENT_ZH.md)、[多窗矩阵](../joint_ward/MEMORY_MATRIX_ZH.md)、[离散滞后](../joint_ward/GRID_ZH.md)及[长波调制](../joint_ward/MODULATION_ZH.md)给出额外检验，均需按自己的窗和条件解释。

从仓库根目录运行 python3 -B final_20261231/ANALYTIC_ASSIST/replay.py。复算覆盖 20 份输入哈希和 80 组确定性检查。脚本复核代数、常数和已归档回执，不替代解析证明审阅或真实临界数据。原问题仍缺固定负质量的体积一致判定、两相机临界指数及 $Jp$ 对 $J^2$ 的主导性。

