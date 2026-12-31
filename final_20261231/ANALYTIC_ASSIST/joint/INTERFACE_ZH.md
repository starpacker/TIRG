# 对原联合响应的有理区间做判定

从本目录运行 python3 -B sign_interval.py，标准输入为一个 JSON 对象。允许只含 lag、只含 power 或同时含两者。两法必须针对同一原盒、同一 $\sigma$、同一时间单位和原稳态。所有方括号输入是闭区间的两个端点，使用整数或精确有理数字符串。小数须放在引号内。脚本拒绝浮点输入、倒置区间及不相容的两组证书。

| 字段 | 含义 |
|---|---|
| lag.V | 物理 $V=R^3$ |
| lag.variance 与 lag.mean | $[s^2_-,s^2_+]$ 和 $[m_-,m_+]$ |
| lag.cov_B_sigma_q | [伸缩判据](DILATION_LAG_ZH.md)的 $\operatorname{Cov}(B_\sigma,q)$ 区间 |
| lag.integral_LB_sigma_f | $[\underline I_H,\overline I_H]$，早时 $LB_\sigma$ 与晚时 $f$ 的有号相关积分，须含求积误差 |
| lag.absolute_tail | $|I-I_H|$ 的非负上界。若上一项已经包围无限窗积分则取 0 |
| power.P_minus 与 power.P_plus | [功率判据](POWER_PAIR_ZH.md)式 (2) 的两条非负零频功率区间，顺序按 $f/\chi-LW$ 和 $f/\chi+LW$ |
| power.mean_shift_over_chi | W 中使用的均值减真实均值再除以 $\chi$ 的区间，精确 m 时填 [0,0] |

输出量是 $6a(R_a+\sigma R_\tau)/\chi$。若同时输入两路，输出严格交集。含零就只报 UNRESOLVED。当前检查器不负责将经验样本升级成总体区间。有限段功率不能直接替代零频功率，单盒符号不能替代临界族的统一正下界。

合成输入和错误拒绝见 [check_sign_interval.py](check_sign_interval.py)，这些数字仅用于测试。
