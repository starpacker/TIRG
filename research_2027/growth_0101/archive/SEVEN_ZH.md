# 静态开发档对七维整块方向增量的上包

在[等时公式](STATIC_BOUNDS_ZH.md)基础上补全七维一同删除时的 $\Delta_B$。$x$ 为零模及完整第一壳，$H$ 是剩余投影。给定同一帧中仅使用 $HX$ 的任意块预测 $\widehat x$，写 $e=x-\widehat x=e_0+d$，其中 $d$ 仅在第一壳。以下 $Y=X-q$ 只去掉零模，用来评估预测误差。$A,C,D_4,G$ 均按此定义。设
$$
 m=\|d\|^2,\quad \ell=2\sum_{j=1}^3|d_j|,\quad J^2=2m/R^2,\quad
 m_4=3m^2-6\sum_{j=1}^3|d_j|^4 ,
$$
其中 $d_j$ 是正轴复系数。按空间角度积分，$\int d^4=m_4$，$\|d\|_\infty\le\ell$，$|\nabla d|\le J$。取
$$
 \gamma=2q+C/A,\quad T=Y^2-A-(C/A)Y,\quad f(z)=z(z-\gamma),\quad
 F=\max_{|z-e_0|\le\ell}|f(z)|,\quad F_1=\max_{|z-e_0|\le\ell}|f'(z)|.
$$
$A=0$ 时约定 $C/A=0$。有 $\|T\|^2=D_4-A^2-C^2/A$。因 $H e=H1=0$，实际的漂移差为
$$
 H[b(X)-b(X-e)]=H\left[
 f(e)Y/6+2a\nabla d\cdot\nabla Y
 +\{(q-e_0)d^2-d^3/3-eT\}/6-a|\nabla d|^2\right].
$$
首两项的和取二范数，平方交叉项由空间分部精确等于
$-a\int Y^2(f'(e)|\nabla d|^2-f(e)d/R^2)/3$。所以整个投影的范数至多
$$
 \begin{aligned}
 W={}&\min\left\{F\sqrt A/6+2aJ\sqrt G,\
 \sqrt{AF^2/36+4a^2J^2G+aA(F_1J^2+F\ell/R^2)/3}\right\}\\
 &+\big[(|e_0|+\ell)\|T\|+|q-e_0|\sqrt{m_4-m^2}
      +\ell\sqrt{m_4}/3\big]/6+aJ\sqrt m/R.
 \end{aligned}
$$
已从 $d^2$ 扣去常数项。设 $L_0=VE e_0^2,\ L_1=VE m,\ r=E\|X\|^2/6-\beta$。分别用零模和第一壳六个实坐标对得分分部，得 $D F_x\ge 1/L_0+36/L_1$。原块漂移的负散度期望为 $7r+54/R^2$，主动部分由完整壳的逐点平方和为常数而消失。$Hb(X-e)$ 仅依赖剩余场。由[真实双帧恒等式](../../collective_0101/analysis/RAW_ZH.md)与条件最优性，对每个固定盒的真实稳态有
$$
 \boxed{\quad \Delta_B\le VE W^2+2(7r+54/R^2-1/L_0-36/L_1).\quad}
$$

## 有限档结果

采用[原检验](RESULT_ZH.md)的七维预测器，留一整链。下表仅是细步长诊断，第二列数值组使用[事后敏感性](BALANCE_ZH.md)的七条约束。

|$\beta$|原样本代入 $R=4\to5$|逐帧调权代入 $R=4\to5$|
|---|---:|---:|
|.15625|35.078 → 45.344|34.645 → 44.272|
|.234|39.242 → 49.658|38.792 → 48.600|

这组上端很宽。两个盒子在两个质量点都允许增量维持常数，且样本代入不保证覆盖真值。仅有单帧标量与部分低模，无法复原完整的 $H b$、条件得分或短时方向率。逐帧调权后零模上端变化很大，整块上端变化小，二者不可互换。

[复算脚本](seven.py)和[输出](seven.json)沿用相同输入校验及 balance.json，运行 `OPENBLAS_NUM_THREADS=1 python3 -B seven.py "$INPUT"`。另有[无数据检查](check_seven_envelope.py)，用 64 个合成带内场，在无混叠网格上直接计算被截断的漂移差。
