# TIRG · 2027 年 1 月 1 日 · 两个深负质量点的体积增长

**Gate D 仍未通过，移动临界点的存在性未定。** 这轮可以直接判定两件事。第一，真实连续稳态中，单删零模或同时删去七个长波坐标，额外的短时方向信息都严格为正。第二，原 R5 开发档的两个深点都不能把所存样本矩直接当作精确稳态矩。后者会对同一个快照预测方差给出互相矛盾的上下界。

接续[年末交接第 3.3 节](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/FINAL_HANDOFF_ZH.md)和[上一轮原始双帧定理](../collective_0101/analysis/RAW_ZH.md)。原三维 M1，零外场，固定物理驱动 $a=.18\sqrt3$，尖球截止，$V=R^3,\ D=1/V,\ \beta=-\tau$。本轮只使用独立协作分支，没有新增原模型积分、读取 R6 或确认集，也没有改动五帧验收。

## 1. 最快可复核的裁决

[单帧兼容性证明和原始表](archive/SECANT_ZH.md)只用五个同帧标量。设 $q$ 为空间平均，$Y=X-q$，$m=Eq$。把真实零模漂移精确写成 $b_q=F(Y)-\lambda(q-m)$。稳态下同一个物理噪声、非线性恢复力和主动反馈给出
$$
 V E[\lambda(q-m)^2]-1=V E[(q-m)F(Y)] .
$$
等式右边由 $Y$ 能预测多少零模决定。用这个关系给预测方差做下界，再用原场热噪声给不可预测方差做下界。若把 R5 细步长原始样本矩直接作为总体输入，会得到

|$\tau$|要求 $P_{\{0\}}^{\rm snap}$ 大于|同时要求小于|结果|
|---|---:|---:|---|
|−.15625|5.1495|2.5848|无解|
|−.234|3.3239|1.8345|无解|

这两个数值矛盾有[有理数核验](archive/certify_secant.py)。它们检验的是经验矩作为精确输入的可行性，不能排除平稳过程产生这样的有限样本。粗步长也出现矛盾。

[原样本复算](archive/RESULT_ZH.md)的零模易感度从 R4 到 R5 分别增加 21.3% 和 20.2%。[整链与逐帧敏感性](archive/BALANCE_ZH.md)表明，没有任何非负整链权重可以恢复最基本的两条稳态平衡。允许逐帧重新赋权，在七条真实生成元约束下取最小相对熵改动，零模权重总变差仅 2.8% 至 4.8%，两个比值便成为 0.9735 和 0.9963。调权使用了被删坐标，仅用于检验稳健性。原始上升和调权后的微降都不能确定热力学趋势。

## 2. 真稳态中实际得到了什么

令 $x$ 是被删块，$Y$ 是剩余场。写 $\chi_B=V E\|x-Ex\|^2$，$P_B=V E\|E[x\mid Y]-Ex\|^2$，$H_B=\chi_B-P_B$。$\Delta_B$ 在同一个盒上比较 $(X_0,Y_{\pm h})$ 与 $(Y_0,Y_{\pm h})$ 的正反 KL，取差再除以 $h$，最后 $h\downarrow0$。这个定义不等于固定帧距、同预算的两台相机。

|删除范围|两个深点的直接下界|体积上界，常数可随行变化|
|---|---|---|
|只删零模|[连续性方程](analysis/ZERO_CURL_ZH.md)给 $\Delta_B\ge c a^2 V^{-5}$|两点均有 $\Delta_B\le C\chi_B\le C'(1+V^{1/5}P_B^{4/5})$|
|删任一轴的第一壳共轭对|[混合旋度](analysis/CURL_ZH.md)给 $\Delta_B\ge c a^2/R^2$|第二点有[共轭对幂界](phases/PAIR_FRAME_ZH.md)|
|同时删零模和整个第一壳|[混合旋度](analysis/CURL_ZH.md)给 $\Delta_B\ge c a^2/R^2$|第一点有与单零模相同的幂界。第二点有[整块对数界](phases/LOG_ZH.md)，$\chi_B\le CV/\sqrt{\log(2+V/(1+P_B))}$|

证明幂界可按[大幅反馈](analysis/PATCH_ZH.md)、[零模](analysis/GROWTH_ZH.md)或[七模](phases/SEVEN_ZH.md)、[最终四分之五幂](gradient/NOLOG_ZH.md)阅读。[联合界](gradient/JOINT_ZH.md)给 $c\le P_B+\Delta_B\asymp\chi_B$。第二点逐对删除会额外看到其余被删坐标，不可替换成七维联合预测。该点七维固定方向已覆盖[幅度至 5/8 的真实割线](phases/RADIAL_ZH.md)，仍有球外方差和时变方向问题。

## 3. 还需区分的两种物理来源

[固定时长界](hidden/LINEAR_ZH.md)与[频带证明](hidden/BAND_ZH.md)表明，在两个深点，若零模归一时间谱集中于零频且 $\chi\to\infty$，则 $P/\chi\to1,\ \Delta/\chi\to0$。临界慢峰完全可以由同帧可预测部分承担，排除隐藏方向增量的增长仍然不够。[有号频带公式](gradient/ANNULUS_ZH.md)还给出预测份额很小时真实高频带的主阶系数。

对整块，[仅用剩余场读出](hidden/VISIBLE_ZH.md)、[过去和未来的有号差](hidden/RETURN_ZH.md)及[主阶校准](hidden/CALIBRATE_ZH.md)给出不读取被删块的总体表达式。原档只存部分低模和标量，无法实施需要完整剩余场的连续时间校准。[静态七维上包](archive/SEVEN_ZH.md)可直接代入旧档，结果很宽。

**仍没有证明任一深点的 $P_B,\Delta_B$ 同时一致有界，或其中一项确实随体积发散。** 两个固定质量点即使都被排除，也不能跳过质量随体积移动的邻域。若出现静态发散，还要区分相共存与连续临界慢化，并独立验证原 Gate D 的物理时钟、奇异 EPR、两台相机指数和主导项。

## 4. 复核

本目录下的 27 个 check 脚本用 Python 3、NumPy、SciPy、SymPy 及支持 OpenMP 的 g++。它们检查代数、傅里叶归一、估计器、区间和整数不等式。解析证明仍需独立审读。全部可在没有私有档的情况下运行。

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
for f in analysis/check_*.py archive/check_*.py gradient/check_*.py hidden/check_*.py phases/check_*.py
do
  python3 -B "$f"
done
```

授权持有两份开发档时，可再运行下面的复算。参见[口径](archive/SCOPE_ZH.md)和[文件名及哈希](archive/replay.py)。归档只含脚本和汇总。不同线性代数库的浮点输出末位可能略有不同。

```bash
for task in replay balance seven secant
do
  python3 -B "archive/$task.py" "$INPUT" > "/tmp/tirg-$task.json"
  name="$task"
  if [ "$task" = replay ]; then name=result; fi
  cmp "archive/$name.json" "/tmp/tirg-$task.json"
done
python3 -B archive/certify_secant.py "$INPUT"
```
