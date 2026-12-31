# D1 直接判定进展与复核顺序

原 M1 保持零外场、固定物理驱动 $a=.18\sqrt3$、尖球、原噪声和三维。$\beta=-\tau,\ V=R^3$。本轮目标是围绕**真均值**的长波临界性。没有新增物理积分、打开确认集或更改路线图。

**结论为部分排除。** 在 $0\le \beta\le1/800$，已排除非平凡的临界长波涨落。[盒长条件](../moving_static/VOLUME_ZH.md) 可取 $R\ge10^6$，在这些盒内 $V\operatorname{Var}(X_i)<2000$，中心化二范数弛豫率至少 $1/2000$。[显式定量证明](JOINT_WINDOW_ZH.md) 给出了全区间的有理数核验。这个端点是保守保证值，没有定位相变。该窗中，任意低波数带的归一化线性观测有空间白噪声极限，中心化弛豫时间有统一上界。两个深负质量 $\beta=.15625,.234$ 仍未判断。原项目 Gate D 不得据此记为通过。

| 核心问题 | 已证范围与复核入口 |
|---|---|
| 真实稳态有没有整体约束 | [最优熵常数](UNIFORM_ZH.md)、[时空选点](MASK_ZH.md)、[跨参数连续性](../moving_static/CONTINUE_ZH.md) 推出存在固定正宽度的统一窗。原先的对数幂收缩窗随盒长趋零。 |
| 尖球会不会使零模与相邻模的差在大盒留下 | [薄壳及频移](../moving_static/IR_ZH.md) 证明统一窗内 $\xi_R/R\to0$，更一般地，任意趋零波数带上两点谱归一后平坦。 |
| 能否真的取热力学极限 | [无限体积](LIMIT_ZH.md) 证明从零初态出发、固定时长时在全窗的局部极限唯一。统一窗内，真稳态的局部极限也唯一，且与先扩大体积、后等到稳态一致。 |
| 更高阶涨落能否隐藏移动临界点 | [联合长波极限](WHITE_ZH.md) 证明在统一窗的真稳态中，任意固定数目的低频线性读出联合趋于 Gaussian，允许每个读出混合发散数目的模。发散时间间隔下不同组的极限相互独立。 |

## 显式界的复核顺序

按[显式定量版](../moving_static/EXPLICIT_ZH.md)、[参考轨道反馈](FEEDBACK_ZH.md)、[延迟选点](../moving_coercivity/DELAY_ZH.md)、[联合耗散与连续权重](JOINT_WINDOW_ZH.md)顺序复核，区间上端依次为 $1/6000,1/1800,1/1000,1/800$。第三步在条件分部积分之外使用未来标记，将局部四次耗散摊开到较长区间。[格点估计](../moving_static/VOLUME_ZH.md)核验了四版使用的盒长条件。

## 判定边界

[热噪声估计的适用限制](PROBE_LIMIT_ZH.md)给出了一个方法上的必要条件。若保持最后一步各项分开取界，允许任意确定性时空波形并免去选点误差也无法证明两个深负质量点非临界。该限制不决定模型是否临界。

证明中的结构因子为 $S_R(k)=V\operatorname{Var}(X_k)$，零模也减去本盒稳态均值。若二阶矩比值给出实长度，则 $\xi_R/R=\sqrt{S_R(0)/\bar S_1-1}$，其中 $\bar S_1$ 为第一壳平均。Hölder 连续性没有给出频率二阶导数的一致界，不能排除该比值长度单独出现次线性增长。统一窗中即便有这种增长，也不会产生非平凡的临界两点剖面、发散易感度和长波慢化。

在统一窗之外，没有证明零初态到稳态所需时间能对盒长统一。固定时长极限不能用于深负质量的稳态判决。也没有由平均场的符号推断平移后涨落的性质。

## 确定性核验

在本协作目录运行下列命令。脚本只核验指定代数与常数，不能代替对证明的独立审查。

```bash
python moving/check_uniform.py
python moving_static/check_ir.py
python moving_static/check_explicit.py
python moving/check_feedback.py
python moving_coercivity/check_delay.py
python moving/check_joint_window.py
python moving_static/check_volume.py
```
