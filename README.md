# TIRG · 从有限观测理解耗散与时间方向

**一批记录如果正读倒读完全同律，还能测出系统每秒产生多少熵吗？**

在原旋转四次场 M2 中可以。同一根固定轴拍到的平稳影片在统计上完全可逆。对任意固定非零驱动和充分短的帧距，准确匹配全场三帧联合律的任何全偶、平稳、无记忆读出的 Markov 解释，都必须承担至少随体积线性增长的总耗散。在指定模型类中还可以定量恢复耗散。

## 2027 年 1 月 1 日 · 同机开停与独立扭矩盲验

实机的方向与转速都能准确判别，相同运动摘要下的直流功率仍可相差 4.74 倍。风洞的两批保留记录显示，每转可见脉冲数在四个与三个之间有差异。按间隔判断可修复固定除数带来的误差，与同位串频谱的功率达标记录逐条相同。尚未证明存在新的耗散机制。

[实验总览、冻结记录与复算](research_2027/steady_switch/README.md) · [风洞开关与选点](research_2027/steady_switch/T4_RESULT_ZH.md) · [跨月核验](research_2027/steady_switch/REMAINDER_RESULT_ZH.md) · [电流与转速的作用](research_2027/steady_switch/ABLATION_ZH.md)

## 2027 年 1 月 1 日 · 理论修订与保留样本确认

**新的整段马达影片通过了冻结检验。** 三个时刻的全部两帧经验分布可以由同一连续时间平衡模型精确复现。完整三帧到全偶平衡模型的最小总变差距离为 4.8188%。在另一个隐藏标签的光阱实验中，固定零伏中心使新确认批从 58/63 提高到 62/63，与频谱基准持平。周期报警本身不能证明耗散。

- [本轮总览、预言顺序和复算](research_2027/blind_revision/README.md) · [第三批确认](research_2027/blind_revision/ZERO_RESULT_ZH.md) · [马达整段检验](research_2027/blind_revision/MOVIE_RESULT_ZH.md) · [热平衡反例](research_2027/blind_revision/LIMIT_ZH.md)
- [查新更正](research_2027/blind_revision/PRIOR_ZH.md)。已读到 Zhang 的总体三帧最小代价原文，相关现象已有先例，投稿边界相应收窄。

## 2027 年 1 月 1 日 · 独立实验留盲检验

**独立马达的整段预言失败，局部模型判别成立。** 同一台马达的七个十秒窗口中，每窗都能用一个全偶平衡模型把指定三时刻的三张配对表拟合到 TV 误差小于 0.063%。保留完整三帧频数，最低拟合误差却都超过 7.12%。距离是开封后的经验比较。未知的制备变化、读出记忆和慢惯性仍限制物理解读。

- [实验总览、冻结预言与复算](research_2027/experimental_test/README.md) · [精确距离证书](research_2027/experimental_test/DISTANCE_ZH.md) · [换时距的反向比较](research_2027/experimental_test/OTHER_LAGS_ZH.md) · [允许反演奇变量的负谱界](research_2027/experimental_test/EXP_BOUND_ZH.md)

## 2027 年 1 月 1 日 · 三帧反向审查

**逐站匹配和全场联合匹配可以相差一个体积因子。** 在固定非零驱动、充分小的固定帧距及严格正的独立高斯读出噪声下，精确匹配任意 $s$ 个站点的三帧联合分布，最低单步隐 KL 与 $s$ 同阶。即便保留真实相互作用造成的每站三帧统计，若只逐站检验，所有站点合计仍可由常数代价解释。要求全场联合分布时原定理的线性下界通过了项目内复核。

- [反例、任意观测子集、精度与共同波动、复算入口](research_2027/three_frame_audit/README.md)
- [逐引理反向审查](research_2027/three_frame_audit/AUDIT_ZH.md) · [精确逐站反例](research_2027/three_frame_audit/SUBSETS_ZH.md) · [查新与投稿判断](research_2027/three_frame_audit/LITERATURE_ZH.md)
- [保持原截幅和帧距的 A、C 证明](research_2027/three_frame_audit/CLIP2_ZH.md) · [B 组原条件证明](research_2027/three_frame_audit/B_ENDPOINTS_ZH.md)
- [单步采样费用与完整路径率的区别](research_2027/three_frame_audit/EMBEDDING_ZH.md) · [允许拟合误差后的联合上下界](research_2027/three_frame_audit/TRADEOFF_ZH.md)

## 固定轴和双轴的早期结果

- [固定轴、112 条模拟轨迹与复算入口](research_2027/fixed_axis/README.md)
- [三帧下界的证明与物理反演前提](research_2027/fixed_axis/THREE_FRAMES_ZH.md) · [单轴面积公式](research_2027/fixed_axis/AREA_ZH.md)
- [九站和三维同静态检验](research_2027/fixed_axis/RESULTS_ZH.md) · [弱驱动和零驱动的采样取舍](research_2027/fixed_axis/CADENCE_ZH.md)
- [此前双轴方案、三维标量场与复算入口](research_2027/observable_arrow/README.md)
- [实际倒放 32 部连续录像](research_2027/observable_arrow/MOVIE_RESULT_ZH.md) · [所有影片的图](research_2027/observable_arrow/movie.svg)
- [任意正时间窗的反演](research_2027/observable_arrow/RATIO_ZH.md) · [两种方法的同批盲测](research_2027/observable_arrow/RATIO_RESULT_ZH.md)
- [整批一位标定](research_2027/observable_arrow/BATCH_ZH.md) · [三维标量场的双点读法](research_2027/observable_arrow/LOCAL_ZH.md)
- [可解模型的样本成本](research_2027/observable_arrow/POOLED_ZH.md) · [相互作用生成元检查](research_2027/observable_arrow/NONLINEAR_ZH.md)

## 研究状态

2027 年 1 月 1 日，本协作分支停止用旧路线图和 Gate D 安排研究。移动临界点及不同临界指数仍未判定。保留原始资料与裁决，未动用确认集。以下均为历史资料。

- [年终研究交接](https://github.com/starpacker/TIRG/blob/9d95687a538293ae51cdd1ea1bcab27d576c8dd6/final_20261231/FINAL_HANDOFF_ZH.md) · [深负质量后续核验](research_2027/growth_0101/README.md)
- [原路线图](TIRG_ROADMAP.md) · [原仓库说明及复现命令](https://github.com/starpacker/TIRG/blob/8aa21f84df40de903f0e8857e77be215cd322607/README.md) · [原归档](archive/) · [页面索引](pages/README.md)

根目录 SHA256SUMS 为旧归档的文件清单，已更新两个当前入口的摘要。新研究目录有独立的校验清单和程序。
