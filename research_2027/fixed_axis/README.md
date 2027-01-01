# 看不出影片倒放，仍能排除平衡吗？

**可以。在旋转四次场 M2，把所有探头永久固定在同一根轴上，不再藏起仪器的左右约定。** 真实平稳影片与倒放的完整分布相同，任何等先验判别器最优正确率都是 50%。但只需三个时刻的联合分布，就能迫使所有兼容的全偶 Markov 解释付出耗散。给定 M2 的方程结构，还能通过同一台相机测出每站耗散的大小。

## 两个不同层次的结论

1. **只问能否由平衡解释。** [三帧定理](THREE_FRAMES_ZH.md)允许未知隐状态、未知动力学和未知无记忆读出。任意固定非零驱动、任意有限独立高斯读出噪声，取充分小的固定帧距。匹配一个站点三帧总体分布，迫使总耗散率大于一个正数。匹配全场三帧联合分布，迫使总耗散率至少为 $cN$，$c>0$ 与站点数 $N$ 无关。
2. **问真实值是多少。** [单轴面积公式](AREA_ZH.md)需要已知 M2 模型族、时钟、邻接及噪声标定。借助同轴近邻、等时矩、短时斜率和一条相关曲线的面积，精确辨识 $s_N=2J(U_0/I-D)$。这里不需要知道驱动或势系数。实际估值用多个时差，三个标量的一次记录无法给出精确数值。

第一条的直观原因是，平衡 Markov 系统若给定完整的现在，过去和未来像从同一个起点独立跑出的两次实验。同一种预测在两边的误差乘积平均不能为负。在旋转场里，固定轴没拍到的垂直分量，会把两边的预测误差向相反方向推。两边交换，乘积不变，所以这种证据既能排除平衡，又不透露播放方向。全场下界还需处理站点之间的耦合，证明中通过真路径的空间集中性完成。

**物理反演不可省。** 两分量都按时间偶变量处理，驱动固定。若允许把隐藏的垂直分量视为时间奇变量，原过程就给出零耗散的兼容解释。三帧定理的存在性证明会用到罕见的大振幅读数，不声称小样本中必然可见。没有给出最佳普适下界的精确系数。

## 共 112 条独立初始化的模拟轨迹

[九站环 60 部及三维立方格 28 部](RESULTS_ZH.md)另加[新样本 24 对](CADENCE_ZH.md)，每对取自同一条母记录。各次实验在抽样前分别提交[环方案](PLAN_ZH.md)、[三维方案](CUBE_PLAN_ZH.md)、[延长观测方案](CADENCE_PLAN_ZH.md)。用合成数据，参数对团队公开。没有外部盲验，未接触旧封存确认数据。

- 先前较难的 B 组，单部相对均方根误差 **7.05%**，24 部中 18 部落入真值 ±10%。这次改变了仪器与时长，旧双轴法的结果仍然保留。
- 三维同静态分布，驱动 0.70 和 0.35 分别为 **6.21% 和 20.30%**。弱驱动下，简单的三帧诊断有 2/8 部没给出正号。
- 新弱驱动配对样本中，读数总数固定、观察时间加倍，误差由 **13.96% 降到 8.99%**。零驱动绝对均方根误差从 0.077 升至 0.093。逐部改善只占弱驱动样本的一半。

![各组逐部估计偏差和两种帧距的配对比较](movies.svg)

## 怎样复核

在本目录运行，无需第三方包。实际计算在 V8 JavaScript 环境完成。校验时另用 CommonJS 接口模拟器执行下列三个计算入口，输出与归档逐字节相同。未在独立 Node.js 主机重跑整批模拟。

~~~bash
sha256sum --check SHA256SUMS
node verify.js > /tmp/tirg-summary.json
node cadence_report.js > /tmp/tirg-cadence.json
node plot.js > /tmp/tirg-movies.svg
diff -u summary.json /tmp/tirg-summary.json
diff -u cadence.json /tmp/tirg-cadence.json
diff -u movies.svg /tmp/tirg-movies.svg
~~~

[逐片表](films.csv)、[立方格表](cubes.csv)和[配对表](cadence.csv)以外，原始数百万帧通过脚本、种子与预设参数重建。使用独立临时目录可避免覆盖归档。

~~~bash
work=$(mktemp -d)
cp *.js "$work/"
cd "$work"
node axis.js > films.csv
node cube.js --static > static.json
node cube.js > cubes.csv
node cadence.js > cadence.csv
node verify.js > summary.json
node cadence_report.js > cadence.json
node plot.js > movies.svg
~~~

不同数学库的初等函数可能带来末位浮点差异。独立计算接口与旧结果见[双轴分支](../observable_arrow/README.md)。相关时间与耗散界可对照 [Dechant 等](https://arxiv.org/abs/2303.13038)和 [Di Terlizzi](https://arxiv.org/abs/2502.07540)，反射正性和隐状态解释先例见[三帧定理末节](THREE_FRAMES_ZH.md)。本研究没有声称首次从时间对称统计量推断耗散，也没有解决原三维标量场 M1 的移动临界点问题。
