# 对照输入的角度标定

按[单位核验承诺](UNIT_AUDIT_ZH.md)，只根据作者代码修正，先推送修正再重新计算。作者 [Fig. 5 的加载器](https://github.com/Mriv31/gold-nanorod-polarization-analysis/blob/282fe4056109546413a07ad8cc6256d8ed3a0ef3/src/analysis_motor_segment_transitions.py#L75-L103) 与 [Fig. 6 的加载器](https://github.com/Mriv31/gold-nanorod-polarization-analysis/blob/282fe4056109546413a07ad8cc6256d8ed3a0ef3/src/analysis_kimograph_dynamics.py#L50-L99) 均明确按度读取存储的 phiu，转为弧度并兼容两种轴顺序。前期核对的是上游提取函数，提取时的弧度不是数组落盘的单位。

[bearing.py](bearing.py) 的五份输入均按度转换。固定金棒核验完整成员 CRC32 ceb811f3 和 SHA-256，再从两行取前 750 万对。四个马达仍核验时间、角度双列前缀。除此以外保持[冻结 05](BEARING_FREEZE_ZH.md)的时段、降采样、统计、阈值和判决。它是开封后依据独立文档所作的输入单位修正，不能重新宣称为从未看过数据。
