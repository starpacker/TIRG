# 冻结 05 的输入格式修正

[原方案](BEARING_FREEZE_ZH.md)在 NPY 的一维断言处停止，没有执行统计。已读到的 1、2、4 号头均为二维、行优先、两列 float64。对 2、4 号前 10000 行仅判断哪个字段满足时钟，第一列步长为 4 µs，第二列不满足。依据目录名称与[作者角度代码](https://github.com/Mriv31/gold-nanorod-polarization-analysis/blob/282fe4056109546413a07ad8cc6256d8ed3a0ef3/src/preprocessing_and_angle_extraction.py)，使用第二列为方位角。保留一维选项，二维必须为时间与相位两列，对全使用段核对时钟。相应将下载上限从 64 MiB 增至 128 MiB。仍只分析最前 750 万个采样时刻，不移动起点、删样、重选记录或改动任何统计量。修正先于计算所有该组目标数值。
