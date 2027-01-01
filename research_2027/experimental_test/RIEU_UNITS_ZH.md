# Rieu 角度单位的独立复核

**归档的 `phi_unwrapped` 角度按度读取。** 使用 $\cos(2\phi)$ 和 $\sin(2\phi)$ 前应先将存储值乘以 $\pi/180$。四个 DeltaMotAB 马达的 NPY 均为 $N\times2$，第一列时间，第二列相位。`Stuck_Rod.npy` 形状为 $2\times10\,749\,997$，时间和相位各占一行。仅验证单位、布局与原始光学对应，不执行物理假设检验。

## 作者的两个读取函数

数据来源为 [Rieu 等，Zenodo 20088460](https://doi.org/10.5281/zenodo.20088460)。作者 Martin Rieu 的[分析代码](https://github.com/Mriv31/gold-nanorod-polarization-analysis/tree/282fe4056109546413a07ad8cc6256d8ed3a0ef3)给出直接依据。

- [analysis_kimograph_dynamics.py](https://github.com/Mriv31/gold-nanorod-polarization-analysis/blob/282fe4056109546413a07ad8cc6256d8ed3a0ef3/src/analysis_kimograph_dynamics.py#L29-L98) 读取两种布局后，在返回时显式将相位除以 180 再乘 $\pi$。
- [analysis_motor_segment_transitions.py](https://github.com/Mriv31/gold-nanorod-polarization-analysis/blob/282fe4056109546413a07ad8cc6256d8ed3a0ef3/src/analysis_motor_segment_transitions.py#L48-L103) 对有无步进过滤文件两条路径均这样转换。
- [preprocessing_and_angle_extraction.py](https://github.com/Mriv31/gold-nanorod-polarization-analysis/blob/282fe4056109546413a07ad8cc6256d8ed3a0ef3/src/preprocessing_and_angle_extraction.py) 从四通道计算的中间角则是弧度。脚本没有把这一中间量原样写入归档文件的步骤。不能用函数内部的弧度约定代替文件单位。

## 原始 TDMS 复算

四条记录各取前 2,000,000 个归档样本，即各约 8 秒。按归档首时间戳和 4 微秒步长对齐。第一条从原始样本 1 开始，其余从样本 0 开始。由原始四路 APD、电压校准和同名 `_cor.npy` 计算角度。通道依次为 90、45、135、0 度，按作者光学逆矩阵的 0、90、45、135 度顺序重排。采用

$$
 \phi=\operatorname{unwrap}_{\pi}\left[\tfrac12\operatorname{atan2}
 (I_{45}-I_{135},I_0-I_{90})\right].
$$

下表对照未拟合的原始重建角与归档值 $y$。跨度比为 $\operatorname{range}(y)/\operatorname{range}(\phi)$，增量比是同样的逐帧差分均方根之比。轴向误差按周期 $\pi$ 折回后取均方根，单位为弧度。这里采用先校正四通道增益再应用光学矩阵的顺序，也独立复算了作者示例中先矩阵后增益的顺序，两种顺序对单位判断一致。

| 记录 | 跨度比 | 增量比 | 增量相关 | 按度转换后误差 | 直接当弧度误差 |
|---|---:|---:|---:|---:|---:|
| Motor1 | 58.580 | 54.805 | 0.9902 | 0.0430 | 0.9069 |
| Motor2 | 59.673 | 58.280 | 0.9661 | 0.0743 | 0.9072 |
| Motor3 | 58.027 | 59.729 | 0.9736 | 0.0509 | 0.9065 |
| Motor4 | 52.426 | 52.166 | 0.9993 | 0.3346 | 0.9071 |

比例与每弧度约 57.296 度的量级一致。另一个独立检查是对 $\pi$ 周期连续展开，正常相邻弧度差至多 $\pi/2$。若直接将列值视为弧度，每条马达在上述前缀中都有超过 75 万个差分违反该约束。按度转换后四条均无违反。其最大原始步差在 13.66 至 20.95 度间。`Stuck_Rod` 的 200 万个相位样本亦有 243265 个原始差分超过 $\pi/2$，但最大值仅为 5.6545 度。

## 为什么不能声称原始数据逐点完全复原

单纯换单位后仍有系统偏差，尤其 Motor4 的直接重建与归档之间约有 19.17 度均方根误差。作者另一个公开工具 [PyQtRod 的 ni_file.py](https://github.com/Mriv31/pyqtrod/blob/5068b2aeec79a643e77bcad0f1d509dcbf164082/src/pyqtrod/ni_file.py#L322-L433) 支持额外的相位线性化映射。未确认本归档的具体生成版本和映射来源。

仅作对应关系诊断，按各条记录的偶数下标样本拟合 $\phi\mapsto y$ 的一维线性插值，在奇数下标且处于拟合覆盖范围的点上复核，不作外推。先增益后矩阵时，四条各覆盖至少 999997 个点，绝对误差中位数均低于 $3\times10^{-11}$ 度。先矩阵后增益时，该诊断结果明显较差。进一步只以 Motor1 的偶数样本建立映射，可以复算 Motor3 处于覆盖范围的 801584 个奇数样本，绝对误差中位数约 $3.22\times10^{-10}$ 度，最大 0.00135 度。反向则覆盖 988142 个点，最大误差 0.00268 度。这个后验诊断支持存在额外的确定性角度校正，不能单独用来确定单位，也不代表其他记录共享同一校正。

原始目录没有发现同名 `Stuck_Rod.tdms`。另行检查 `fixed_rods/1..6.tdms` 各自起始 20000 个样本及 0、1、2 点偏移，均未对上该记录，不能据此认定其原始文件或排除从其他时段截取。其单位依据为作者读取函数和上述步差约束。

## 复算

使用 NumPy 与 npTDMS 1.14.0，运行

```bash
OPENBLAS_NUM_THREADS=1 python rieu_units.py --data data --verify-source --screen-fixed > rieu_units.json
```

脚本优先读取现存 `central.dir`、`*.npy30`。缺少这些文件时会向同一 Zenodo ZIP64 请求相应范围。各马达的 TDMS 成员从局部头部取 16 MiB 压缩前缀，仅解读其中完整的 TDMS 段，校正数组完整解压并核 CRC。可选的六个固定杆前缀只有 256 KiB，npTDMS 对各自末尾不完整段会报截短警告，只取足够靠前的数据作对应关系检查。源代码按固定版本 SHA256 复核，不运行远端代码。原始记录和相位阵列只核实已使用前缀，对整条成员不作 CRC 声明。输出文件列明哈希、覆盖量和两种处理顺序的数值差异。重建依据 Martin Rieu、University of Oxford、Richard M. Berry 的公开分析代码，按其 CC BY 4.0 署名，复算中另加入了两种处理顺序、单位对照和插值诊断。
