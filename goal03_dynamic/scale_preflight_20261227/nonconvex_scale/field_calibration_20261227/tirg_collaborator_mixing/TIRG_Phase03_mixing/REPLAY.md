# 复算与来源

全部脚本只读现有证书、计算代数表或作解析校准。未增加物理轨迹。确认集不在本包。

## 运行

在本目录下的 Linux x86-64 环境，保留 Python 与编译器断言。Python 3.11 以上，标准库和 mpmath 用于快检。重建 Wick 表还需要 NumPy、g++ 和约 1 GB 可用临时空间。机器应支持 128 位整数。二进制临时表只在本机生成和读取。浮点选参需另装 SciPy，验证已存试探时不需要它。

~~~bash
python3 -B verify.py
python3 -B verify.py --grid
python3 -B verify.py --wick
python3 -B verify.py --all
~~~

快检核对文件散列，重放十项对照。--grid 加入协作者冻结节点与矩阵回执，--wick 加入五阶全回乘、高阶桶及单点诊断，--all 合并全部。全回乘在新临时目录内编译，运行时间依机器而定。主验证不依赖数值求解器成功收敛。不要用 -O 关闭 Python 断言。高斯校准文本由 mpmath 区间输出，若跨版本仅末位或显示格式不同，需要区分显示差异与有理数证书不匹配。

## 证据层次

- main/price.json 为预存整数试探回代，十二列依次见 main/systemp.py 中的 names。main/trial.gz 含 11593 个含常数的低阶位置，随后为五个只生成标记腿源的占位，顺序从 −5 到 −1。每项除以 10 的 14 次方。主源系数在 main/check.py 中另加。仅想重提议时，在干净目录运行 systemp.py init、编译并运行 make.cpp、运行 systemp.py，把 guess.npy 乘上述分母并就近取整。二范与常数最终断言只以整数回乘为准。
- main/transfer.json 和 rg/transfer_check.txt 分别用指数差与齐次多项式级数重建同一时距。main/factor.json 单独核算断开乘积，C5 为五点连通量。它使用第一套较宽的 M 界。分列结果不可相加。
- joint/F.xz、joint/G.xz 是协作提交 50e13b2c0fb185be5e7e0821fdd23cbfb473060d 的 FORM、GRID 分块，分别按文件名升序拼接，与 partner/ARCHIVES.sha256 相符。F 内有 9 阶有理形式、源码、参数、误差表和矩阵摘要。G 内是协作方三网格与验证脚本。相同的有符号源是合并的前提。joint/opt.py 只提议两组参数，joint/shared.py 用分数和整数根核验。联合端点见 joint/result.json。
- local/window.py --separate 使用最初五阶证书和四范尾界，默认使用联合证书和四范、八范两种尾界中较强者。local/fields.md 与 local/edges.md 是原收据说明。中帧权重与五帧同时限幅须分开。r3/ 约束时间偶符号强度和诊断比值。
- rg/ 给出曲率、分箱与高斯校准。control/ 是含额外颜色的辅助扩散反例及生成元诊断。相关说明中的 PASS 仅指相应代数核查。
- upstream/、base/ 和 partner/ 为冻结依据、既有收据及协作分支历史说明。它们来自不同研究时间，早期资料中的当前最佳数字已被主报告更新。历史脚本可能依赖原始库目录，不属于新验证入口。完整原始开发证据仍以上游提交和冻结复算包为准。没有重建原始 144 频带的全部 31855744 条记录，也没有重做原始概率事件。

## 给协作分支的接口

本次可直接复用的短证书是 main/price.json 内 M 行的 center_up、low_l1、rms6、rms7，加上 joint/beta.json。每侧只须验证一个一元二次式。原带符号矩阵的第一源与新五阶证书必须共同使用真实 M。不要把两个残差当作独立抽样。有限帧距高腿由两种旧均值消元，可直接替换旧的单高腿绝对传播费。上游完整的另一提交为 94ecc4c3c5a873cb8700468b95049cd94d91d687，已核对存在。

下一项有判别力的理论目标是对同一临界族获得 main/boxes.md 式 (4) 中三个标准化事件概率差的上下比较。即便固定窗口下的投影占优，也要单独排查更强方向是否随尺度转动。
