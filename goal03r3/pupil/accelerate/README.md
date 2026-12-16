# Pupil 的双精度复方向核

[direct.py](direct.py) 提供与 [tilt.Pupil](../tilt.py) 相同的 jet(x,dx) 返回值，另支持调用端提供共享内存。射线输入、频率索引、Wick 表、试探和统计量保持原定义。只加速静态多项式系数，未调用物理模拟、旗标采样或确认数据。

## 调用

在 pupil 目录运行的驱动脚本中，限定一个 GPU 进程。建议在该进程函数内部导入和初始化一次，CPU 后处理 worker 直接用 tilt.Pupil。

```python
from accelerate.direct import Pupil
env = Pupil()
data, terms, G = env.jet(x, dx)
```

x 和 dx 是形状 (n,248) 的 numpy.complex128。前 123 个分量是基底场，然后是 123 维积分创新和两个辅助标量，第二个标量参与秩一校正。返回主槽 (n,55,19)、轨道 (n,276,43) 和实中心梯度的满共轭坐标 (n,123)。缺省 keep=210。省略 dx 时直接使用原 CPU 路径，沿用 n 为四的倍数的限制。并行代码只在 GPU 进程内部加载此模块，在 Windows spawn 下避免顶层导入导致每个 worker 都创建 CUDA 上下文。

若用预分配输出

```python
buf = np.empty((n, env.gpu.width), dtype=np.complex128)
data, terms, G = env.gpu.into(x, dx, buf)
```

buf 必须可写、C 连续，且与两个输入不重叠。默认宽度 13036，约每点 204 KiB。GPU 进程完成此调用后，CPU 可直接读同一共享地址的 numpy 视图，不需要加载 CuPy。

```python
data = buf[:, :1045].reshape(n, 55, 19)
terms = buf[:, 1168:].reshape(n, -1, 43)
G = buf[:, 1045:1168]
```

每次输出视图依附 buf。等 CPU 消费完该槽后再复用。若直接调用 env.jet 则每次自动创建独立数组。实例多次调用共享工作区，仅用于同一线程依次执行。输入建议每块 32 或 64 行，大块自动分为 32 行的小块。只有最后一块不满 32 行时闲置线程计算废弃值，不影响有效线程。子进程间只传共享内存槽号、有效行数和完成信号。

## 加载和算法

已测试的 Windows 环境使用 [device.py](../../../research051/device.py) 装载 %TEMP%/tirg_static_cuda 内的 CuPy、nvidia/*/bin 及 cuda_runtime。只需 CUDA 驱动、CuPy 和 NVRTC，不用 cuBLAS。底层 tilt.Pupil 仍需 %TEMP%/tirg22zig/ziglang/zig.exe 或 CC 指定的兼容 C++17 编译器。首次启动会编译 CUDA 内核及原 CPU 比较库。CPU 比较库失效时不应跳过复核。CuPy 的首次 JIT 会慢于热运行。

[jets.cu](jets.cu) 按动量和稳定排序 7626 个输入对，组内仍按原循环顺序累加。每一批用固定 32 行作为 warp 中相互独立的双精度坐标，不做跨行归约。乘法保留 holomorphic 线性反号下标，不调用 complex conjugate。轨道矩阵与各乘积的卷积阶数沿用原实现。[mom.cu](mom.cu) 按输出阶数并行，同阶卷积加法保留原索引递增顺序。关闭融合乘加，使用精确除法和平方根。最后在设备端使用 32×33 的 shared memory 转置并写回。CPU 仍负责 products 和保护费用。

## 试算和复核

在仓库根目录执行

    python -X utf8 -B goal03r3/pupil/accelerate/direct.py 8

只使用原 tilt.test 的 pilot 种子 15746815，首批实方向，随后全复方向。与 tilt.Pupil.jet 同输入逐项核对。2026-12-16，本机 RTX 3050、WDDM、驱动 596.71，设备工作池 62.08 MiB，不含驱动上下文。12 批 480 点，合计 6,257,280 个 complex128，三个输出的最大绝对误差均为 0，按 uint64 逐位比较也没有差异。记录如下，时间为毫秒每点，含 GPU 输入输出传输，不含随机点生成、编译和 CPU 后处理。首批另含转置核冷编译。

|批大小|GPU|CPU|
|---|---:|---:|
|32 首批|10.8901|8.9906|
|4|6.1000|9.1666|
|60|.9159|8.1407|
|128|.8902|14.2146|
|32|1.1574|15.9530|
|32|.8727|9.7004|
|32|.8192|8.6682|
|32|.8810|7.9770|
|32|.8536|17.2125|
|32|.8003|24.5110|
|32|.9229|18.9938|
|32|.7898|7.6216|
|最后八批中位数|.8632|12.8267|

[gpujet.py](gpujet.py) 也可独立运行，使用同一组核和 CPU 转置，在先前的 32 行试验耗时约 1.19 ms/点。[profile_gpu.py](profile_gpu.py) 只用于计时。上述一致性只覆盖列明的试算，无法保证其他硬件或全部输入位同，也未证明真实浮点误差小于任意统计保护预算。切换主机、编译器或 CPU 基准后应重新做逐项对比。
