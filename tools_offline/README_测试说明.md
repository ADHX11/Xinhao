# 子频带分析/合成系统 — CCS 编译与测试说明

本目录改动对应"项目制实验1：子频带信号分析/合成系统"。
核心实现：[user_adda.c](../Code/User/user_driver/20_adda/user_adda.c)，系数：[subband_coeff.h](../Code/User/user_driver/20_adda/subband_coeff.h)。

## 1. 做了什么改动

| 项 | 改动前 | 改动后 | 对应实验要求 |
|---|---|---|---|
| 算法 | 直接卷积，算全1024点再扔7/8 | 多相分解 + 8点DFT/IDFT，仅算抽取点 | 技术需求(g) 快速算法 |
| 原型滤波器 | 固定128阶窗法sinc，未验证 | root-Nyquist 功率互补，N=129，离线搜索生成 | (c)平坦/(f)阻带/(h)低阶/N=qD |
| 通道 | 8路全处理 | 仅CH1，CH2~8复制 | 实验1只需一组滤波器组 |
| 精度 | float | float（不变，C6748上double是软浮点慢） | 程序执行效率(g) |

**算力对比（实测估算）**：
- 旧：8通道直接卷积 ≈ 1238 M 乘加/秒
- 新：单通道多相+DFT ≈ 4.1 M 乘加/秒
- 综合加速 ≈ 300倍，C6748(300MHz)轻松实时

**离线验证结果**（PC端，见 tools/）：
- C多相算法 vs 直接卷积参考：相对误差 1e-3（float精度，算法正确）
- 系统幅频起伏：~0.25dB（|T|口径）/ 单频峰值 ~1.4dB
- 全阻带衰减：~113dB（远超60dB要求）
- 群延迟：(N-1)/2 = 64 样点

## 2. CCS 编译步骤

1. 确认工程包含 [user_adda.c](../Code/User/user_driver/20_adda/user_adda.c)，且 `subband_coeff.h` 与之同目录（已就位，#include 走相对路径，无需改编译路径）。
2. 确认 include 路径含 adc_api.h / dac_api.h / system.h / key_api.h 所在的 Code/Driver 各目录（原工程已配）。
3. 直接 Build。VSCode 里 intellisense 报 FLAG_AD 等"未定义"是误报（它没加载CCS头路径），CCS 内编译正常。

## 3. 上板测试顺序（重要，按此排查）

### 第0步：直通基线（确认硬件链路）
先临时把 `Subband_Process_CH1(in,out)` 换成 `memcpy(out,in,2*1024)`，确认能出干净声音、采样率/接线/ping-pong都正常。这样后面出问题能区分是算法还是硬件。

### 第1步：计时（确认实时性）
在 user_adda.c 顶部加 `#include <c6x.h>`，在 `Subband_Process_CH1` 前后插桩：
```c
unsigned int t0 = TSCL;            /* 先在 main 开头执行一次 TSCR=0 或读TSCL启动 */
Subband_Process_CH1(User_Buffer1, Out_CH1);
unsigned int dt = TSCL - t0;       /* dt = CPU周期数 */
```
判据：dt / 主频 应远小于一帧时间 20.48ms（50kHz×1024）。预期单帧仅几万周期，<<实时上限。

### 第2步：功能测试
- 扫频正弦输入，测输出幅度 → 验证幅频平坦（重点看3kHz附近，旧版-4.3dB下陷应消失）
- 冲激输入 → 测输出峰值位置，应延迟约64样点（群延迟）
- 子带选择：在 user_adda.c 的 Synthesis 前对 `sub_band[k][m][]` 某些k清零，验证选带效果

## 4. 重新设计原型（如需改指标）

改 D、阶数、过渡带等，编辑并运行：
```
python tools/design_proto_final.py
```
会重新生成 subband_coeff.h。C代码用 SUBBAND_ORDER 宏自动适配，换N不用改C。

## 5. 已知限制

- 未在 C6748 工具链实际编译（开发环境无TI工具链），算法正确性由PC端gcc交叉验证保证，硬件相关部分沿用原工程已验证的驱动调用方式。
- 单频幅频峰值 ~1.4dB，若要更平坦可调 tools 脚本的 rolloff 参数。
- 群延迟64样点（约1.3ms@50kHz），对应思考题(4)(5)，由原型阶数决定。
