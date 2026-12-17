# OpenMRPC

**面向多气隙电阻板室（MRPC）的第一性原理多尺度模拟套件**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language](https://img.shields.io/badge/C%2B%2B17%20%7C%20Python%203-00599C.svg)](#仓库目录结构)
[![AI Ready](https://img.shields.io/badge/AI--Agent%20Ready-AI__MANUAL.md-8A2BE2.svg)](AI_MANUAL.md)
[![Docs](https://img.shields.io/badge/Docs-English%20%7C%20%E4%B8%AD%E6%96%87-brightgreen.svg)](README.md)

**[English](README.md) | [简体中文](README_CN.md) | [零上下文 AI 操作手册](AI_MANUAL.md)**

> **OpenMRPC** 是一套简洁、模块化、面向高计数率与多叠层 MRPC/RPC 定时探测器的第一性原理多尺度模拟框架（围绕 CEE-iTOF 6 气隙与 4-Stack 24 气隙原型探测器构建并完成独立审计与实验对标）。套件完整打通**三大耦合物理尺度**：微观三维自洽雪崩与离子输运、宏观大面积电阻板高计数率电场压降与恢复、以及 45 导体电磁传输线读出与实测非线性 NINO 前端电子学。
>
> **v3.0 重大升级（[`portable/`](portable/)、[`AI_MANUAL.md`](AI_MANUAL.md) 与 [`docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md`](docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md)）**：
> - **Route A 第一性原理物理与数值全线升级（`portable/`，`AGENT_MANIFEST.json` rev. 4，`105` 件全 SHA256 校验）**：
>   - **`avalanche_3d_v3`**：移植 Stage 12B **位精确显式离子漂移优化**（稀疏跨域 `60.51 → 30.55 ms`，与 gold 逐位 SHA `02b6e361…` 一致）；开放可配置代表粒子上限 `--rep-cap`（`2–65536`，Stage 17 `M08` 证实 `2048/4096` 可将稀疏场尖峰压低 5 倍 `14.69 → 2.75 E₀` 并使大簇全数抵达阳极）；明确去物理化 `50M` 活电子上限（`--live-electron-cap`，`NUMERIC_STOP_LIVE_ELECTRON_CAP` 数值护栏而非流光）；修复 Stage 16/17 `M01` 高端权重梯度拓扑口径，并支持可选 `M10_P03` Penning 溯源元数据。
>   - **`signals_v3_4stack`**：扩展至 **11 个命名 Preset**（9 个既有 v2 preset 逐字节兼容 + 新增真实兴森快捷压合板 **`itof_4stack_v12_em6`**（实装 `0.125 mm × 2` Kapton、`IT-180A ε_r=4.39`、`ε_r_glass=6.589`）及束流速度标定批产中位 **`itof_4stack_v12_qc`**（`0.151 mm` 气隙、`0.06 mm/stack` 残余空气、`ε_r=6.348`，锚定 `268` runs `B=0` 束流 `T425=2.6815 ns, v_eff=158.49 mm/ns`））；新增严格 **`1.0×` 单位增益**物理前端 **`usenko2018_u18`**（`v12` 默认）与实测批产 FEE **`itof055_bench_diag`**（`200–2000 fC` 18 档 RK4 误差 `≤ 3.56e-15 ns`，强制显式开启并标注 `diagnostic_only=true` / `<200 fC` 未标定）；便携斜入射角域扩展至 **`0°–45°`**（覆盖约 `97%` 宇宙线，`50°` 严格拒收）。
> - **零外部 C++ 库依赖与 AI 原生**：内置单头文件 PocketFFT；在 `Python 3.6.8+`（`GCC 7.5/8.5`、`Clang 17`）通过全链验证，支持机器可读 JSON CLI、`2.09×` 零风险波形引擎与 `20 ns` Bromwich 有效时间窗。
>
> *（早期的 Garfield++/ROOT 单雪崩模拟代码位于独立旧仓库 [`Yingjie-Zhou/MRPCSim`](https://github.com/Yingjie-Zhou/MRPCSim)，本仓库为全新多尺度架构。）*

---

## 核心能力与三尺度耦合架构

```mermaid
flowchart LR
    A["1. 微观尺度 (micro/)<br/>avalanche_3d_v2 (C++17)<br/>三维自洽雪崩、空间电荷与离子输运<br/>提速 12.1x (PocketFFT)"]
    B["2. 宏观尺度 (macro/)<br/>p2c_large_v3 (C++17 + Python)<br/>200x200 mm 大面积高计数率场压降与恢复<br/>80M MIPs 提速 2.11x (AVX2/512 + FFTW3f)"]
    C["3. 读出尺度 (readout/)<br/>signals_v3_4stack_v3_1 (Python)<br/>4-Stack 45导体 EM/Riegler/MTL、因果铜损、<br/>3D 倾斜径迹与鲁论文非线性 NINO 前端"]
    A -- "三维微观电荷与波形库" --> B
    B -- "局部电场 E(x,y,t) 与<br/>空间电荷演化历史" --> C
    A -- "感应电流波形" --> C
```

| 尺度与目录 | 封版 / 验收引擎标识 | 核心物理与数值方法 | 独立审计基准亮点 | 详细手册 |
| :--- | :--- | :--- | :--- | :--- |
| **[`portable/`](portable/)** *（v3.0 推荐）* | `OpenMRPC v3.0`（`avalanche_3d_v3` + `signals_v3_4stack`, rev. 4） | 通用 x86-64 Linux 自包含套件，**零外部 C++ 库依赖**（内置 PocketFFT），集成位精确离子漂移优化、`--rep-cap`/`--live-electron-cap`、兴森 `itof_4stack_v12_em6` 与束流标定 `itof_4stack_v12_qc`、`1.0×` `usenko2018_u18` 与 `itof055_bench_diag` 诊断、`0°–45°` 斜入射合同与 `2.09×` 零风险引擎 | 端到端 `quickstart` **`29–51 s`**（`GCC 7.5/8.5`、`Clang 17`、`Python 3.6.8+`）；`268` runs 束流标定 **`2.6815 ns` (`158.49 mm/ns`)**；18 档 `ITOF055` RK4 台架误差 **`≤ 3.56e-15 ns`**；`11/11` preset 回环 & `9/9` 旧 preset SHA 零漂移 | [AI_MANUAL.md](AI_MANUAL.md) / [docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md](docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md) |
| **[`micro/`](micro/)** *（v1.0 快照）* | `avalanche_3d_v2` (`v2c`) | 三维耦合电子雪崩 + 空间电荷泊松场 + 有限体积 MUSCL/Strang/中点离子输运（`N=1`），内置单头文件 `PocketFFT` | 实测提速 **`12.12×`**（对比 `v02`）/ **`9.01×`**（对比基准），`max \|ΔQ\| = 0.033%`，`\|ΔR\| = 0.077%` | [docs/MICRO_AVALANCHE.md](docs/MICRO_AVALANCHE.md) |
| **[`macro/`](macro/)** | `p2c_large_v3` (`S2b`) | `200×200 mm` 浮法玻璃 + `1 MΩ/□` 石墨层大面积二维高计数率场压降（`10⁵–10¹⁰ Ω·m`）、束流瞬态与 20 s 撤束恢复、`FFTW3f` Makhoul 变换 | `4×80M` MIPs 实测提速 **`2.112×`**（内存 `-36.8%`、检查点 `-45.8%`，差值 `≤ 0.020 pp / ≤ 0.143 ps`）；定量锁定 **`10⁸ Ω·m`** 最优甜点（`91.05% / 26.71 ps`） | [docs/MACRO_COUNTRATE.md](docs/MACRO_COUNTRATE.md) |
| **[`readout/`](readout/)** *（v1.0 快照）* | `signals_v3_4stack_v3_1` | 4-Stack 24 气隙 5-PCB **45 导体**变分 Galerkin EM + Riegler 石墨屏蔽 + 因果 `35 µm` 铜趋肤阻抗 + 3D 倾斜径迹（`θ ≤ 30°`）+ 鲁佳鸣论文实测非线性 NINO（$Z_{\text{in}}(V;R_{\text{ext}})$、`L_pin/C_pad`、无截断对数 TOT）+ `max_tot` 与自适应分箱 CDF Slewing | 零自由参数复现实测 TDR **`30.8 Ω`**、相速 **`1.581×10⁸ m/s`**、**`200 Ω`** 全局最优（`33.06 ps`）、**`R_ext 28→50 Ω` 恶化 `2.53×`**（`33.06→83.78 ps`）以及 **`max_tot` 优于 `earliest`**（`33.06 vs 34.03 ps`） | [docs/READOUT_4STACK_NINO.md](docs/READOUT_4STACK_NINO.md) |

---

## 代表性物理结果图览

| **Stage 14：`268` runs 束流速度标定与玻璃介电常数反演（`EM6_QC`）** | **Stage 15：全墙 24 块 iTOF 模块普查（`4.165亿` 击中）** |
| :---: | :---: |
| ![Stage 14 束流标定](docs/figures/fig_stage14_beam_velocity_glass_er.png) | ![Stage 15 全墙 24 块普查](docs/figures/fig_stage15_all24_position_flip.png) |
| **Stage 18：批产 FEE `ITOF055` 台架标定与 `V06` 速度尺稳健性** | **Stage 19：四层宇宙线台架与四层混凝土 Geant4/CRY 模拟** |
| ![Stage 18 ITOF055 台架](docs/figures/fig_stage18_itof055_bench_frontend.png) | ![Stage 19 四层宇宙线与楼板](docs/figures/fig_stage19_4layer_cosmic_overburden.png) |
| 斜入射 `0°–30°` 单气隙 3D 雪崩库（`7×1,000`, `1900 V`） | `0°–30°` 4-Stack 24 气隙三臂全波形读出对标（`v3.3`） |
| ![斜入射单气隙 0-30](docs/figures/fig_oblique_single_gap_1900v_0to30deg.png) | ![斜入射多气隙三臂对标](docs/figures/fig_oblique_signals_v3_0to30deg_benchmark.png) |
| **硬件对齐 `v3.2` vs 实验室 4 阻值同口径对标** | **宏观五量级体电阻率标度律（`10⁵–10¹⁰ Ω·m`）** |
| ![Phase 1E 实测对标](docs/figures/fig_phase1e_sim_vs_lab_4r_benchmark.png) | ![五量级标度律](docs/figures/fig_macro_5decade_scaling.png) |
| **`200×200 mm` 大板 `JAM2` 对角束流二维图** | **4-Stack 24 气隙 10 ps 典型多反射波形** |
| ![JAM2 二维图](docs/figures/fig_macro_jam2_2d_maps.png) | ![4-Stack 典型波形](docs/figures/fig_readout_4stack_waveforms.png) |

---

## 仓库目录结构

```text
OpenMRPC/
├── README.md                          # 英文主说明
├── README_CN.md                       # 本文件（简体中文主说明）
├── AI_MANUAL.md                       # 面向零上下文 AI Agent 的根入口手册
├── LICENSE                            # MIT 开源协议
├── portable/                          # v3.0 通用 Linux 泛化自包含套件（105 件，全 SHA256 校验）
│   ├── AI_MANUAL.md                   # 完整 AI 操作手册
│   ├── AGENT_MANIFEST.json            # 机器可读 CLI 与退出码清单（rev. 4）
│   ├── BUNDLE_MANIFEST.json           # 105 件 SHA256 完整性清单（总计 < 5 MB）
│   ├── launch.py                      # 统一入口：doctor | deploy | quickstart | verify | schema | presets
│   ├── avalanche_3d_v3/               # 通用 3D 雪崩套件（位精确离子漂移、--rep-cap、M01/M08）
│   └── signals_v3_4stack/             # 11 Presets（v12_em6/v12_qc）、1.0× U18/ITOF055 诊断、0–45° 斜入射
├── docs/
│   ├── ARCHITECTURE.md                # 三尺度物理耦合、单位与坐标约定、工程不变量
│   ├── ROUTE_A_VALIDATION_AND_BENCHMARKS.md  # Route A Stages 1–19 实测验证、v3.0 升级与边界
│   ├── MICRO_AVALANCHE.md             # micro/ 编译、CLI 与三维雪崩算法手册
│   ├── MACRO_COUNTRATE.md             # macro/ 编译、C ABI、cases.json 与计数率物理手册
│   ├── READOUT_4STACK_NINO.md         # readout/ 4-Stack EM/MTL、鲁论文 NINO 与标定手册
│   ├── BENCHMARKS_AND_BOUNDARIES.md   # 全量审计基准、实验对标与科学诚实边界声明
│   └── figures/                       # 核心基准与物理结果图件
├── micro/                             # 封版 avalanche_3d_v2 (v2c) C++17 源码与基准
│   ├── launch.py
│   ├── release_manifest.json
│   ├── source/                        # C++17 求解器、PocketFFT 头文件、构建脚本
│   └── benchmarks/                    # 独审提速与精度对比 CSV/JSON
├── macro/                             # 封版 p2c_large_v3 (S2b) C++17 + Python 运行时与基准
│   ├── launch.py
│   ├── release_manifest.json
│   ├── runtime/                       # Python 调度层、cases.json、检查点、signals_v2
│   ├── source/                        # C++17 S2b 内核、FFTW3f Makhoul 适配器、构建脚本
│   └── benchmarks/                    # 4x80M 等价性与 Work F 独审凭证
└── readout/                           # 封版 signals_v3_4stack_v3_1 纯 Python EM/MTL + Lu-NINO 套件
    ├── launch.py
    ├── electronics_lu_nino.py         # 非线性 Z_in(V; R_ext)、因果 L/C、无截断对数 TOT
    ├── electronics_lp2.py             # 精确因果二阶单极 NINO 成形器
    ├── tune_v3.py                     # max_tot 选条 + 自适应分箱 CDF Slewing + 2D 残差分解
    ├── test_electronics_lu_nino.py    # 独立单元测试套件
    ├── legacy_v2/                     # 完整 Stage-1 45导体 EM/Riegler/MTL + 铜损 + 3D 倾角径迹
    └── benchmarks/                    # G1-G5 审计表、v3→v3.1 对照表与 Work F 审计记录
```

> **精简源码策略**：为保持仓库轻量干净（约 5 MB），本仓库不提交预编译二进制（`bin/*`、`*.so`）和数百 MB 级原始 `.npz` 波形库；下方与 `docs/` 中提供了全部标准 Linux 编译命令及数据接口规范。

---

## 快速上手

### 0. 推荐 v3.0 通用 Linux 一键部署与端到端快启（`portable/`）

适用于任意标准 `x86_64` Linux 主机（`g++ >= 7` 或 `clang++ >= 7`，`Python >= 3.6.8`），内置单头文件 PocketFFT **零外部 C++ 库依赖**：

```bash
cd portable
python3 -B launch.py doctor --json
python3 -B launch.py deploy --create-venv /tmp/openmrpc_venv --build-dir /tmp/openmrpc_build --json
/tmp/openmrpc_venv/bin/python -B launch.py quickstart \
    --build-dir /tmp/openmrpc_build --output /tmp/openmrpc_runs/quickstart --json
/tmp/openmrpc_venv/bin/python -B launch.py verify \
    --build-dir /tmp/openmrpc_build --quickstart-output /tmp/openmrpc_runs/quickstart --json
```

自定义 `avalanche_3d_v3`（`V × θ` 二维扫参、非对称板、单/双侧金属直贴电极）与 `signals_v3_4stack` 用法详见 [`AI_MANUAL.md`](AI_MANUAL.md) 与 [`portable/AI_MANUAL.md`](portable/AI_MANUAL.md)。

### 环境依赖（旧版 `micro/` 与 `macro/` 独立编译）
- **操作系统**：Linux（`micro/` 与 `macro/` 推荐 x86-64；`readout/` 为纯 Python，支持 Linux / macOS / Windows）。
- **C++ 编译环境**（用于 `micro/` 与 `macro/`）：支持 C++17 与 OpenMP 的 `g++`、`libfftw3`（双精度，供 `micro/`）与 `libfftw3f`（单精度，供 `macro/`）、`libjson-c`、`libcrypto`（OpenSSL）。
- **Python 环境**：Python `3.6.8+`，依赖 `numpy >= 1.19`、`scipy`。

### 1. 编译并运行微观三维雪崩引擎（`micro/`）

通用 Linux 独立编译命令（默认启用内置 `PocketFFT` 与 AVX2+FMA；若 CPU 仅支持 SSE2 请将 `-mavx2 -mfma -ffp-contract=fast` 替换为 `-ffp-contract=off`，若支持 AVX-512 可追加 `-mavx512f -mavx512dq -mavx512bw -mavx512vl`）：

```bash
cd micro/source
mkdir -p ../bin
g++ -std=c++17 -O3 -msse2 -mfpmath=sse -mavx2 -mfma -ffp-contract=fast \
    -fno-fast-math -pthread -DP1_V2B_FFT_BACKEND=2 -I. \
    p1_numeric_core_v03.cpp electron_math_v01.cpp electron_population_v01.cpp \
    grid_deposition_v01.cpp ion_policy_ruling01_v01.cpp ion_fv_transport_v01.cpp \
    ion_fv_transport_gold_v01.cpp xyz_full_tensor_transport_v01.cpp \
    sgrp_fast_engine_v01.cpp sgrp_fast_cli_v01.cpp \
    -lfftw3 -ljson-c -lcrypto -o ../bin/avalanche_3d_v2

../bin/avalanche_3d_v2 --help
```

详细物理模型、参数及 CEE 集群清单校验模式见 [docs/MICRO_AVALANCHE.md](docs/MICRO_AVALANCHE.md)。

### 2. 编译宏观大面积计数率动态库（`macro/`）

通用 Linux 独立编译 `S2b` 动态库（`libp2c_large_v3_s2b.so`）：

```bash
cd macro/source
mkdir -p ../bin
g++ -std=c++17 -O3 -mavx2 -mfma -ffp-contract=fast -msse2 -mfpmath=sse \
    -fno-fast-math -fopenmp -fPIC -shared -DP2C_EPOCH_BATCHED -DP2C_USE_FFTW3F=1 \
    -Wall -Wextra -Werror -I. \
    native/engine.cpp native/epoch_pending.cpp native/epoch_grid.cpp \
    native/prepared_layered.cpp native/local_response.cpp native/records.cpp \
    fft_adapter.cpp -lfftw3f -o ../bin/libp2c_large_v3_s2b.so
```

> **重要 ABI 提示**：Python 侧调用该库时**必须使用 `ctypes.PyDLL`**（不可用 `CDLL`，以保证 CPython GIL 回调安全），并在集群多任务并行时锁定单线程（`OMP_NUM_THREADS=1`）。完整 15 符号 C ABI、`cases.json` 工况配置与 80M MIPs 生产说明见 [docs/MACRO_COUNTRATE.md](docs/MACRO_COUNTRATE.md)。

### 3. 运行 4-Stack 电磁读出与鲁论文 NINO 前端（`readout/`）

**纯 Python（`numpy` + `scipy`），无需编译 C++ 即可直接运行！**

```bash
# 1. 直接通过 Python API 体验鲁论文 NINO 非线性前端与自适应 Slewing 自检：
python3 -c "
import sys, numpy as np
sys.path.insert(0, 'readout')
import electronics_lu_nino as lu, tune_v3

# 鲁论文图 3.23：差分输入阻抗随信号幅度与 R_ext 变化
print('Z_in_diff(20..200 mV, Rext=28 Ohm):', lu.zin_diff_ohm([20, 80, 200], 28.0))
print('Z_in_diff(20..200 mV, Rext=50 Ohm):', lu.zin_diff_ohm([20, 80, 200], 50.0))

# 鲁论文图 6.4 阈值电荷换算与图 6.14 单脉冲对数 TOT
print('Q_th(130 mV DAC) [fC]:', lu.q_th_fC(130.0))
print('TOT_single(200, 400, 1200 fC) [ns]:', lu.base_tot_ns([200, 400, 1200]))

# 最大 TOT 选条与自适应分箱 CDF Slewing 自检
print('tune_v3 selftest:', tune_v3.selftest(np))
"

# 2. 对 25 ps 九条双端缓存波形（.npz 分片）执行命令行标定：
python3 readout/launch.py tune-v3 /path/to/r_200/*.npz \
    --rext-ohm 28.0 --amp-scale 20.0 \
    --l-pin-nh 0.0 --c-pad-pf 0.0 \
    --threshold-ua 22.0 --noise-ua 4.5 --tau-ns 0.75 --jitter-ps 6.5 \
    --strip-select max_tot --tot-mode lu_saturation \
    --json-out summary_r200.json
```

完整 Stage-1 45 导体 EM/Riegler/MTL 求解流程、Stage-2 鲁论文前端参数与 `v2` 兼容命令见 [docs/READOUT_4STACK_NINO.md](docs/READOUT_4STACK_NINO.md)。

---

## 独立审计基准汇总

### 读出链（`signals_v3_4stack_v3_1`，窄望远镜倾斜宇宙线 `zx = 3,403` 事例，连续时间块 2-fold CV）

| 组别 | 配置（`amp_scale=20, th=22 µA, ns=4.5 µA, τ=0.75 ns, jitter=6.5 ps`） | 探测效率 | 均簇大小 | 校正后 $\sigma_t$ (ps) | 核心物理解读 |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **G1** | `R_ext = 28 Ω`，`R_match = 43 / 100 / 200 / ∞ Ω`（`L=0, C=0`） | `91.7 / 95.3 / 96.7 / 97.9%` | `1.17–1.38` | `36.07 / 33.23 /` **`33.06`** `/ 34.11` | **`200 Ω` 全局最优**；无数字 TOT 截断，100% 保留双端击中 |
| **G2** | `R_match = 200 Ω`，`R_ext = 20 / 28 / 35 / 50 Ω` | `98.7 → 83.0%` | `1.46 → 1.11` | `26.22 / 33.06 / 41.70 /` **`83.78`** | **零自由参数复现实验台 `R_ext 28→50 Ω` 恶化 `2.53×`** |
| **G3** | `R_ext = 28 Ω`，`L_pin = 15 nH, C_pad = 3 pF`（`43/100/200/∞ Ω`） | `91.6–98.3%` | `1.17–1.41` | `44.61 / 41.70 /` **`39.78`** `/ 42.45` | 叠加互连寄生后 **`200 Ω` 仍为显著全局极小** |
| **G4** | `R_match = 200 Ω, R_ext = 28 Ω`：**`max_tot`** vs `earliest` | `96.65%` | `1.29` | **`33.06`** vs `34.03` | 同 `3,289` 事例下 **`max_tot` 优于 `earliest` `-0.97 ps`** |

### 科学诚实与已知边界声明

所有封版清单与审计结果均显式保留严格的科学资格边界（详见 [docs/BENCHMARKS_AND_BOUNDARIES.md](docs/BENCHMARKS_AND_BOUNDARIES.md)）：
- `complete_four_canonical_body_reconstruction_qualified = false`
- `physical_universal_accuracy_qualified = false`
- `science_complete = false`
- `absolute_microscopic_charge_calibrated = false`：尚缺独立裸电荷谱与 `<200 fC`（`8–200 fC`）电容后扫电荷台架数据，故 `itof055_bench_diag` 仅作显式诊断选项（`diagnostic_only = true`），不宣称低电荷阈值闭合。
- `r43_lab_anomaly_fully_explained = false`：本套件已准确复现 `100 / 200 / 1000 / ∞ Ω` 定时、三维团簇大小、`2.5 ns` 多反射 TOT 结构、`12.5 ns` 游走台阶以及 `R_ext = 28 → 50 Ω` 恶化约 `2.5×`；但平滑被动/非线性 $Z_{\text{in}}(V)$ 前端与互连 `L/C` 在 `R_match = 43 Ω` 下仅产生相对 `200 Ω` 的 `+3–6 ps` 差异，尚不能完全解释实测 `5700–5750 V` 下 `43 Ω` 额外 `+21–25 ps` 的异常恶化，代码中**绝不引入任何凑数经验拟合因子**。

---

## 分模块详细文档导航

- [docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md](docs/ROUTE_A_VALIDATION_AND_BENCHMARKS.md) — **v3.0 新增**：Route A Stages 1–19 束流、24 块全墙、`ITOF055` 台架、四层宇宙线 Geant4 与诚实边界
- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — 三尺度物理耦合架构、单位与坐标约定、工程不变量
- [docs/MICRO_AVALANCHE.md](docs/MICRO_AVALANCHE.md) — `micro/` 三维自洽雪崩与离子输运使用手册
- [docs/MACRO_COUNTRATE.md](docs/MACRO_COUNTRATE.md) — `macro/` 大面积高计数率场压降与恢复使用手册
- [docs/READOUT_4STACK_NINO.md](docs/READOUT_4STACK_NINO.md) — `readout/` 4-Stack EM/MTL 与鲁论文 NINO 前端使用手册
- [docs/BENCHMARKS_AND_BOUNDARIES.md](docs/BENCHMARKS_AND_BOUNDARIES.md) — 全量独立审计基准、实验对标与科学局限声明

---

## 引用与致谢

若在学术研究中使用 **OpenMRPC**，请引用本仓库并致谢相关探测器与电子学研究：
- Yingjie Zhou et al., *OpenMRPC: A First-Principles Multi-Scale Simulation Suite for Multi-Gap Resistive Plate Chambers* (2026), `https://github.com/Yingjie-Zhou/OpenMRPC`.
- W. Riegler, 气体探测器扩展信号感应定理与电阻层高频屏蔽理论。
- F. Anghinolfi et al., *NINO: an ultra-fast and low-power front-end amplifier/discriminator ASIC designed for the multigap resistive plate chamber*, Nucl. Instrum. Meth. A **533** (2004) 183–187.
- 鲁佳鸣，《CEE 中飞行时间探测器原型电子学研究》（中国科学技术大学博士学位论文）——本套件 NINO 非线性 $Z_{\text{in}}(V; R_{\text{ext}})$、阈值标定、本征抖动及单脉冲对数 TOT 曲线的实验锚定来源。
