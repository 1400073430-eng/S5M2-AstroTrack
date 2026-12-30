# S5M2 AstroTrack

面向 LUMIX S5M2 机身防抖（IBIS）天体追踪可行性的**离线研究与仿真工具集**：建立星点运动和传感器位移的几何模型，评估清晰单帧曝光时长，研究多帧配准堆栈，并准备手机姿态/时钟、WCS 星图和相机姿态等可验证输入。

> **目前仅完成离线研究，尚未在 S5M2 实机上验证。** 项目包含独立模型、合成及公开数据实验、分析脚本、Android 记录器和局域网演示端。不包含相机固件、密钥、刷机或越狱工具、设备写操作指令。1.30 mm 是模拟中的合平移上限，不能据此判断实机防撞能力。

[焦段与姿态覆盖图](results/M2-72/sky-coverage.png) · [预拍时间对比](results/M2-71/preview-comparison.png) · [边缘星点模拟](results/M2-70/edge-stars.png) · [来源和数据许可](NOTICE.md)

最新独立仿真覆盖 15 款镜头、32 个焦距和 24 个天区姿态组合，另有 432 对滚转对照。[M2-72 结果与复现步骤](docs/M2-72-sky.md)列出了拒绝原因、最坏样本和分段代价。[M2-71](docs/M2-71-preview.md) 保留五个预拍观测时刻作为默认，三帧方案用于对照。[M2-70](docs/M2-70-edge.md) 比较了单张复原和分段配准。分段总积分相同，但额外读出会影响暗星。

[![Python tests](https://github.com/1400073430-eng/S5M2-AstroTrack/actions/workflows/python-tests.yml/badge.svg)](https://github.com/1400073430-eng/S5M2-AstroTrack/actions/workflows/python-tests.yml)
[![Android recorder build](https://github.com/1400073430-eng/S5M2-AstroTrack/actions/workflows/android-recorder.yml/badge.svg)](https://github.com/1400073430-eng/S5M2-AstroTrack/actions/workflows/android-recorder.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

English overview: an offline research toolkit for modeling star-motion compensation using LUMIX S5M2 in-body stabilization, planning long exposures, and simulating stacking workflows. No vendor firmware, keys, or camera-control exploits are included.

## 研究目标

以[《工程研究计划书 V1.4》](docs/plan-v1.4.md)为当前基线（历史版本见 [V1.3](docs/plan-v1.3.md)、[V1.2](docs/plan-v1.2.md)）：

1. 尽可能延长清晰单帧曝光时长，并比较不同焦距、天区、画幅与误差预算下的可行范围。
2. 建立从星点运动、姿态与时钟到传感器位移需求的几何及误差模型。
3. 研究多帧星点配准、质量门禁与堆栈，以提高最终信噪比。
4. 为后续实机验证准备可复现的输入格式、测量接口和验收门禁。

当前研究覆盖：星点/拖影几何测量、IBIS 执行需求与联合误差预算、曝光规划、WCS/盲解接口、手机—相机姿态与时钟标定、Android 姿态记录器、实时局域网接收端，以及离线全链路仿真。

## 当前状态

| 项目 | 状态 |
| --- | --- |
| 离线几何与误差模型 | M0–M2-53 基础实验及 M2-69–72 独立仿真 |
| S5M2 实机天体追踪 | **未验证** |
| 实机曝光时序/机内执行 | **未验证** |
| G1 联合验收门禁 | **尚未通过** |
| 前向实机操作或固件修改 | 不提供，不包含 |

实机使用前须满足 V1.4 的强制条件：三脚架固定、普通 IBIS/OIS 关闭、追踪与其他防抖模式互斥，并完成异常停止与原厂恢复的独立实机验收。详细的阶段记录与每项实验结论见 [docs/INDEX.md](docs/INDEX.md)。

## 快速开始

要求 Python 3.11+。核心运行环境：

```sh
git clone https://github.com/1400073430-eng/S5M2-AstroTrack.git
cd S5M2-AstroTrack
python -m venv .venv
# Windows: .venv\Scripts\activate
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m astrotrack --output results
```

运行测试：

```sh
python -m pip install -r requirements-wcs.txt
python -m unittest discover -s tests -v
```

完整盲解相关测试使用 `requirements-plate.txt`（其中 `astrometry` 在 Linux 提供预编译 wheel；Windows 本地安装可能需要 C 编译工具链；缺少时相关用例会失败或跳过）。各依赖文件用途：

| 文件 | 用途 |
| --- | --- |
| `requirements.txt` | 基础数值计算：NumPy、SciPy |
| `requirements-wcs.txt` | 增加 Astropy，用于 WCS/FITS 与星表 |
| `requirements-raw.txt` | 增加 rawpy，用于 RAW 解码 |
| `requirements-plate.txt` | 增加 astrometry，用于盲解相关流程 |

## 仓库结构

```text
.
├─ astrotrack/         核心模型、规划器、测量与仿真模块
├─ docs/               研究计划、实验记录、结果文档
│  └─ INDEX.md         公开实验记录索引
├─ evidence/           紧凑的证据数据与参考输入（CSV/JSON/校验和）
├─ results/            已归档的实验输出快照（不要求每次测试重写）
├─ scripts/            复现实验矩阵、渲染和汇总的脚本
├─ tests/              unittest 测试套件
├─ android-recorder/   Android 姿态/时钟记录器源码（Gradle）
├─ live-lan/           手机—PC 局域网实时演示与仪表盘
├─ .github/workflows/  Python 测试与 Android 构建工作流
└─ requirements*.txt   分层依赖声明
```

各目录说明：[docs/INDEX.md](docs/INDEX.md)、[evidence/README.md](evidence/README.md)、[results/README.md](results/README.md)、[scripts/README.md](scripts/README.md)。

## 结果与证据约定

- 文档中的“通过/达标/候选”除特别说明外，均指**离线、合成数据或公开数据上的结果**，不等于 S5M2 实机验收。
- 真实手机数据仅在已脱敏的摘要/报告中出现；不得提交私人 GPS、序列号、设备识别信息或未授权素材。
- 历史 `results/` 与 `evidence/` 是复现用的快照；修改实现后请新增实验记录，不要直接篡改历史结论来使测试通过。
- 研究记录保留原始表述；当前项目边界与状态以本 README 为准。

## 参与贡献

欢迎提交文档修正、可复现性改进、测试和边界明确的模型修正。提交前请阅读 [CONTRIBUTING.md](CONTRIBUTING.md) 与 [SECURITY.md](SECURITY.md)，并确保不包含私有数据、原厂固件、密钥或绕过保护的工具。

## 许可

本项目采用 [MIT License](LICENSE)。
