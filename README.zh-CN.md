# SpatialMapKit

**为空间细胞和空间点分配互不重复的实测参考细胞，并按细胞 ID 转移其配对 RNA、ATAC 和蛋白测量。**

[English](README.md) | 简体中文

[研究结果](docs/RESEARCH_RESULTS.md) · [使用指南](docs/USER_GUIDE.md) · [方法接入](docs/METHOD_DEVELOPER_GUIDE.md) · [发行验收](docs/RELEASE_ACCEPTANCE_0.1.0.md)

SpatialMapKit 将平台数据导入、方法评分、精确分配和独立评价接成一套可运行的 Python 工具。每条转移记录保留参考细胞 ID，输出值可以追溯到原始测量。

**0.1.0 已于 2026-11-23 完成内部发行验收。** 验收源码固定在 `v0.1.0` 标签；默认分支另含 2026-11-28 整理的仓库展示文档。

## 已完成的功能

| 功能 | 实际行为 |
|---|---|
| 单细胞映射 | `cell_unique` 为每个空间细胞选取一个参考细胞，整个映射中不重复使用参考细胞。 |
| 空间点映射 | `spot_capacity` 按事先声明的整数容量分配参考细胞，记录容量来源，允许容量为零。 |
| 配对测量转移 | RNA、ATAC 和蛋白按稳定细胞 ID 对齐，保留被选参考细胞的实测值。 |
| 外部方法接入 | 将方法输出的评分图接入统一分配器，保留原方法、参数、环境和改编记录。 |
| 平台与图像处理 | 六类空间平台的指定导出格式，以及 Bin2cell 重建和图像分割工作流。 |
| 运行与评价 | CLI、Python、MCP 和 Skill 接口；资源预算、后台作业、独立评价与结果溯源。 |

```mermaid
flowchart LR
    A[空间平台数据] --> B[导入或重建]
    B --> C[用于映射的空间特征]
    R[参考 RNA] --> S[方法评分]
    C --> S
    S --> M[唯一分配或容量约束分配]
    M --> T[按 ID 转移选中细胞的实测值]
    P[参考细胞配对 RNA / ATAC / 蛋白] --> T
    T --> E[独立评价]
    H[留出的空间实测数据] --> E
```

项目成果包括统一的分配、转移和评价流程。Tangram、scVI、Celloc 的算法归属及本项目对它们的改编均在[方法记录](docs/RESEARCH_RESULTS.md#methods-and-adaptations)中列明。

## 研究结果

三个冻结案例达到了各自预先规定的留出 RNA 恢复标准。下表的 Pearson 是方法与两类随机分配对照均有定义的基因上的平均相关系数。

| 改编路线 | 数据案例与规模 | 评价基因数 / 留出基因数 | 平均 Pearson | 95% 重采样区间 |
|---|---|---:|---:|---|
| Tangram + 唯一分配器 | M068 animal-12；5,787 个空间细胞，14,284 个参考细胞 | 30 / 31 | 0.11717 | [0.07573, 0.13019] |
| scVI 潜在表示评分 + 唯一分配器 | SCP2176/eSpatial Slide-tags 子集；664 个空间细胞，1,328 个参考细胞 | 3,638 / 7,320 | 0.18203 | [0.16898, 0.19853] |
| Celloc + 容量分配器 | DBiT-Plus；1,991 个空间点，从 73,260 个参考细胞中完成 9,814 项分配 | 1,867 / 1,942 | 0.013228 | [0.009341, 0.017867] |

三项结果均超过两类随机对照的第 95 百分位，两个对照的经验上尾 **p 值均为 0.01**。Celloc 的绝对相关性较低。这些结果支持指定案例的 RNA 恢复；不同数据集和特征范围下的分数不能直接排成方法名次，也不能作为真实细胞身份准确率。

空间 ATAC 的实测结果接近随机水平，蛋白案例未检出显著空间模式关联。这些结果、随机对照、评价范围以及 Tangram 分配器带来的变化，均收录在[完整研究结果](docs/RESEARCH_RESULTS.md)中。

## 工程验收

- 最终发行包核对了 DBiT-Plus 的 **9,814 条细胞分配 × 10,237 个 RNA 特征**，转移值与原参考测量完全一致。
- 历史合成规模实验完成了 **10,000 个查询 × 100,000 个参考细胞**的 Pearson 和 cosine 计算，采样峰值进程树内存约 **25.2 GB**。
- 已审计 Visium、Visium HD、Stereo-seq、Xenium、CosMx、MERFISH/MERSCOPE 的指定导出与数据层；具体范围见[平台支持矩阵](docs/PLATFORM_SUPPORT_MATRIX.md)。
- Windows Python 3.13 的 wheel、WSL2 Python 3.12 的源码包均通过干净环境安装检查；CLI、Python、MCP 和外部方法示例有对应验收记录。

实测方法结果、历史规模实验和最终包检查分别记录在[发行报告](docs/RELEASE_ACCEPTANCE_0.1.0.md)中。

## 快速运行

下载仓库 ZIP，解压并进入根目录。在 Linux/WSL2 Python 3.12 环境中运行：

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r environments/core-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .

spatialmapkit example demo_cell
spatialmapkit run demo_cell/mapping.json
spatialmapkit evaluate demo_cell/run_pearson/mapping.json \
  --identity-truth demo_cell/identity_truth.json \
  --output demo_cell/identity-evaluation.json
```

示例生成 6 个合成空间细胞、12 个参考细胞及配对测量。映射完成后，评价器单独读取合成身份真值。每次运行使用新的输出目录。

空间点示例使用容量 `2, 0, 1`，预期完成三条互不重复的参考细胞分配：

```bash
spatialmapkit example-spot demo_spot
spatialmapkit run demo_spot/mapping.json
```

Windows 安装、独立方法环境、真实数据配置和长任务执行见[安装与操作说明](docs/SETUP_AND_OPERATIONS.md)及[使用指南](docs/USER_GUIDE.md)。核心示例使用 Pearson/cosine 比较方法；研究路线需要各自固定的运行环境。

## 仓库内容

```text
SpatialMapKit/
├── src/spatialmapkit/     核心算法、适配器、导入器、评价器、CLI 和 MCP
├── examples/             小型示例及冻结真实案例配置
├── environments/         各平台和方法的依赖锁定文件
├── tests/                分配、转移、工作流和接口检查
├── docs/                 结果、证据、使用指南和方法改编记录
└── skills/spatialmapkit/  Agent 工作流说明
```

大数据、运行环境和生成结果保存在版本库之外。真实案例配置保留原项目路径，使用自己的数据时须按[使用指南](docs/USER_GUIDE.md#4-configure-your-own-data)替换输入路径和输出位置。

## 当前版本与后续研究

0.1.0 的验收范围包含两条案例限定的单细胞路线和一条案例限定的空间点路线。第二条互补空间点路线已延期；更广泛的生物学验证，以及提高空间 ATAC 和蛋白恢复效果，属于后续研究。现有边界见[限制说明](docs/KNOWN_LIMITATIONS.md)。

发行包名称及源码标签见[发行清单](docs/RELEASE_MANIFEST_0.1.0.json)。尚未上传公共 PyPI，仓库也尚未指定项目整体的开源许可证；第三方方法各自的授权条件独立保留。
