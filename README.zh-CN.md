# SpatialMapKit

**把实测参考细胞匹配到空间数据，并追溯每条推断关系与转移测量的来源。**

[English](README.md)

**初次使用：** 从[Furo 用户指南](docs/site/index.md)开始，再运行[真实 Visium 小鼠脑容量与映射教程](docs/site/first_real_slice.ipynb)和[留出 RNA 评价教程](docs/site/heldout_rna_evaluation.ipynb)。按“安装 → 选择任务 → 估计容量 → 映射 → 评价”的顺序操作。版本标签构建会把 HTML 文档作为可下载产物放在 [GitHub Actions](https://github.com/Hikaru16000all/SpatialMapKit/actions)。

当前开发版的实际交付状态、未完成证据和结项门槛见[SpatialMapKit 0.2.0 完成状态](docs/site/completion_status.md)。

## 这个工具解决什么问题

你有一份在组织中测得的 RNA 表达矩阵，也有一份解离单细胞 RNA 参考矩阵。你想知道空间中的每个细胞可能对应哪些参考表达谱。如果参考细胞还测过配对 ATAC 或蛋白，SpatialMapKit 可以依据 RNA 映射关系，把相应测量关联到空间位置。

SpatialMapKit 将数据准备、空间与参考细胞匹配、细胞分配、配对测量转移和独立评价接成一个工作流。空间位置与参考细胞之间的对应关系由算法推断。转移到空间位置的 ATAC 或蛋白值来自参考细胞的实测数据，不是在组织中直接测得的值。CytoSPACE 可以对稀有细胞类型有放回抽样；输出分别记录每次抽样的实例 ID 和来源细胞 ID，因此来源 ID 可以重复。

## 你提供什么，会得到什么

| 输入 | 输出 |
|---|---|
| 每个空间单元一行的 RNA 矩阵，附带稳定的细胞或空间点 ID 和基因 ID | `mapping.json`，逐行记录 `spatial_id`、`reference_id` 和方法评分 |
| 每个参考细胞一行的 RNA 矩阵，附带稳定细胞 ID | 每个空间细胞一项分配，或依照空间点容量分配的多项记录。CytoSPACE 还会记录抽样实例 ID |
| 可选的配对参考 ATAC 或蛋白矩阵 | 所选参考细胞的原始测量行，附有参考 ID、空间 ID 和可用的坐标 |
| 可选的、与分配输入分开的空间实测真值 | 独立评价报告和测量覆盖范围 |

方法评分用于排序有支持的候选匹配，不表示分配正确的概率。输出矩阵保留参考细胞的原值与特征 ID。

## 先确定空间单元

**如果空间数据已分辨单个细胞，使用单细胞映射。** MERFISH、Xenium 或经限定流程重建的细胞都可能符合这一类任务。每个空间细胞分配到一个不同的参考细胞；例如六细胞示例会从十二个参考细胞中分配六个。

**如果一个观测点包含多个细胞，使用空间点容量映射。** 每个点都需要有来源说明的非负整数容量，例如从配准图像独立计数的细胞数。零容量点没有分配。示例使用容量 `2、0、1`，为两个空间点总共分配三个互不重复的参考细胞。CytoSPACE 允许稀有类型的抽样次数超过该类型参考细胞数；重复抽样保留各自的实例 ID，并指回同一条实测来源记录。

`cell_unique` 要求参考细胞数不少于待分配的空间细胞数。其他空间点映射路线也要求足够的不同参考细胞。CytoSPACE 按需为每个容量槽建立独立抽样实例，因此可在稀有类型中有放回抽样。分析前可用独立注释检查参考类型组成。若研究问题是各空间点的细胞类型比例，应选用能估计比例并接受相应真值评价的方法。[任务选择与输入准备](docs/USER_GUIDE.md#2-choose-the-task)

空间与参考两侧须有共享的 RNA 基因 ID。核心流程读取 `X` 中有限、非负的测量值，scVI 另要求整数计数。配对 ATAC 或蛋白按参考细胞 ID 对齐，矩阵行顺序可以不同。[准备自己的数据](docs/USER_GUIDE.md#4-configure-your-own-data)

## 运行一个完整示例

在 Linux 或 WSL2 上，从仓库根目录运行下列命令。六细胞示例只需这一份 [Python 3.12 核心环境锁文件](environments/core-linux-py312.lock)。使用 Tangram 或 scVI 时再安装对应的独立环境。[完整安装说明](docs/SETUP_AND_OPERATIONS.md#run-from-source)

```bash
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r environments/core-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
```

生成数据、执行映射并评价六细胞示例：

```bash
spatialmapkit example demo_cell
spatialmapkit inspect demo_cell/mapping.json
spatialmapkit run demo_cell/mapping.json
spatialmapkit evaluate demo_cell/run_pearson/mapping.json \
  --identity-truth demo_cell/identity_truth.json \
  --output demo_cell/identity-evaluation.json
```

示例会生成六个空间细胞、十二个参考细胞，以及 RNA、ATAC、蛋白矩阵。示例的身份真值仅用于演示，映射完成后才交给独立评价步骤。

空间点示例包含三个容量为 `2、0、1` 的点。运行 `spatialmapkit example-spot demo_spot` 生成数据，再运行 `spatialmapkit inspect demo_spot/mapping.json` 和 `spatialmapkit run demo_spot/mapping.json`。结果共有三条分配：容量为零的空间点不出现在分配行中，其他两点共分配三个互不重复的参考细胞。[逐步教程](docs/USER_GUIDE.md#3-try-the-bundled-examples)说明如何查看输出表和测量矩阵。

这些小数据是合成的，只证明工作流能按约定运行。导入厂商数据时，请先查看[平台支持矩阵](docs/PLATFORM_SUPPORT_MATRIX.md)，再按[真实数据配置指南](docs/USER_GUIDE.md#4-configure-your-own-data)准备输入。

## 已有研究证据

在 M068 小鼠脑 MERFISH 切片上，同一份 Tangram 分数有两种读法。把多个参考细胞的表达加权投影到空间位置，30 个共同可评价的留出基因平均 Pearson 相关为 **0.22930**。每个位置只取一个互不重复的参考细胞，相关降到 **0.11717**。后者让使用者能按 ID 追溯到一条实测表达谱，在这个样本上付出了表达恢复精度的代价。[同分数对照](docs/M068_ANIMAL12_TANGRAM_FEATURE_HOLDOUT_RESULTS_20261117.md#native-soft-projection-and-unique-decoder-effect)

RNA 另有两个通过各自随机对照的结果。改编 scVI 在 Slide-tags 子集上得到 0.18203，改编 Celloc 在 DBiT-Plus 空间点上得到 0.01323。换到同一 Slide-tags 子集，Tangram 得到 −0.01886。新样本选法时应预留空间实测基因做评价。现有空间 ATAC 的恢复接近随机水平，蛋白案例也没有检出空间模式关联。两种模态的功能可用于追溯转移值，生物学预测能力仍待验证。[研究结果与评价范围](docs/RESEARCH_RESULTS.md)

## 继续使用

- [运行示例并读懂结果](docs/USER_GUIDE.md)
- [准备 AnnData 和真实数据配置](docs/USER_GUIDE.md#4-configure-your-own-data)
- [平台导出版本和数据层范围](docs/PLATFORM_SUPPORT_MATRIX.md)
- [方法资格与研究证据](docs/RESEARCH_RESULTS.md#methods-and-adaptations)
- [0.1.0 同行评审逐条裁决](docs/METHODOLOGY_REVIEW.zh-CN.md) · [下一版项目完成计划（稀有类型补采、容量估计与 Furo 教程）](docs/VALIDATION_PRIORITIES.zh-CN.md)
- [开发者接入自己的方法](docs/METHOD_DEVELOPER_GUIDE.md)
- [Windows、MCP 和可选运行环境](docs/SETUP_AND_OPERATIONS.md)

0.1.0 于 2026-11-23 完成内部发行验收。当前源码版本为 `0.2.0.dev1`，继续开发 CytoSPACE 有放回补采、图像容量估计及独立验证；它不是正式发行版。SpatialMapKit 自有代码采用 MIT 许可证；外部方法、模型权重和数据仍遵循各自条款。[0.1.0 发行验收](docs/RELEASE_ACCEPTANCE_0.1.0.md) · [Celloc 源码与许可记录](docs/CELLOC_ADAPTATION.md#source-and-license)
