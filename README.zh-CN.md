# SpatialMapKit

**把实测参考细胞匹配到空间数据，并追溯每条推断关系与转移测量的来源。**

[English](README.md)

## 这个工具解决什么问题

你有一份在组织中测得的 RNA 表达矩阵，也有一份解离单细胞 RNA 参考矩阵。你想知道空间中的每个细胞可能对应哪些参考表达谱。如果参考细胞还测过配对 ATAC 或蛋白，SpatialMapKit 可以依据 RNA 映射关系，把相应测量关联到空间位置。

SpatialMapKit 将数据准备、空间与参考细胞匹配、互不重复的细胞分配、配对测量转移和独立评价接成一个工作流。空间位置与参考细胞之间的对应关系由算法推断。转移到空间位置的 ATAC 或蛋白值来自参考细胞的实测数据，不是在组织中直接测得的值。

## 你提供什么，会得到什么

| 输入 | 输出 |
|---|---|
| 每个空间单元一行的 RNA 矩阵，附带稳定的细胞或空间点 ID 和基因 ID | `mapping.json`，逐行记录 `spatial_id`、`reference_id` 和方法评分 |
| 每个参考细胞一行的 RNA 矩阵，附带稳定细胞 ID | 每个空间细胞一项分配，或依照空间点容量分配的多项记录 |
| 可选的配对参考 ATAC 或蛋白矩阵 | 所选参考细胞的原始测量行，附有参考 ID、空间 ID 和可用的坐标 |
| 可选的、与分配输入分开的空间实测真值 | 独立评价报告和测量覆盖范围 |

方法评分用于排序有支持的候选匹配，不表示分配正确的概率。输出矩阵保留参考细胞的原值与特征 ID。

## 先确定空间单元

**如果空间数据已分辨单个细胞，使用单细胞映射。** MERFISH、Xenium 或经限定流程重建的细胞都可能符合这一类任务。每个空间细胞分配到一个不同的参考细胞；例如六细胞示例会从十二个参考细胞中分配六个。

**如果一个观测点包含多个细胞，使用空间点容量映射。** 每个点都需要有来源说明的非负整数容量，例如从配准图像独立计数的细胞数。零容量点没有分配。示例使用容量 `2、0、1`，为两个空间点总共分配三个互不重复的参考细胞。

两种任务都需要足够的参考细胞和双方共享的 RNA 特征。可选 ATAC 或蛋白测量必须能通过细胞 ID 与 RNA 参考中的同一批细胞配对。矩阵行顺序可以不同，程序按 ID 对齐。具体要求见[准备自己的数据](docs/USER_GUIDE.md#4-configure-your-own-data)。

## 运行一个完整示例

下列命令在 Linux 或 WSL2 Python 3.12 环境中安装已锁定的核心依赖：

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

三个冻结案例中的 Tangram、改编 scVI 和改编 Celloc 均超过了各自事先规定的随机分配对照，支持 M068 MERFISH、Slide-tags 子集和 DBiT-Plus 上的案例限定 RNA 恢复。这些案例使用不同数据和特征范围，不能用来给方法作跨数据集排名。测试的 Slide-tags 空间 ATAC 恢复接近随机水平；测试的蛋白案例没有检测到显著空间模式关联。完整设计、分数和证据范围见[研究结果报告](docs/RESEARCH_RESULTS.md)。

## 继续使用

- [运行示例并读懂结果](docs/USER_GUIDE.md)
- [准备 AnnData 和真实数据配置](docs/USER_GUIDE.md#4-configure-your-own-data)
- [平台导出版本和数据层范围](docs/PLATFORM_SUPPORT_MATRIX.md)
- [方法资格与研究证据](docs/RESEARCH_RESULTS.md#methods-and-adaptations)
- [开发者接入自己的方法](docs/METHOD_DEVELOPER_GUIDE.md)
- [Windows、MCP 和可选运行环境](docs/SETUP_AND_OPERATIONS.md)

0.1.0 已完成内部发行验收。第二条互补的空间点路线留待后续研究。项目尚未指定整体开源许可证。发行和第三方方法的许可状态见[验收报告](docs/RELEASE_ACCEPTANCE_0.1.0.md)。
