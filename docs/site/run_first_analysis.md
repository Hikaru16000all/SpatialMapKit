# 跑通第一个映射

以下示例使用项目生成的 6 个空间细胞与 12 个参考细胞，只用于熟悉命令和输出文件。示例真值是生成器一并写出的合成数据，不代表真实组织准确率。

```bash
spatialmapkit example demo_cell
spatialmapkit inspect demo_cell/mapping.json
spatialmapkit run demo_cell/mapping.json
spatialmapkit evaluate demo_cell/run_pearson/mapping.json \
  --identity-truth demo_cell/identity_truth.json \
  --output demo_cell/identity-evaluation.json
```

`mapping.json` 记录空间 ID、参考 ID 和方法评分。`selected_reference_rna.h5ad` 保存被选参考细胞的 RNA 原值。配置了配对模态时，程序还会生成 `transferred_atac.h5ad` 或 `transferred_protein.h5ad`。这些矩阵的每行都保留空间 ID 与来源参考 ID。

## 空间点容量

当一行空间表达对应多个细胞时，改用 `spot_capacity`。项目生成的例子把容量设为 `2、0、1`：总共输出三项分配，容量为零的点不出现在分配表中。

```bash
spatialmapkit example-spot demo_spot
spatialmapkit inspect demo_spot/mapping.json
spatialmapkit run demo_spot/mapping.json
```

真实数据必须提供一行对应一个空间 ID 的非负整数容量，并记录容量来源。不能用评价真值生成生产输入。容量映射只决定分配槽数，不负责估计容量；估计方法见[图像计数与稀有类型补采](capacity_and_sampling.md)。
