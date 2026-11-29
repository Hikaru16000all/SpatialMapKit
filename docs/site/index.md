# SpatialMapKit 用户指南

SpatialMapKit 把空间 RNA、单细胞参考和配对测量接成一条可追溯的分析流程。用户输入空间表达矩阵与参考表达矩阵，工具为每个空间细胞或空间点容量槽选择参考细胞，再按参考细胞 ID 转移已经测得的 RNA、ATAC 或蛋白行。

输出中的空间对应关系是算法推断结果。转移的 ATAC 或蛋白来自参考细胞的实验测量，不能称为组织原位测量。要判断映射是否恢复了生物学信号，必须另留空间测量用于评价。

## 先回答四个问题

1. 你的空间数据是一行一个细胞，还是一行一个可能包含多个细胞的点？
2. 如果是空间点，你是否有独立来源的每点细胞数？
3. 单细胞参考是否有稳定细胞 ID，以及你要转移的配对实验是否覆盖这些 ID？
4. 你是否留出了未参与映射的空间基因或配对模态作为评价数据？

## 按顺序开始

```{toctree}
:maxdepth: 2

install
run_first_analysis
capacity_and_sampling
cytospace_runtime
first_real_slice
heldout_rna_evaluation
interpret_results
completion_status
```

技术参考、全部平台导入记录和既有实验结果见仓库的 [`docs/`](https://github.com/Hikaru16000all/SpatialMapKit/tree/main/docs) 目录。

当前开发版的完成状态和剩余验收门槛见[0.2.0 完成状态](completion_status.md)。

项目逐阶段的紧急结项顺序、验收门槛和当前阻断见[急迫结项计划](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/PROJECT_COMPLETION_PLAN_URGENT.zh-CN.md)。
