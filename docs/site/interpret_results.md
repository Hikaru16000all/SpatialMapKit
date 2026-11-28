# 解读映射与评价

## 一条映射记录包含什么

`mapping.json` 为每个空间单元记录 `spatial_id`、`reference_id` 与方法分数。采用 CytoSPACE 有放回补采时，每条记录另含 `reference_instance_id`。这个实例 ID 在本次抽样中唯一；来源细胞 ID 可能重复。

配对矩阵使用 `reference_id` 从原始 RNA、ATAC 或蛋白 H5AD 中取回测量值，并用 `spatial_id` 表示算法推断的空间关联。原始测量值保持不变。分数用于排序候选项，不是概率，也不代表身份已被验证。

## 用独立空间测量检验结果

在选择方法之前预留未参与映射的空间 RNA 基因，或一组独立测得的空间 ATAC/蛋白特征。冻结映射后，按匹配的空间 ID 与特征 ID 比较实测和转移矩阵，并同时报告特征覆盖率与空间单位数。方法选择数据和最终检验数据应分开。

现有案例支持范围有限：Tangram、scVI 和 Celloc 的 RNA 结果只通过了各自指定样本与评价规则；已测的 ATAC 信号接近随机，蛋白案例未检出空间模式关联。查看[结果和分母](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/RESEARCH_RESULTS.md)与[方法适用范围](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/METHOD_SELECTION.md)，再决定是否适用于你的组织、平台和细胞类型。

## 排错顺序

1. 检查空间与参考的行列 ID，以及共享基因 ID。
2. 检查矩阵 `X` 的来源层、非负性、缺失值和 scVI 所需计数语义。
3. 对空间点映射核对容量来源、spot 顺序和零容量点。
4. 核对配对模态是否覆盖完整参考 ID 轴。
5. 检查 `preflight.json` 的内存、磁盘和估计工作量，再提交作业。

若转移值与所选来源行不相同，应停止生物学评价并先修复 ID 对齐。
