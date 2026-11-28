# 解读映射与评价

## 一条映射记录包含什么

`mapping.json` 为每个空间单元记录 `spatial_id`、`reference_id` 与方法分数。采用 CytoSPACE 有放回补采时，每条记录另含 `reference_instance_id`。这个实例 ID 在本次抽样中唯一；来源细胞 ID 可能重复。

配对矩阵使用 `reference_id` 从原始 RNA、ATAC 或蛋白 H5AD 中取回测量值，并用 `spatial_id` 表示算法推断的空间关联。原始测量值保持不变。分数用于排序候选项，不是概率，也不代表身份已被验证。

## 用独立空间测量检验结果

在选择方法之前预留未参与映射的空间 RNA 基因，或一组独立测得的空间 ATAC/蛋白特征。冻结映射后，按匹配的空间 ID 与特征 ID 比较实测和转移矩阵，并同时报告特征覆盖率与空间单位数。方法选择数据和最终检验数据应分开。

现有案例支持范围有限：Tangram、scVI 和 Celloc 的 RNA 结果只通过了各自指定样本与评价规则；已测的 ATAC 信号接近随机，蛋白案例未检出空间模式关联。查看[结果和分母](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/RESEARCH_RESULTS.md)与[方法适用范围](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/METHOD_SELECTION.md)，再决定是否适用于你的组织、平台和细胞类型。

## 排错顺序

1. 检查空间与参考的行列 ID，以及共享基因 ID。
2. 检查矩阵 `X` 的来源层、有限值和方法所需语义。Pearson/cosine 可使用有符号表达；scVI 要求原始非负整数计数，Tangram 要求非负 RNA 层。
3. 对空间点映射核对容量来源、spot 顺序和零容量点。
4. 核对配对模态是否覆盖完整参考 ID 轴。
5. 检查 `preflight.json` 的内存、磁盘和估计工作量，再提交作业。

若转移值与所选来源行不相同，应停止生物学评价并先修复 ID 对齐。

## 精确映射与大规模相关性映射

小型映射中，Pearson 和 cosine 会计算完整的查询×参考分数矩阵，并使用精确全局分配器。空间行数超过 512 或查询×参考组合超过 1,000 万时，`candidate_mode: auto` 会改用分块打分和稀疏候选图。保留边上的相关分数仍是精确值，但全局分配结果只对候选图保证最优。

候选搜索默认从每个查询 64 个参考开始。若稀疏分配不可行，程序会扩展候选图，最多到 512 个；同分时按参考输入顺序选取，保证候选集合可复现。`block_rows: 128` 限制临时分数矩阵的行数。可在 `method_parameters` 修改这些值；`candidate_mode: exact` 会请求全参考池路径，资源预检可能拒绝运行。稀疏候选结果会在 `mapping.json` 标记 `candidate_global_optimum_guaranteed=false`，并把实际候选图保存在 `candidate_scores.npz`。提出生物学结论前，应在较小的全池样本上测量近似误差。

稀疏候选路径减少分数矩阵和分配阶段的内存使用。当前提交已完成两个固定合成案例：10,000 × 100,000 × 50 的 Pearson 用时 329.5 秒、峰值进程树 RSS 722 MB；100,000 × 100,000 × 50 的 cosine 用时 830.5 秒、峰值 RSS 1.24 GB。独立评估分别找回 10,000/10,000 和 100,000/100,000 个预植入来源 ID。查询行直接复制自参考；cosine 每行最多保留 64 个候选。结果只验证这两个配置的工程行为，不代表生物学准确性，也不证明候选图外的全局最优解。100,000 查询规模的 Pearson 和跨数据集准确性仍需实测。
