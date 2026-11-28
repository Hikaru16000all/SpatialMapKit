# CytoSPACE 运行环境

SpatialMapKit 将 CytoSPACE v1.1.0 的 Python 与 Seurat R 依赖放在同一个独立环境中。锁文件以[上游 v1.1.0 环境](https://github.com/digitalcytometry/cytospace/blob/v1.1.0/environment.yml)为基础。

有一项依赖调整：上游要求的 OR-Tools `9.2.9972` 当前无法从 PyPI 获取，项目锁改用 `9.3.10497`。现有项目 Python 3.9 环境已通过 CytoSPACE 与 `ortools.graph.pywrapgraph` 导入检查；这只证明模块兼容，不证明两个版本的求解结果等价。

适配器固定使用 `lap_CSPR`，所以运行结果必须注明 OR-Tools 版本，并称为依赖适配的 CytoSPACE 运行。真实切片任务曾因运行环境缺少 `Rscript` 而在分配计算前失败。新环境仍须成功安装，并通过 Seurat 3.2.3 的估计器检查和完整映射，才算打通该案例。

按[容量估计与稀有类型抽样](capacity_and_sampling.md)创建环境。正式运行前，Notebook 会核对 Rscript、Seurat 版本和估计器依赖，再生成大型 TSV 输入。
