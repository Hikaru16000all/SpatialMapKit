# SpatialMapKit 0.2.0 完成状态

**状态：开发中，尚未结项。** 当前源码版本为 `0.2.0.dev2`，尚无正式 0.2.0 发布。`v0.2.0.dev1` 候选发行在干净 CI 环境因发行工作流未安装包依赖而失败；该入口已修正，dev2 候选正在准备验收。本页只保留用户关心的交付状态；逐次运行记录见仓库的[实现状态](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/IMPLEMENTATION_STATUS.md)、[研究结果](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/RESEARCH_RESULTS.md)和[验收矩阵](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/ACCEPTANCE_MATRIX_20261118.md)。

## 已具备

- 核心包、CLI、CPU 映射和稀疏候选图路径已实现。文档列出的合成大规模案例在对应主机预算内完成；这些结果验证工程行为，不证明生物学准确性。
- 空间点容量可以由已配准的核质心/标签图或原始空间 RNA 估计，输出带来源和方法记录的映射容量表。
- CytoSPACE 适配器支持稀有细胞类型有放回补采。每次抽样有独立实例 ID；重复抽到的仍是同一个已有参考细胞及其原测量。
- RNA、ATAC 和蛋白可按稳定参考细胞 ID 转移，并可单独审计来源值、留出测量和评价结果。
- Furo 中已有真实 Visium 小鼠脑流程和留出 RNA 工作流。`0.2.0.dev1` wheel 与 sdist 已分别安装到全新 Windows CPython 3.13 和 WSL CPython 3.12 环境；两种格式、两个平台共四次安装均通过依赖、CLI 和导入路径检查。sdist 包含 14 份 Cellpose-SAM 配置、Furo 教程和许可证，不含数据、输出或运行时。`dev2` 候选仍待发行工作流验收；Notebook 全流程、Brain Section 1 映射和 GPU 实机运行仍未验收。日期与证据范围见[实现状态](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/IMPLEMENTATION_STATUS.md)。

## 尚未完成

- Brain Section 1 的容量和教程输入已准备，但整片 CytoSPACE 映射和来源测量审计还没有完成。最近一次作业在输出约 8.3 GB 参考表达中间文件后、调用 CytoSPACE 前失败，根因是运行环境缺少 `Rscript`；当前没有映射结果或留出得分。新环境使用 Seurat 3.2.3，并把当前无法从 PyPI 获取的 OR-Tools `9.2.9972` 换为已通过模块导入检查的 `9.3.10497`；由于求解器版本改变，结果等价性尚未验证。该环境尚未安装到 gs150，真实任务也尚未重提。
- RNA、ATAC 和蛋白结论仍限于各自数据集与划分。现有 ATAC 案例接近随机，已报告的蛋白案例未检出空间模式关联；这些结果不能外推为所有组织或测定的成败结论。
- GPU 可见性现在按方法的 `cpu`、`gpu` 或 `auto` 请求设置；尚未完成 GPU 实机运行和显存限制验收。
- 独立真实数据评价、干净环境下重跑两本教程、PR 上的 CI 结果，以及带版本号的私有发布仍是正式交付门槛。

## 结项门槛

1. 完成 Brain Section 1 映射；核对容量、分配实例、重复来源细胞及每条转移值是否与原始 RNA/配对测量完全一致。
2. 执行预先冻结的空间 RNA 留出评价和置换/null 对照，报告特征覆盖、样本数和分母，并把结论限于该切片。
3. 完成冻结的独立 RNA、ATAC、蛋白检查，分别使用适合各模态的指标；保留阴性结果，并明确每项结论对应的组织、实验和划分。
4. 从干净安装环境执行两本 Furo Notebook；检查 Windows、Linux/WSL、常见标准化矩阵、稀疏大矩阵及配置的 CPU/GPU 路径。
5. 修复发布阻断项，在发布分支取得 CI 通过结果，对齐代码/数据来源记录，并发布版本匹配的私有 GitHub Release、安装包和文档。

实验得到阴性结果，只要冻结设计、对照和来源记录完整，也可以通过评价交付门槛。任务仍在运行、准备了清单、单元测试通过或候选包装成功，都不能替代相应科学验收。
