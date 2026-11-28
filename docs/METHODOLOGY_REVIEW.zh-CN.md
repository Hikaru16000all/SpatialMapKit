# SpatialMapKit 同行评审逐条裁决

评审核对的版本为 [`e4ed60c`](https://github.com/Hikaru16000all/SpatialMapKit/tree/e4ed60c)，内部发行版为 0.1.0。下列判断依据已提交的源码、发行记录和冻结实验。相同的一项主张可能同时包含正确的观察、需要订正的数字，以及要靠新数据才能回答的问题。

**项目目前能回答的问题**是，在给定空间 RNA、参考 RNA 和已知空间单元的条件下，能为哪些位置选到互不重复的参考细胞，并把所选细胞的配对实测值按 ID 追溯到源矩阵。独立留出 RNA 检验了三个具体案例。现有 ATAC 和蛋白结果不足以支持把转移值当成可靠的组织预测。映射器与独立评价器分开、如实保存阴性结果，是后续实验可以继续使用的两项设计。[研究结果与完整分母](RESEARCH_RESULTS.md)

## 1. 生物学假设和适用范围

| 意见 | 裁决与依据 |
|---|---|
| A1 · 无放回分配会放大参考组成偏差 | **成立，有可计算的下界。** 假定查询和参考有可比、互斥的类型标注，类型 `t` 的查询数为 `q_t`、参考数为 `r_t`。若要填满全部查询，至少 `Σ_t max(0, q_t − r_t)` 个查询无法得到同类型参考，因为每类最多可供应 `r_t` 次。某类有 40 个查询、10 个参考，至少 30 个会跨类型。若候选边禁止跨类型，任务可能无解。算法对所有位置作全局分配。这个下界说明风险何时必然出现，真实切片错配率还需要独立标签测量。[分配实现](../src/spatialmapkit/matching.py) |
| A2a · 空间蛋白未恢复 | **在 A02677B5 子样本成立。** 10,000/208,332 个空间单元、82/100 个分箱、37 个靶标。Pearson 映射的靶标中位 Spearman 为 0.04265，Tangram 为 −0.00243。各自的 99 次置换零分布 95 分位数为 0.04625、0.04055，单侧 p 为 0.08、0.50。评审引用的 0.0232 是一次随机分配。正式检验均未检出空间关联。跨平台标定与单个来源限制了原因判断。[蛋白结果与置换检验](A02677B5_PROTEIN_PATTERN_RESULTS_20261114.md) |
| A2b · 空间 ATAC 接近随机 | **效应很小，“所有方法均未超过随机对照”过强。** GSE205055 的 P21 主切片、P21 重复切片和 P22 切片中，Pearson、cosine 的平均逐峰相关约 −0.000062 至 0.000356，检测 AUROC 约 0.500。每个 20 µm 空间单元仅分到一个 P14 参考细胞，存在组织阶段和混合单元差异。Slide-tags 的 scVI 平均 AUROC 为 0.51317，另一个严格评估中的 Pearson 为 0.51362，略高于其两个零分布 95 分位数 0.50122、0.50148。后者有微弱信号，其实用价值尚无证据。[GSE205055 三张切片](SPATIAL_RNA_ATAC_TRANSFER.md) · [Slide-tags 对照](SLIDETAGS_EVALUATION_DESIGN.md) |
| A3 · RNA 方法缺乏通用选择准则 | **成立。** M068 上 Tangram 唯一分配的平均留出基因 Pearson 为 0.11717，超过两种随机分配对照。在 Slide-tags 上为 −0.01886，两种对照的**上尾** p 都是 1.00，只能据此判断它未通过优于对照的检验。该子集的 scVI 为 0.18203，只有 3,638/7,320 个留出特征在方法和对照中共同有定义。DBiT-Plus 的另一结果为 Celloc 0.013228。对新数据，应先预留实测空间基因并报告可评价比例。以上结果不能直接排出跨数据集名次。[RNA 资格与阈值](CELL_UNIQUE_ROUTE_QUALIFICATION_20261118.md) · [三项结果](RESEARCH_RESULTS.md#held-out-rna-recovery) |
| A4 · 常用标准化表达无法输入 | **含负值的表示确受限。** 读取器要求有限、非负。非负 `log1p` 可以通过数值检查，带负值的 z-score、SCTransform Pearson 残差以及某些 CLR 或批次校正表示会被拒绝。只有整数检查也不能证明上游提供了原始计数。使用者应从已保存的实测层准备输入，写明预处理和单位，scVI 另须满足计数要求。[数据读取](../src/spatialmapkit/data.py) · [准备 AnnData](USER_GUIDE.md#prepare-the-anndata-inputs) |

## 2. 外部方法与对照公平性

| 意见 | 裁决与依据 |
|---|---|
| B1 · Tangram 解码、密度先验和训练预算改变解释 | **解码的影响已有直接对照。** M068 用同一份原生分数、同一组 30 个留出基因，原生软投影为 0.22930，唯一分配为 0.11717。某一空间单元对所有参考都给出相同正分时，默认 `reject` 将该行排除在解码之外，`retain` 保留原分和并列关系。A02677B5 的 20 轮不能证明收敛，M068 使用 1,000 轮。参数记录也有错误。适配器传入 `rna_count_based` 先验，1.0.4 上游将默认密度权重 0 改为有效值 **1**，适配器元数据仍写 0。现有结果没有隔离密度权重、训练轮数对蛋白的影响。[原生软投影对照](M068_ANIMAL12_TANGRAM_FEATURE_HOLDOUT_RESULTS_20261117.md) · [已订正的适配说明与上游版本](TANGRAM_ADAPTATION.md) |
| B2 · scVI 打分为项目改编，缺少消融 | **成立，其中潜变量维度可配置。** 在联合查询与参考的共享训练基因计数上拟合 scVI，以来源为批次变量。当前训练使用 128 个隐藏单元、一层、ZINB、全量训练、无验证集或早停。不筛 HVG。潜变量维度默认 10，可设为 2–256。用后验均值的负平方欧氏距离给候选配对打分，是项目自己的选择。现有案例无法区分距离选择、基因筛选、训练充分程度各自的影响，也不能单凭训练设定断言过拟合。[参数与打分](../src/spatialmapkit/scvi_adapter.py) · [scVI 适配记录](SCVI_LATENT_ADAPTATION.md) |
| B3 · 方法覆盖不足 | **支持有限，候选退出原因不同。** DBiT-Plus 上 Celloc 已完成。SWOT 在 24 小时上限终止，SIMO 在运行前受资源和任务证据限制，CytoSPACE 原生抽样会缩减冻结参考池。DistMap 已运行原生打分，遇到参考中恒零的 `Avpr2` 后输出全 1，无法给出有效映射。SpaTrio 缺可准入的配对数据与预算，CellMap 已关闭。Polyomino 有可评价结果但未通过冻结阈值。第二条互补的空间点路线仍待验证。这些状态不能合并成一个性能排名。[候选与裁决](ACCEPTANCE_MATRIX_20261118.md) · [DistMap 记录](DISTMAP_ADAPTATION.md) · [方法选择记录](METHOD_SELECTION.md) |

## 3. 内存、规模与硬件

| 意见 | 裁决与依据 |
|---|---|
| C1 · 稠密计算限制切片规模 | **稠密瓶颈成立。** 查询数 `Q`、参考数 `R` 时，仅完整 float64 分数就需 `8QR` 字节。各十万时为 80 GB（74.5 GiB），另需支持矩阵和求解空间，空间点还可能按容量展开。稠密路径调用矩形指派求解器，外部支持边图另有稀疏二分图求解。全流程耗时不能统一写成一个立方复杂度。已有一万查询 × 十万参考的合成资源记录，整张百万细胞切片仍缺实测。[求解与预估](SPARSE_COMPARATORS.md) · [规模记录](RESEARCH_RESULTS.md#engineering-results) · [SciPy 矩形指派](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.linear_sum_assignment.html) |
| C2 · 单侧稀疏可能转稠密 | **成立，影响因评分方法而异。** 只要一侧稀疏，cosine 就先转双方为 CSR。Pearson 仅在双方均稀疏时走稀疏输入分支，混合输入会将稀疏侧物化。两种评分仍保留完整的空间 × 参考分数。指南现列出三种输入组合，并提示先运行 `inspect` 阅读内存预估。[实现](../src/spatialmapkit/methods.py) · [输入存储表](SPARSE_COMPARATORS.md) |
| C3 · 适配器限 CPU，空间点方法耗内存 | **成立，Celloc 的峰值比评审所引更高。** Tangram 和 scVI 适配器限定 CPU。DBiT-Plus Celloc 产生分数和随后映射的进程树采样峰值分别为 **169.69 GiB**、**160.46 GiB**。约 110,370,000 KiB 是运行中单进程快照。SIMO 的 42.94 GB 是 73,260² 个 float64 的单个矩阵估算，尚无该案例的总峰值或实跑 OOM。GPU 对速度和结果的影响需要分别测量。[Celloc 分阶段实测](CELLOC_ADAPTATION.md) · [SIMO 准入记录](ACCEPTANCE_MATRIX_20261118.md) |

## 4. 安装、架构与容量来源

| 意见 | 裁决与依据 |
|---|---|
| D1 · README 的 `.lock.txt` 导致安装失败 | **在所核对版本中不成立。** 中英文首页都用实际存在的 `environments/core-linux-py312.lock`。用户指南的安装链接实际指向首页已经不存在的 `#run-from-source`。已改为安装指南的有效章节，并在两个首页直链锁文件。发行记录已有指定环境的安装验收。[核心锁文件](../environments/core-linux-py312.lock) · [正确的安装入口](SETUP_AND_OPERATIONS.md#run-from-source) |
| D2 · 依赖过多且版本严格 | **可选方法负担属实。** 审阅版本有 17 份 `.lock`。核心示例只需一份。固定的 Tangram 1.0.4 与 scvi-tools 1.2.1 各有独立运行环境，源码会核对版本。DistMap 的 R 运行时和 CytoSPACE 的旧依赖影响各自路线。首页和指南已标明首次使用时实际需要的环境。[环境目录](../environments/) · [操作说明](SETUP_AND_OPERATIONS.md) · [外部方法记录](METHOD_SELECTION.md) |
| D3 · 模块分散，Agent 调度文件混入核心 | **目录的查找成本可见，耦合程度需按调用关系判断。** 包内有 113 个 Python 模块，其中 36 个以 `_worker.py` 结尾。专用数据准备脚本与通用模块同目录。根目录有 `AGENTS.md`，`mcp_server.py` 位于 `src/spatialmapkit/`。CLI 教程能独立运行，MCP 是另一入口。模块数和目录名不能证明代码生成方式或数值错误。[包目录](../src/spatialmapkit/) · [CLI 教程](USER_GUIDE.md#3-try-the-bundled-examples) · [MCP 入口](../src/spatialmapkit/mcp_server.py) |
| D4 · 用户必须自己估算 spot 容量 | **通用数据确实需要可信计数，CSV 并非唯一输入。** 可直接给容量数组及其来源。CSV 导入要求至少八列，并要求选定分区与空间 ID 对齐。DBiT-Plus 已按配准的 CellScape 成像细胞计数，得到 1,991 个点、9,814 个位置。Visium 标签重叠另有工具可供检查，组织配准和计数口径仍须验证。没有可信计数时，不能声称恢复了每点确切的细胞名单。[容量 CSV](../src/spatialmapkit/capacity.py) · [配置解析](../src/spatialmapkit/workflow.py) · [实测容量案例](DBITPLUS_SPOT_CAPACITY.md) · [图像重叠工具](SEGMENTATION_SPOT_AGGREGATION.md) |

## 5. 许可、持续集成、来源与教程

| 意见 | 裁决与依据 |
|---|---|
| E1 · 缺少仓库级开源许可证 | **成立，影响对外复用。** 仓库为私有，根目录无项目许可证，`pyproject.toml` 没有 `license` 字段。现状没有向公众授予项目级开源许可。第三方代码须逐项查看其条款。发表要求与文章类型有关，见下方期刊政策。[打包声明](../pyproject.toml) · [Celloc 条款记录](CELLOC_ADAPTATION.md#source-and-license) · [GitHub 许可说明](https://docs.github.com/en/repositories/managing-your-repositorys-settings-and-features/customizing-your-repository/licensing-a-repository) |
| E2 · 缺少可查看的分支 CI | **仓库内的 GitHub Actions 缺口成立。** 审阅版本有 56 个测试模块，未跟踪 `.github/workflows`。历史发行验收有版本和运行记录。仓库未提供可据以判断每次 `main` 变更的 CI 状态。提交量、星标、贡献者人数不能回答某个提交是否通过测试。在现有私有范围内即可先做 CI。[测试目录](../tests/) · [发行验收](RELEASE_ACCEPTANCE_0.1.0.md) |
| E3 · scVI 运行来源与 543 个细胞的去向 | **运行来源和逐细胞溯源确有缺口。** 映射时基于 `f73892f` 的工作树带有未提交改动，项目记录将差异定位在独立评价器。零分布评价在干净的 `7a46109` 上运行。Broad 报告 2,535 个细胞，eSpatial 导出有 1,992 个，分成 664 个查询和 1,328 个参考。已按类别核对差额。导出保留肿瘤与 T 细胞，门户中的 pDC、mDC、myeloid、mono-mac 和 plasma 五组共 543 个。仍缺逐细胞条码对应、筛选记录和完整预处理链。结果适用于该导出子集。[运行记录](CELL_UNIQUE_ROUTE_QUALIFICATION_20261118.md) · [类别对账与来源](METHOD_SELECTION.md#spatial-rnaatac-candidate-slide-tags-melanoma) |
| E4 · 缺少端到端的空间生物学 Notebook | **成立。** 审阅版本未跟踪 `.ipynb`。现有 CLI 教程可完成合成数据映射、转移和独立评价，另有真实数据配置。面向生物学家的真实切片教程还需要在同一坐标上展示预先指定的 marker、留出预测、实测及误差，并给出数据取得方式。[现有教程](USER_GUIDE.md) · [建议交付的教程](VALIDATION_PRIORITIES.zh-CN.md#可复用性与发布准备) |

期刊政策不能推出某个稿件的编辑决定。*Genome Biology* 明确要求其发表的方法和软件将源码存入公开仓库及可分配 DOI 的仓库。*Nature Methods* 的代码与算法政策要求提供复核所需材料。*Bioinformatics* 的 Application Notes 要求软件或数据免费向非商业用户提供，软件在发表后可获取两年。选择投稿类型后应按相应条款准备代码、数据与授权。[Genome Biology 编辑部](https://link.springer.com/article/10.1186/s13059-021-02299-x) · [Nature Methods 编辑政策](https://www.nature.com/nmeth/editorial-policies) · [Bioinformatics 作者指南](https://academic.oup.com/bioinformatics/pages/author-guidelines)

上述 A1 的下界适用于 0.1.0 按原始参考 ID 严格去重的规则。下一版已选定 CytoSPACE 式按类型补采。原始参考可以复用，每个抽样实例只分配一次，类型内覆盖率和空间预测精度另作实测。项目同时加入核分割容量、RNA 容量估计及独立模态验证。[下一版项目完成计划](VALIDATION_PRIORITIES.zh-CN.md)
