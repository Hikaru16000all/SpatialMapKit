# SpatialMapKit 0.1.0 内部正式版：紧急完成计划

## 目标与原则

目标是在满足 `docs/REQUIREMENTS.md` 全部强制条款的前提下，尽快完成内部正式版。计划采用并行工作流、复用已有证据和明确止损点。紧急程度改变执行顺序和等待方式，不改变验收标准，也不把失败证据改写成通过。

项目只有在验收矩阵中所有强制项均有直接证据、发行包与版本一致时才能标记完成。若外部材料或合格方法路线无法在本轮取得，项目完成日期受该条件限制；其余可独立工作仍须完成，最终报告要写明唯一或少数剩余阻断项和解除条件。

## 2026-11-19 执行顺序更新

后续执行按 `IMPLEMENTATION_STATUS.md` 的“Revised-plan execution checkpoint”推进，取代本文早前的 CelLink→DistMap 运行顺序。先完成细胞级评价核验、真实容量案例筛选和模态裁决；spot 候选必须按适用于当前任务的排序与资源/许可准入逐条审查。CelLink 只有在得到任务匹配的筛选依据后才进入计算队列。本文的强制验收标准、止损纪律和发行完成判定继续有效。

## 对现行思路的审查结论

现行计划已要求停止无限扩张候选，也正确要求保留阴性结果，但关键路径有四处需要纠正：

1. **Spot 路线数量不够。** 当前只冻结了一次 CelLink DBiT-Plus 试验。即使试验通过，也只能提供一条 spot 路线；验收要求两条机制互补路线。Tangram 在同一案例低于随机对照。并行的 Polyomino 准确发行物核验和 Celloc 完整路径资源审查已完成，两者均未通过准入。不得重复这两项审查或无证据扩大名单。CelLink 若完成仍不能关闭两路线要求；只有出现能改变准入结论的新许可、完整参考支持或方法资源证据时才重开互补候选。
2. **蛋白证据的状态需要纠正，而不是继续搜索。** A02677B5 的 37 个预定靶标已由 GSE186078 补充抗体表与 BioLegend 官方 199901 条码/克隆表逐项链接。它关闭“至少一个符合任务假设的实测空间蛋白案例”最低门槛，但模式结果为弱/近零，不构成方法资格；单空间来源、预混面板差异与无校准限制仍须披露。C04776D6 与 UnumLocalia 不再是本版关键路径，不追加材料索取或候选搜索。
3. **不能把环境安装状态当作方法准入，也不能忽略共享重型任务。** CytoSPACE 安装结果不能修复其参考池缩减问题。CelLink producer 需要独立锁定环境，并在冻结输入与新输出路径核实、无共享重型任务、动态预检保留至少一半可用内存后启动。2026-11-18 13:23 UTC 检查时 gs150 有 72 个 CPU、约 474 GiB 可用内存、负载约 3.5，但 CytoSPACE 安装进程和另一项单 CPU `run_come.py` 仍活动，CelLink 环境尚未创建；因此没有启动 producer。安装终态后仍须重新核验全部条件。
4. **细胞级证据存在口径不一致。** 项目要求限定任务和场景的合格路线，并未要求每条路线都跨两个来源，也未要求留出 RNA 证明身份真值。Tangram M068 与适配 scVI Slide-tags 的结果可进入路线资格裁决，但资格只可覆盖各自已验证的样本、输入和公开披露的适配。来源处理链若影响输入语义或结果解释，补查该具体环节；不得以坐标单位等与矩阵恢复无关的问题扩大阻断，也不得将恢复结果写成真实身份准确率。

## 工作流和时限

下列时限从执行开始计算，按连续工作日计，目标是 **5 个工作日内完成所有可控事项并完成 0.1.0 交付**；若强制科学门槛仍无合格证据，则第 5 日交付可审计的未完成报告，不能把计划截止日说成项目完成。并行工作在各自条件满足时启动，不等待阶段编号顺序。任何长任务均使用现有监督器、资源上限和可追溯日志；远端断连时停止远端操作，恢复后先重新核实进程和产物。

### 已完成的首轮裁决（2026-11-18）

- `cell_unique`：M068 Tangram 与严格 Slide-tags scVI 已分别按命名样本和冻结留出 RNA 证据通过窄范围路线门槛。沿用的 Slide-tags Tangram mapping 已完成监督式配对转移和评价。四方法在共同 3,986 个相关特征上的 mean Pearson 为 Pearson 0.14270、Cosine 0.14117、Tangram −0.01685、scVI 0.16663；该比较不测量身份真值。
- `spot_capacity`：DBiT-Plus Tangram 负结果和 TangramRefinement 首个 loss 超预算均保留。精确 PyPI `Polyomino-sc==1.0.1` sdist 内无许可文件，`PKG-INFO` 为 `UNKNOWN`，不得安装或运行；Celloc 全参考源码路径的 39.98 GiB 距离矩阵及每 epoch 约 10.7 万亿 MAC 超出冻结预算，不启动长训练。两项审查均不重复。CelLink 一次试验的输入、容量和 mapping 配置已冻结，但专用环境不存在，且最近检查时共享重型任务仍活动。
- RNA 已有 M068 和 SCP2176/eSpatial 两个来源的窄范围证据；Slide-tags ATAC 保留 near-chance 阴性结果。A02677B5 的 37 目标试剂链接已核实，最低空间蛋白案例门槛关闭；该单来源负向模式结果不资格化任何方法。
- 包版本仍为 `0.1.0.dev1`。新会话 MCP/Skill、发行范围 Linux/WSL2 安装、最终验收表仍需签收。任何科学强制门槛未关闭前不冻结版本或打正式标签。

### 第 0 阶段：首个 2 小时锁定事实和决策

1. 核对当前提交、工作区、CytoSPACE 安装终态、CelLink 环境和输出目录、四方法评价状态及正式产物。只核对会改变执行决策的事实，不重做历史审查。
2. 更新验收矩阵，每项标为“已通过、一次定向补证、硬阻断、待外部条件”之一，并链接现成证据。蛋白最低案例门槛已关闭，不再占关键路径。
3. 对 `cell_unique` 的 Tangram M068 和 scVI Slide-tags 分别按预先冻结的主要指标、空分布、覆盖、不确定性、完整轴和适配披露作资格裁决。检查来源处理链时仅追查会改变输入有效性或数值解释的项目。结论按具体方法、样本和适配限定，不要求每条路线跨来源重复。
4. 确认 CelLink 案例的冻结配置、完整 73,260 参考轴、容量来源、动态峰值内存余量、监督器预算和评价设计。原定 48 GiB、单 CPU、24 小时及完整图支持作为止损边界；任一硬门槛不通过即停止该试验，不调参或换样本。

**出口：** 两条 cell 路线有明确资格结论；CelLink 可运行或有明确停止理由；蛋白范围与限制已准确落表；spot 第二路线的现有准入状态及可改变它的证据已明确，不启动无依据候选搜索。

### 第 1 阶段：并行关闭科学门槛，最多 2 个工作日

#### A. `spot_capacity` 两条互补路线（关键路径）

1. 保留 Tangram 的负结果和 TangramRefinement 的资源失败。不得重复这两项运行。
2. CelLink 在完整支持和资源预检通过后运行一次冻结 DBiT-Plus 任务。一次性完成预定的留出 RNA 评价、Pearson/Cosine 比较、两个 99 次随机对照、覆盖与不确定性、精确容量和参考唯一性审计及资源报告。阴性结果或超预算即关闭该案例。
3. **互补候选准入裁决已完成。** Polyomino sdist 许可不明，Celloc 全路径明显超出当前预算；两者均关闭。不能将继续增加候选当成当前阶段工作。CelLink 成功最多补一条 spot 路线；若已有候选仍不合格，按 `REQUIREMENTS.md` 保留 spot 两路线未通过，并列出重开审查所需的具体上游许可、完整参考支持或可执行资源条件。
4. 若 CelLink 和一个互补候选均未进入正式评价，使用已有审查结果停止扩展相似候选搜索，列出解除阻断所需的具体许可、算法支持或资源条件。只有出现能改变准入结论的新证据，才重开候选。

#### B. RNA、ATAC 与蛋白实测证据

1. 复核 M068 与 SCP2176/eSpatial 两个独立来源的来源关系和已冻结 RNA 结果。Pearson 基线的两个来源结果支持项目级窄范围跨来源 RNA 信号；不把结果合并为一个分数，也不把 comparator 当作推荐路线。
2. 对 Slide-tags ATAC 只核实配对 ID、峰链接、空间单位和独立实测链条。若链条成立，保留 near-chance 作为有效阴性结果；若某个直接链条缺失，只补该项，不重跑已完成的映射。
3. 采用 A02677B5 既有冻结评价作为最低实测空间蛋白案例；保留 37/37 个体试剂链接、82/100 bins、阴性模式结果、单来源与无校准限制。不要重跑映射或评价，也不追加 C04776D6、UnumLocalia 搜索。
4. 将“案例存在”“试剂链接”“空间模式表现”“跨来源泛化”“方法资格”分别报告；最低案例项通过不代表后四项通过。

**阶段出口：** 两类任务的路线资格和三种模态证据边界均有直接结论。蛋白最低案例已满足；spot 两条互补路线仍是首要科学硬阻断。其他强制科学项未通过时，项目仍为未完成，但不得暂停可独立完成的工程和发行准备。

### 第 2 阶段：并行关闭产品和工程门槛（第 1–3 日并行，最迟第 3 日收口）

复用当前提交已覆盖的六类平台具名导出、Bin2cell 完整成员关系、NuInsSeg 指定图像核分割证据、任务契约测试、持久化/取消/超时检查和用户自带 DBiT-Plus 工作流。只检查证据是否绑定当前源代码及声明范围；不重跑已满足项。

首日即并行处理以下未关闭项，不等待 CelLink：

1. 新鲜会话重载 MCP，核对 36 项操作及五个候选与当前注册表一致；核对 CLI、Python、MCP 的代表性操作、结果和错误语义；在新会话确认 Skill 自动发现。
2. 按指南各完成一次用户自带数据和外部方法开发者流程。复用已完成映射，仅补流程特有的可复现记录。
3. 核对资源限制和取消记录。只补当前正式声明所需而历史证据未覆盖的行为，不增加主机重启或任意训练恢复等未承诺能力。
4. 关闭 10,000 × 100,000 规模要求：`REQUIREMENTS.md` 将“有效技术证据、按方法实测资源边界”列为发行验收项，故这是强制项；但它不要求把旧提交的结果冒充当前版本结果。当前可用的 Pearson/Cosine 实测是历史版本合成阳性对照，只能证明其记录提交上的该特定任务完成，不证明当前源码或任一合格生物学方法支持该规模。README 仅保留可复现的构造/准备命令及其技术范围说明，不宣传当前方法的规模保证。正式包可引用历史证据作为有版本边界的技术证据，同时必须提供逐方法、逐配置的实测资源边界；不得据此推导通用支持规模。只有要增加“当前源码已在 10k × 100k 完成”这一声明时，才需要补一次限定的当前源码验收。当前实现已改为复用得分矩阵、避免第二份稠密目标矩阵，因此旧资源数字不得复制为当前资源数字。

**阶段出口：** 每项工程验收要求均有当前版本证据或明确的强制阻断结论；不因历史文档措辞将已通过项目重复测试。

规模门槛的出口是：保留历史提交绑定的合成技术证据，正式材料不作当前版本规模保证，并给出实际准入方法各自的测量边界。当前源码 10k × 100k 复测不是独立硬门槛；若最终发行声明要求当前源码在此规模完成，则在声明冻结前加做一次受限验收。该判断不豁免任何科学或其他发行门槛。

### 第 3 阶段：冻结和交付（最多 2 个工作日；仅在强制项通过后启动）

只有强制科学与产品门槛全部通过，才将版本从开发状态冻结为 `0.1.0`。随后在同一冻结提交上完成 Linux 与 Windows WSL2 干净安装、发行范围检查、wheel/sdist 内容核验、依赖锁和版本一致性核验。生成最终验收矩阵、用户与开发者指南、平台支持边界、方法资格报告、资源报告和限制清单；审核后提交明确文件并打内部发行标签。

冻结时生成同一个 `SpatialMapKit-0.1.0` release bundle，避免把 wheel 当作全部交付内容。Bundle 至少包含：

- 最终提交构建的 wheel 与 sdist，以及绑定版本、git commit、tag 和文件清单的 bundle manifest。
- `README.md`、用户指南、方法开发者指南、平台支持矩阵、最终验收表、方法资格与限制说明，以及支持该版本声明的模态评价和资源报告。
- Linux/Windows WSL2 核心哈希锁和 MCP 客户端锁；只为最终获准并列入用户指南的方法附带可复现的隔离环境锁。未准入候选的环境锁留在仓库审查记录，不打包成可用方法。
- 用户 cell/spot 模板、支持范围内的格式配置和 SpatialMapKit Skill 源文件。示例配置不得携带生物学输入数据、已有输出或依赖个人机器路径的伪通用默认值。

Bundle 不包含 `data/`、`outputs/`、`runtime/`、缓存、临时日志或未授权的 benchmark 数据。评价与资源报告仅包含支撑验收结论所需的汇总和可追溯 provenance；矩阵和原始数据继续留在已授权的数据存储中。wheel/sdist 本身不含 `docs/`、`examples/` 或 `skills/`，因此必须在同一 bundle 中单独附带这些文件，最终核验 bundle 文件清单和 package 元数据的一致性后，才可称为已交付发行包。

若强制门槛仍有外部阻断，则完成一份可交付的“未完成门槛清单”和全部无依赖工作，但版本保持开发状态，不打正式版标签，也不宣称项目完成。等候外部材料期间不继续扩展搜索或重复计算。

## 执行纪律与完成判定

- 每项工作启动前标注它关闭的验收行、直接证据、停止条件和负责人；没有验收去向的工作不启动。
- 一轮定向核验后仍缺证据时，除非出现新线索，否则停止该项。一个阴性结果只关闭对应冻结案例，不触发调参、换样本或新增一批候选。
- 候选排序只用于分配有限筛查资源，准入、科学资格和项目完成状态分别记录。运行成功、环境安装、完整输出和高指标均不能单独代表资格。
- 结果按真实测量范围表述。留出 RNA 支持命名样本上的表达恢复；它不证明身份准确、跨供体泛化或其他模态性能。
- 执行时先核对现场状态，再依此计划推进。远端长任务遵守仓库 `AGENTS.md`；代码修改做关联验证并提交，文档修改审阅差异并按项目规则记录。

项目最终完成的必要条件仍是 `docs/REQUIREMENTS.md` 的全部强制要求通过，并且发行包、冻结源码、文档、版本和标签能够相互追溯。计划时限是执行目标，不构成降低验收门槛的授权。

### Concrete evidence reopening one complementary candidate (2026-11-18)

The earlier bounded-candidate decision excluded DistMap's DBiT-Plus route against an 8 GiB default. The current frozen producer budget is 48 GiB and 24 hours. The pinned adapter's static full-axis preflight estimates 30.15 GB (about 28.1 GiB), and an existing 10.25-billion-comparison M068 run took 645.06 seconds. Linear extrapolation is about 19.8 hours and is explicitly not a runtime guarantee. A read-only frozen-input scan found 47 constant-query features and no reference-threshold failures. This changes the resource screen enough to authorize exactly one frozen DistMap candidate trial, with those exclusions predeclared and verified against the exact inputs. The candidate does not count as admitted or qualified yet. After the current shared-host process ends, run the already frozen CelLink trial first; only if CelLink reaches a terminal state within bounds should the one DistMap trial follow. Both must preserve all 73,260 reference IDs and every query-reference score, pass capacity and exact-uniqueness checks, and complete the paired measured-RNA and two-null evaluation. A failed preflight, timeout, incomplete graph or negative held-out result closes that candidate without tuning or choosing another sample.

At the 2026-11-18 15:20 UTC live check, CytoSPACE environment installation PID 62764 remained active at about 96.7% CPU and 15.5 GiB RSS. Available memory was about 445.5 GiB and free `/data` space about 4.46 TB; the frozen DistMap output root was new. The producer remains unscheduled until the active shared-host job is terminal, then requires a fresh full-support and resource preflight. The existing R 4.3 CytoSPACE benchmark runtime remains distinct from the project-owned environment under construction; neither status changes the CytoSPACE adapter's 9,814-reference truncation.
