# SpatialMapKit 0.1.0 内部正式版：紧急完成计划

## 目标与原则

目标是在满足 `docs/REQUIREMENTS.md` 全部强制条款的前提下，尽快完成内部正式版。计划采用并行工作流、复用已有证据和明确止损点。紧急程度改变执行顺序和等待方式，不改变验收标准，也不把失败证据改写成通过。

项目只有在验收矩阵中所有强制项均有直接证据、发行包与版本一致时才能标记完成。若外部材料或合格方法路线无法在本轮取得，项目完成日期受该条件限制；其余可独立工作仍须完成，最终报告要写明唯一或少数剩余阻断项和解除条件。

## 2026-11-19 执行顺序更新

后续执行按 `IMPLEMENTATION_STATUS.md` 的“Revised-plan execution checkpoint”推进，取代本文早前的 CelLink→DistMap 运行顺序。先完成细胞级评价核验、真实容量案例筛选和模态裁决；spot 候选必须按适用于当前任务的排序与资源/许可准入逐条审查。CelLink 只有在得到任务匹配的筛选依据后才进入计算队列。若候选最终获准，重型计算串行执行，每个候选最多 8 个线程、总预算不超过 24 小时，并保留至少一半的当前可用内存。本文的强制验收标准、止损纪律和发行完成判定继续有效。

## 对现行思路的审查结论

现行计划已要求停止无限扩张候选，也正确要求保留阴性结果，但关键路径有四处需要纠正：

1. **Spot 路线数量不够，且当前没有候选获准运行。** 注册表和定向公开数据筛查只找到 DBiT-Plus 一个符合来源支持容量的案例；HER2ST A1 的容量是估计值，Tonsil 与 Spatial-Mux 是 grid pixels，新增的两份 GSE308167 CODEX 表对应案例都大于 DBiT-Plus，且配对矩阵轴尚未审计。Tangram 在 DBiT-Plus 的冻结留出指标为负，TangramRefinement 超预算；Polyomino 精确发行包许可不明；CytoSPACE 上游会先按容量总数抽样，原生路径不覆盖完整参考候选轴；Celloc 超出全案例资源界限，SpaTrio 缺合格配对空间多组学案例，SWOT 超预算。936-task 排序只形成筛查顺序，不证明任务适配或资格。CelLink 与 DistMap 的现有结果/预检不构成本任务的选择依据，不得因此提交重型任务。解除阻断须满足验收矩阵列出的两种证据路径之一。
2. **蛋白证据的状态需要纠正，而不是继续搜索。** A02677B5 的 37 个预定靶标已由 GSE186078 补充抗体表与 BioLegend 官方 199901 条码/克隆表逐项链接。它关闭“至少一个符合任务假设的实测空间蛋白案例”最低门槛，但模式结果为弱/近零，不构成方法资格；单空间来源、预混面板差异与无校准限制仍须披露。C04776D6 与 UnumLocalia 不再是本版关键路径，不追加材料索取或候选搜索。
3. **不能把环境安装状态当作方法准入，也不能忽略共享重型任务。** CytoSPACE 已在项目自有 Python 3.9 环境中通过导入及依赖检查。已查明其上游原生流程在成本计算前按类型抽样至总容量；全池算分后接入项目解码器属于另一个适配算法，不是删除插件截断。2026-11-19 09:45 UTC 的 gs150 快照仍有高 CPU BWA、CelLink cohort clustering 和 Celloc mapping 任务，故共享重型任务门槛关闭。未来若出现已通过任务适配筛查的候选，仍须核对冻结输入/新输出路径、完整轴与动态资源预检，并至少保留一半可用内存；不得触碰无关运行。
4. **细胞级证据存在口径不一致。** 项目要求限定任务和场景的合格路线，并未要求每条路线都跨两个来源，也未要求留出 RNA 证明身份真值。Tangram M068 与适配 scVI Slide-tags 的结果可进入路线资格裁决，但资格只可覆盖各自已验证的样本、输入和公开披露的适配。来源处理链若影响输入语义或结果解释，补查该具体环节；不得以坐标单位等与矩阵恢复无关的问题扩大阻断，也不得将恢复结果写成真实身份准确率。

## 工作流和时限

下列时限从计划获执行之时起按工作日计算。目标是 **2 个工作日内关闭全部不依赖新生物学候选的产品、工程和文档事项**，并行启动干净安装与发行包准备。合格 spot 路线是 0.1.0 正式发行的强制科学门槛，不设以停止报告替代的“项目完成”日期。若 2 日内未取得可准入路线，则立即停止候选扩展，交付一份开发状态的停止报告，明确项目仍未完成、唯一阻断项、已完成事项及精确解阻条件；收到能改变准入结论的新证据后继续。此报告是阶段性收尾，不是项目完成或正式发行。任何长任务均使用现有监督器、资源上限和可追溯日志；远端断连时停止远端操作，恢复后先重新核实进程和产物。

### 已完成的首轮裁决（2026-11-18）

- `cell_unique`：M068 Tangram 与严格 Slide-tags scVI 已分别按命名样本和冻结留出 RNA 证据通过窄范围路线门槛。沿用的 Slide-tags Tangram mapping 已完成监督式配对转移和评价。四方法在共同 3,986 个相关特征上的 mean Pearson 为 Pearson 0.14270、Cosine 0.14117、Tangram −0.01685、scVI 0.16663；该比较不测量身份真值。
- `spot_capacity`：DBiT-Plus Tangram 负结果和 TangramRefinement 首个 loss 超预算均保留。Polyomino、CytoSPACE、Celloc、SpaTrio 和 SWOT 的准入阻断已分别记录。没有合格的更小真实容量案例，也没有第二条具备任务适配选择依据的候选路线。CytoSPACE 环境现已安装并通过依赖检查；上游原生流程在算分前即按总容量抽样，因此不能满足全参考候选轴，改为全池算分再用项目解码器则属于另一种适配流程。不要将旧版 CelLink/DistMap 试验配置解释为当前获准任务。
- RNA 已有 M068 和 SCP2176/eSpatial 两个来源的窄范围证据；Slide-tags ATAC 保留 near-chance 阴性结果。A02677B5 的 37 目标试剂链接已核实，最低空间蛋白案例门槛关闭；该单来源负向模式结果不资格化任何方法。
- 包版本仍为 `0.1.0.dev1`。新会话 MCP/Skill、发行范围 Linux/WSL2 安装、最终验收表仍需签收。任何科学强制门槛未关闭前不冻结版本或打正式标签。

### 第 0 阶段：首个 2 小时锁定事实和决策

1. 核对当前提交、工作区、CytoSPACE 项目环境、细胞级四方法评价、路线筛查矩阵及正式产物。只核对会改变执行决策的事实，不重做历史审查。2026-11-19 已确认 CytoSPACE 导入及依赖检查通过，四方法评价 4/4 完成。
2. 更新验收矩阵，每项标为“已通过、一次定向补证、硬阻断、待外部条件”之一，并链接现成证据。蛋白最低案例门槛已关闭，不再占关键路径。
3. 对 `cell_unique` 的 Tangram M068 和 scVI Slide-tags 分别按预先冻结的主要指标、空分布、覆盖、不确定性、完整轴和适配披露作资格裁决。检查来源处理链时仅追查会改变输入有效性或数值解释的项目。结论按具体方法、样本和适配限定，不要求每条路线跨来源重复。
4. 依 936-task 分析与当前 case inventory 完成任务适配筛查，先核对更小真实容量案例，再逐条审查互补机制候选的 exact-version license、完整参考支持、实测端点匹配和资源可行性。CelLink 仅当 task-fit 选择证据成立后才可入队；DistMap 不因 48 GiB 预检或 47-feature 排除列表自动入队。任一候选不满足任务契约即停止，不调参或换样本。

**出口：** 两条 cell 路线有明确资格结论；蛋白范围与限制已准确落表；spot 案例与候选筛查已关闭，并明确没有具备依据的计算队列项时不得发起重型运行；写明解除阻断所需的准确容量数据或任务匹配方法证据。

### 第 1 阶段：并行关闭科学门槛，最多 2 个工作日

#### A. `spot_capacity` 两条互补路线（关键路径）

1. 保留 Tangram 的负结果和 TangramRefinement 的资源失败。不得重复这两项运行。
2. 将 936-task 结果只用作筛查顺序：TangramRefinement 后看同族 Tangram，随后审查 Polyomino 的精确发行许可及解码机制；若不准入，再按完整参考支持、任务端点和资源要求审查 CytoSPACE、Celloc 及 SpaTrio/SWOT。每项结论绑定到所审查的确切版本、输入和 endpoint，不从其他 case 的排名或 ARI 直接推断适配。当前审查未产生合格互补对，因此不启动 CelLink、DistMap 或其他 spot 重型方法。
3. 只有当一条候选路线同时通过 case admission、task-fit selection、方法版本/许可、完整轴、资源和预先声明的评价设计后，才可排入执行队列。CelLink 的 CAROTID region-label ARI 不能代替 DBiT-Plus 的任务适配选择证据；安装、预检和冻结旧 config 也不够。若无候选合格，按 `REQUIREMENTS.md` 保留 spot 两路线未通过，列出解除审查所需的具体来源支持容量数据或方法证据。
4. 不以增加候选数为进度。只在新证据有可能改变当前准入裁决时重开对应的单项审查；不做无目标的外部搜索或样本挑选。

#### B. RNA、ATAC 与蛋白实测证据

1. 复核 M068 与 SCP2176/eSpatial 两个独立来源的来源关系和已冻结 RNA 结果。Pearson 基线的两个来源结果支持项目级窄范围跨来源 RNA 信号；不把结果合并为一个分数，也不把 comparator 当作推荐路线。
2. 对 Slide-tags ATAC 只核实配对 ID、峰链接、空间单位和独立实测链条。若链条成立，保留 near-chance 作为有效阴性结果；若某个直接链条缺失，只补该项，不重跑已完成的映射。
3. 采用 A02677B5 既有冻结评价作为最低实测空间蛋白案例；保留 37/37 个体试剂链接、82/100 bins、阴性模式结果、单来源与无校准限制。不要重跑映射或评价，也不追加 C04776D6、UnumLocalia 搜索。
4. 将“案例存在”“试剂链接”“空间模式表现”“跨来源泛化”“方法资格”分别报告；最低案例项通过不代表后四项通过。

**阶段出口：** 两类任务的路线资格和三种模态证据边界均有直接结论。蛋白最低案例已满足；spot 两条互补路线仍是首要科学硬阻断。无候选通过准入时，当日关闭盲目候选搜索并记录一个明确停止报告，不把它登记为完成；所有可独立完成的工程和发行准备继续执行。

### 第 2 阶段：并行关闭产品和工程门槛（第 1–2 日收口）

复用当前提交已覆盖的六类平台具名导出、Bin2cell 完整成员关系、NuInsSeg 指定图像核分割证据、任务契约测试、持久化/取消/超时检查和用户自带 DBiT-Plus 工作流。只检查证据是否绑定当前源代码及声明范围；不重跑已满足项。逐项核对未关闭的强制要求；对缺少当前版本证据的事项，只做一项最小代表性补证。不得把“待检查”留到正式打包阶段。

首日即并行处理以下未关闭项，不等待 CelLink：

1. 用已存在的 MCP/CLI/Python 证据核对操作目录、候选目录和代表性错误语义；利用已验证的新 app-server `skills/list` 记录 Skill 服务层发现结果。只对当前版本证据缺口做一次最小补证，不要求不可自动化的桌面 UI 验收成为内部发行前提。
2. 从现有用户自带数据和外部方法开发者记录中各核对一次完整路径，生成流程特有的复现记录；不得重跑生物学映射。
3. 将既有资源限制、取消和超时证据逐条映射到当前强制承诺。只有某项缺少直接证据时，才补对应单项测试，不增加主机重启或任意训练恢复能力。
4. 关闭 10,000 × 100,000 规模要求：`REQUIREMENTS.md` 将“有效技术证据、按方法实测资源边界”列为发行验收项，故这是强制项；但它不要求把旧提交的结果冒充当前版本结果。当前可用的 Pearson/Cosine 实测是历史版本合成阳性对照，只能证明其记录提交上的该特定任务完成，不证明当前源码或任一合格生物学方法支持该规模。README 仅保留可复现的构造/准备命令及其技术范围说明，不宣传当前方法的规模保证。正式包可引用历史证据作为有版本边界的技术证据，同时必须提供逐方法、逐配置的实测资源边界；不得据此推导通用支持规模。只有要增加“当前源码已在 10k × 100k 完成”这一声明时，才需要补一次限定的当前源码验收。当前实现已改为复用得分矩阵、避免第二份稠密目标矩阵，因此旧资源数字不得复制为当前资源数字。

**阶段出口：** 每项工程验收要求均有当前版本证据或明确的强制阻断结论；不因历史文档措辞将已通过项目重复测试。当前版本在干净环境中的 Linux 和 Windows WSL2 安装、用户/开发者流程和 bundle 清单并行准备，并按第 3 阶段做定向复验。

规模门槛的出口是：保留历史提交绑定的合成技术证据，正式材料不作当前版本规模保证，并给出实际准入方法各自的测量边界。当前源码 10k × 100k 复测不是独立硬门槛；若最终发行声明要求当前源码在此规模完成，则在声明冻结前加做一次受限验收。该判断不豁免任何科学或其他发行门槛。

### 第 3 阶段：冻结和交付（最多 1 个工作日；科学门槛全部通过后启动）

只有强制科学与产品门槛全部通过，才将版本从开发状态冻结为 `0.1.0`。随后在同一冻结提交上完成 Linux 与 Windows WSL2 干净安装、发行范围检查、wheel/sdist 内容核验、依赖锁和版本一致性核验。生成最终验收矩阵、用户与开发者指南、平台支持边界、方法资格报告、资源报告和限制清单；审核后提交明确文件并打内部发行标签。

冻结时生成同一个 `SpatialMapKit-0.1.0` release bundle，避免把 wheel 当作全部交付内容。Bundle 至少包含：

- 最终提交构建的 wheel 与 sdist，以及绑定版本、git commit、tag 和文件清单的 bundle manifest。
- `README.md`、用户指南、方法开发者指南、平台支持矩阵、最终验收表、方法资格与限制说明，以及支持该版本声明的模态评价和资源报告。
- Linux/Windows WSL2 核心哈希锁和 MCP 客户端锁；只为最终获准并列入用户指南的方法附带可复现的隔离环境锁。未准入候选的环境锁留在仓库审查记录，不打包成可用方法。
- 用户 cell/spot 模板、支持范围内的格式配置和 SpatialMapKit Skill 源文件。示例配置不得携带生物学输入数据、已有输出或依赖个人机器路径的伪通用默认值。

Bundle 不包含 `data/`、`outputs/`、`runtime/`、缓存、临时日志或未授权的 benchmark 数据。评价与资源报告仅包含支撑验收结论所需的汇总和可追溯 provenance；矩阵和原始数据继续留在已授权的数据存储中。wheel/sdist 本身不含 `docs/`、`examples/` 或 `skills/`，因此必须在同一 bundle 中单独附带这些文件，最终核验 bundle 文件清单和 package 元数据的一致性后，才可称为已交付发行包。

若强制科学门槛仍被阻断，则只交付开发状态的停止报告和已完成的无依赖事项，版本保持开发状态，不打正式版标签，也不宣称项目完成。解阻条件应限于以下可核验材料之一：找到规模更小且具有来源支持整数容量、完整配对参考矩阵轴、独立实测评价端点的案例；或为 DBiT-Plus 找到有任务匹配依据的互补方法，并通过精确版本许可、完整参考支持、冻结评价设计和资源准入。等待期间不扩展候选搜索，也不重复计算。当前 gs150 重任务仍在运行，因此本轮不启动 CytoSPACE 全池实验性适配；该适配会绕过其原生细胞类型配额设计，改变方法机制，且单次 DBiT-Plus 留出 RNA 不能建立身份准确性。它仅在将来有明确方法学论证、冻结单独适配声明与评价目标后重新审查。

## 执行纪律与完成判定

- 每项工作启动前标注它关闭的验收行、直接证据、停止条件和负责人；没有验收去向的工作不启动。
- 一轮定向核验后仍缺证据时，除非出现新线索，否则停止该项。一个阴性结果只关闭对应冻结案例，不触发调参、换样本或新增一批候选。
- 候选排序只用于分配有限筛查资源，准入、科学资格和项目完成状态分别记录。运行成功、环境安装、完整输出和高指标均不能单独代表资格。
- 结果按真实测量范围表述。留出 RNA 支持命名样本上的表达恢复；它不证明身份准确、跨供体泛化或其他模态性能。
- 执行时先核对现场状态，再依此计划推进。远端长任务遵守仓库 `AGENTS.md`；代码修改做关联验证并提交，文档修改审阅差异并按项目规则记录。

项目最终完成的必要条件仍是 `docs/REQUIREMENTS.md` 的全部强制要求通过，并且发行包、冻结源码、文档、版本和标签能够相互追溯。计划时限是执行目标，不构成降低验收门槛的授权。

### Historical DistMap reopening decision (2026-11-18; superseded 2026-11-19)

The former plan reopened one DistMap trial based on a 48 GiB preflight, a 19.8-hour linear extrapolation and a 47-feature exclusion list, conditional on a CelLink run. Those facts remain resource/preparation evidence only. The 2026-11-19 revised case/task-fit screen supersedes the execution authorization: neither CelLink nor DistMap enters the queue on those facts alone. The 936-task ranking is only a shortlist; the existing CelLink endpoint results do not establish selection fit for this frozen DBiT-Plus task. Reopen either route only if new task-matched selection evidence passes the current case, method, complete-axis, license and resource gates.

At the 2026-11-18 15:20 UTC live check, CytoSPACE environment installation PID 62764 remained active at about 96.7% CPU and 15.5 GiB RSS. This is a historical host snapshot. A 2026-11-19 09:45 UTC check confirmed the project-owned uv-installed CytoSPACE Python 3.9 environment imports successfully and passes `pip check`; its 9,814-reference truncation remains the task blocker. That newer check also found active high-CPU BWA, CelLink cohort clustering and Celloc mapping jobs. Preserve them and keep the shared-heavy-job gate closed.
