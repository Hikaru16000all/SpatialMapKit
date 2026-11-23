# SpatialMapKit 0.1.0 内部正式版：紧急完成计划

## Final closeout (2026-11-23)

The revised internal release is accepted. The second complementary `spot_capacity` route was deferred under the approved scope change; the original scientific thresholds and method qualifications remain intact. Final package acceptance, real-result workflow checks and the `v0.1.0` tag are recorded in [`RELEASE_ACCEPTANCE_0.1.0.md`](RELEASE_ACCEPTANCE_0.1.0.md). The dated checkpoint and execution notes below are historical evidence and do not describe current release status.

## Current verifiable checkpoint (2026-11-22 15:45 UTC)

This checkpoint supersedes the older candidate queue and dated host snapshots below. The release contract remains `docs/REQUIREMENTS.md`; current decisions and evidence are in `docs/ACCEPTANCE_MATRIX_20261118.md` and `docs/IMPLEMENTATION_STATUS.md`.

**Terminal evidence and release decision (2026-11-22 15:45 UTC):** The supervised SWOT producer reached its frozen 86,400-second wall-time limit at about 15:44 UTC. The original supervisor and worker exited; `/data/linzishu/spatialmapkit/logs/dbitplus_spot_rna_holdout_swot_v1.supervisor.log` records `wall time exceeded declared timeout`. Its worker log remains at `Computing transport plan ......`; no score graph or scientific result exists. All inputs and intermediates are preserved. The one bounded 936-task fallback review screened SIMO, the next untried method route after already-qualified Celloc and failed SWOT (Spearman is a comparator). SIMO was not admitted: existing 0.295 localization ACC is simulated shortlist evidence, with no frozen DBiT-Plus measured-RNA result or measured resource profile; the full-reference dense distance matrix alone is about 42.94 GB. No second heavy run is authorized by this plan. CellMap remains closed; SpaTrio lacks an admissible paired multi-omics case and budget. Adapted Celloc is still the only qualified `spot_capacity` route. The 0.1.0 release remains incomplete; preserve the reproducible development wheel/sdist and report the missing second route and candidate evidence gates. Do not tag 0.1.0.

The 10:47 UTC client-side poll did not finish in its 30-second execution window and did not establish a connection failure. The 11:15 UTC SSH check above supersedes the earlier 11:04 snapshot.

**Supervisor contract check (2026-11-22 08:35 UTC):** The `.submitted.json` captured at 15:44 UTC records the actual producer limits as 8 threads, 160 GiB, 86,400 seconds, a 512-GiB disk reserve and a 128-GiB output cap. The deployed `jobs/swot_supervisor.py` enforces CPU affinity and checks process-tree RSS, output size, disk reserve and elapsed time every 0.5 seconds; on a limit breach it kills the worker tree, then writes supervisor and failure records. These are supervisor-polled limits rather than kernel `RLIMIT` caps. The current `jobs/dbitplus_spot_rna_holdout_swot_v1.json` was modified at 15:48 UTC and contains the separate nested exact-mapping budget (4 threads, 192 GiB, 24 hours, 24 GiB output); it must not be read as the producer's start-time configuration.

**Historical host resource sample (2026-11-22 07:45:58 UTC):** Four vmstat intervals showed 0% CPU idle, 0% I/O wait, 78–83 runnable tasks and 2–3 blocked tasks; swap stayed full with no swap-in/out. MemAvailable was about 319.9 GiB, below the 384-GiB mapping gate. SWOT supervisor/worker remained live, worker at elapsed 16:02:00, cumulative CPU 16:16:11, RSS 115.8 GiB and state Rl at sample end. This confirms host CPU contention but does not identify the cause of prior kernel waits. Continue the same bounded producer; do not overlap mapping.

**Live refresh (2026-11-22 07:42:32 UTC):** Worker PID 32406 remains live under supervisor 32270 at elapsed 15:58:29, CPU time 16:15:36, RSS 109.6 GiB and sampled state Dl at wait_iff_congested. MemAvailable is about 328.4 GiB, below the 384-GiB mapping gate; swap is full. The log, D_cell.csv and terminal-record state are unchanged. Keep the existing producer and proceed only after successful supervisor completion and a fresh resource-gate pass.

**Live refresh (2026-11-22 07:34:02 UTC):** The same producer remains live at elapsed 15:50:00, cumulative CPU 16:08:30, RSS 101.4 GiB, and sampled Rl state. MemAvailable recovered to about 341.0 GiB but remains below the 384-GiB mapping gate; swap remains full. RSS and available memory each shifted by about 30 GiB since 07:27:52, while the log and D_cell.csv remain unchanged and no supervisor/failure record exists. Preserve the same run; proceed only after successful terminal evidence and a fresh resource-gate pass.

**Live refresh (2026-11-22 07:27:52 UTC):** The same producer remains live at elapsed 15:43:50, cumulative CPU 16:04:58 and RSS 131.4 GiB under its 160-GiB cap; sampled state is Dl at wait_iff_congested. MemAvailable is about 310.8 GiB, below the 384-GiB mapping gate, and swap is full. The log and D_cell.csv remain unchanged since their recorded times, and no terminal supervisor/failure record exists. Keep the same supervised run; proceed only after success and a fresh resource-gate pass.

**Live refresh (2026-11-22 07:23:38 UTC):** Worker PID 32406 remains alive under supervisor PID 32270, elapsed 15:39:35, cumulative CPU 16:02:55, RSS 128.5 GiB, and sampled state D at wait_iff_congested. The submitted snapshot and 1,369-byte worker log exist beside the output directory; supervisor/failure records are absent. The log is still at “Computing transport plan ......” and D_cell.csv has not changed since 2026-11-21 21:36 UTC. MemAvailable is about 313.8 GiB, below the 384-GiB mapping gate; swap is full. Preserve this bounded run; proceed only after supervisor success and a fresh resource-gate pass.

**Frozen-run diagnostic (observed 2026-11-22 07:27 UTC):** The upstream log reports four Leiden spatial clusters versus 44 reference cell types and suggests raising resolu_cluster. Do not alter the active frozen run; preserve this warning in the scientific review and judge the candidate only against the preregistered mapping and RNA-recovery gates.

**Live refresh (2026-11-22 07:19 UTC):** supervisor PID 32270 and worker PID 32406 are still live. Worker RSS is 130.3 GiB under the 160-GiB cap; elapsed time is 15:35:18 and cumulative CPU is 16:00:55. At this sample the worker was in Rl state at about 102% CPU after earlier D-state waits. No score graph or terminal record exists. Host MemAvailable is about 326.4 GiB, below the 384-GiB mapping gate; swap is full. Keep the same producer and begin mapping only after successful terminal evidence and a fresh resource-gate pass.

**Live refresh (2026-11-22 07:17 UTC):** supervisor PID 32270 and worker PID 32406 are still live. Worker RSS is 129.2 GiB under the 160-GiB cap; sampled VmHWM is 131.6 GiB; the worker was in `D` state at `wait_iff_congested`. Its worker log remains at 1,369 bytes with no I/O counter change since 2026-11-21 21:54 UTC; no score graph or terminal record exists. Host MemAvailable is about 328.8 GiB, below the 384-GiB mapping gate; swap is full. The 24-hour budget is still running. Keep the same producer, preserve all outputs, and begin the prepared serial mapping/evaluation chain only after success and a fresh resource-gate pass.

**Live refresh (2026-11-22 06:35 UTC):** the same SWOT supervisor/worker PIDs (32270/32406) remain live; worker RSS is about 105.1 GiB under the 160-GiB cap, but its sampled state is `D` at `wait_iff_congested`. The worker log and per-process I/O counters remain unchanged since 2026-11-21 21:54 UTC; there is no score graph or terminal record. `MemAvailable` is about 366.9 GiB, below the 384-GiB mapping gate, and swap is full. System `vmstat` briefly showed 10–11 blocked tasks, 12–13% I/O wait and about 62.8 GiB dirty memory; this indicates shared-host pressure without attributing a cause or deciding the scientific outcome. Keep the same producer within its frozen 24-hour budget and preserve all evidence. Start the prepared serial mapping/evaluation chain only after producer success and a fresh resource-gate pass.

- `cell_unique` has its bounded, case-specific qualification decisions, including the current-source Slide-tags comparison. Existing RNA, ATAC and protein evidence has been adjudicated; do not rerun those mappings.
- Adapted Celloc remains one qualified DBiT-Plus `spot_capacity` route. Polyomino failed its frozen criterion. CellMap is closed at the user's direction; preserve its failures and do not resume it.
- The single admitted SWOT DBiT-Plus producer started under supervision at 2026-11-21 15:44 UTC: supervisor PID 32270, worker PID 32406; frozen producer budget 8 CPUs, 160 GiB RSS, 24 hours, 512 GiB disk reserve and 128 GiB maximum output. Its complete-input metadata preflight passed (1,991 spots, 73,260 reference cells, 7,768 shared features; estimated peak 146,751,393,280 bytes). At 05:58 UTC both processes remained live in native transport-plan computation; worker RSS was 101,561,612 KiB (about 96.9 GiB), historical `VmHWM` was 137,972,176 KiB (about 131.6 GiB), and process swap was zero. The 05:49 UTC affinity check showed CPUs 0-7. The log had not advanced beyond `Computing transport plan ......` since 21:54 UTC; `D_cell.csv` remained 29,474,258,874 bytes and no score-graph directory existed. Remote mapping, transfer-audit, evaluation, evaluator and null configs are present; mapping points to the planned score graph with a 4-thread/192-GiB budget, while evaluation uses the frozen 99 permutations and 999 bootstraps. The mapping output directory was absent at 05:49 UTC. Host `MemAvailable` was 397,023,280 KiB (about 378.6 GiB), below the 384-GiB mapping gate; host swap was full (`SwapFree=0`). Preserve this same supervised run; do not restart it or start mapping early. The 24-hour cap ends near 2026-11-22 15:44 UTC, about 9 hours 46 minutes after this check. On producer success, immediately refresh the resource gate and start exact-capacity mapping only if at least 384 GiB is available; then run the prepared assignment, transfer audit and evaluation stages serially. These are execution facts only; there is no producer terminal success or scientific result yet.
- The exact-capacity mapping, paired-RNA audit and frozen evaluator/null configurations are prepared and committed. Keep producer, 4-CPU/192-GiB assignment, transfer audit and evaluation stages serial. Start mapping only after a successful producer terminal record and fresh resource gate; preserve all failures and the existing case, reference pool, capacities and thresholds.
- CytoSPACE was rejected because its native sampling discards most of the frozen reference pool. Under the current user plan, conduct one bounded 936-task-based fallback review only if the supervised SWOT producer reaches an unsuccessful terminal state; the earlier CytoSPACE screen does not count as the post-failure review. Do not screen or launch another candidate before that terminal outcome. Preserve all SWOT evidence and keep CellMap closed.
- Version remains `0.1.0.dev1`. Do not tag or report completion until the route gate and final clean-install, workflow, MCP/Skill and release-artifact checks pass.

The dated execution notes below remain historical evidence unless a newer checkpoint explicitly supersedes them. A development stop report may document unresolved blockers, but does not count as project completion or release acceptance.

## 目标与原则

目标是在满足 `docs/REQUIREMENTS.md` 全部强制条款的前提下，尽快完成内部正式版。计划采用并行工作流、复用已有证据和明确止损点。紧急程度改变执行顺序和等待方式，不改变验收标准，也不把失败证据改写成通过。

项目只有在验收矩阵中所有强制项均有直接证据、发行包与版本一致时才能标记完成。若外部材料或合格方法路线无法在本轮取得，项目完成日期受该条件限制；其余可独立工作仍须完成，最终报告要写明唯一或少数剩余阻断项和解除条件。

## 2026-11-19 执行顺序更新

后续执行按 `IMPLEMENTATION_STATUS.md` 的“Revised-plan execution checkpoint”推进，取代本文早前的 CelLink→DistMap 运行顺序。细胞级评价、真实容量案例筛选和模态裁决已完成。Polyomino 的精确许可源代码快照适配器、完整参考冻结配置、进程树资源监督器和 7 项聚焦测试现已准备；它是 spot 关键路径的首选一次性资源门。当前 gs150 仍有多项无关重任务，故现在不运行映射，也不做会与其争抢资源的完整输入预检。负载解除后先复核服务端源快照、uv 运行时、完整路径资源和输出位置；通过后只允许一次 Polyomino 候选运行。无论首个候选最终合格、阴性或资源失败，终态后都按顺序执行已准备的 Celloc 单次完整路径资源门；不得让两个生产者并行，也不得据此扩展至 CelLink、DistMap 或更多方法。按用户最新要求，Polyomino 与 Celloc 的生产者上限调整为每项最多 16 个线程、48 小时、配置内存 384 GiB、磁盘预留 48 GiB、输出 32 GiB；运行时内存限制取配置上限与启动时可用内存 75% 的较小值，至少保留四分之一启动时可用内存。输入估算预检仍按通用资源门保留至少一半可用内存。映射阶段上限为 4 个线程、48 小时、64 GiB 内存、24 GiB 磁盘和 24 GiB 输出。候选仍须串行执行，且必须等待共享主机重任务结束后才能预检或运行。本文的强制验收标准、止损纪律和发行完成判定继续有效。

### 2026-11-20 执行门槛与远端状态更新（覆盖上文旧的共享负载等待条件）

用户授权在更高资源上限下推进已准入的 Polyomino 候选。该授权将“等所有无关重任务结束”的旧等待条件改为按实时 CPU、估算输入内存、进程树 RSS 保留和时限核定单个任务；不改变候选资格、冻结评价或最终发行门槛，也不允许中止其他用户的进程。

Polyomino 完整输入预检已于 2026-11-20 00:45 UTC 通过：1,991 个 spot、73,260 个 reference、7,768 个映射特征、9,814 个实测容量槽；配对 RNA 的 10,237 特征包含全部映射特征，输入工作集估算 12,860,980,472 bytes，`truth_input_used=false`。gs150 在 00:53 UTC 有 72 个 CPU、负载 13.90/11.36/6.25、可用内存约 479 GiB。虽有无关 BWA/Seurat 作业，候选的 16 CPU affinity 与 12.0 GiB 估算满足提高后的单项门槛，并由监督器保留至少 25% 的启动时可用内存。

监督式 producer 于 00:55 UTC 在 tmux 会话 `spatialmapkit_polyomino_dbitplus_20261120` 启动，日志为 `/data/linzishu/spatialmapkit/logs/polyomino-dbitplus-producer-20261120.log`，配置上限为 16 CPU、384 GiB、48 小时、48 GiB 磁盘预留、32 GiB 输出；运行时 RSS 上限为配置值和启动时可用内存 75% 的较小者。01:19 UTC 核验时 supervisor PID 57662 与 worker PID 58108 均存活，worker 累计 CPU 时间约 4 小时 13 分钟，持续使用约 10.9 个 CPU，RSS 约 10.1 GiB、峰值约 11 GiB；主机可用内存约 471 GiB。尚无终态、失败标记、score graph 或 producer report。不得因 tmux 存在而推断成功，也不得重启此一次性候选。

Polyomino 到终态后，Celloc 已独立通过资源门并启动单次生产者尝试。Polyomino 的评价未通过冻结资格标准，详见 `docs/IMPLEMENTATION_STATUS.md` 和 `docs/METHOD_SELECTION.md`。Celloc 使用项目 `uv` 环境，生产预算为 24 CPU、384 GiB、48 小时、48 GiB 磁盘预留和 32 GiB 输出；2026-11-20 04:09 UTC 时 worker PID 41802 仍在运行，RSS 约 85.4 GiB，CPU 利用约 1 核，主机可用内存约 391 GiB。已有运行未触及资源上限，因此不再提高该进程上限，也不重复启动。若生产成功，依次执行冻结的 4 CPU mapping、原值转移审计、held-out RNA evaluator、两种随机对照和 999 次 bootstrap；只有全部满足预设结构、覆盖和效应标准才可判定路线合格。生产成功本身不代表 mapping、科学资格或发行通过。后续评价须使用记录在 `docs/IMPLEMENTATION_STATUS.md` 的核心代码身份变量。

### 当前执行重点（2026-11-20 04:09 UTC）

目前唯一在运行的 spot 候选是 Celloc。2026-11-20 11:46:46 UTC 核验时，launcher PID 40216、supervisor PID 40217 与 worker PID 40491 仍在运行；worker 已运行 5:52:44，RSS 为 110,366,680 KiB，进程自身交换空间为零，启动以来累计平均约使用 14.0 个逻辑 CPU 核。主机可用内存为 388,779,920 KiB，但主机交换空间已满。第十一条周期性损失记录仍为 expression 6.548、space 约 0、density 3.187；监督日志为空，输出目录无文件。观测到的 CPU 用量和 RSS 仍低于 24 CPU、384 GiB 配置上限，运行时长也低于 48 小时上限。提高这些数值不会改变现有进程的线程池或 CPU 亲和范围。因此保留当前预算和同一作业，不重启，也不并行启动其他重型任务。运行期间继续完成不依赖该产物的交付审查。Celloc 成功后立即完成冻结 mapping、转移审计和一次性评价链；失败时保留失败证据，不加入替代方法或更换样本。由于 Polyomino 未通过且尚无第二条合格 spot 路线，0.1.0 发行仍未解阻；不得用停止报告或临时阈值替代强制科学门槛。

**路线计数提示：** 即使 Celloc 完整通过，Celloc 也只构成一条合格 `spot_capacity` 路线；Polyomino 已失败，故两条互补路线要求仍未满足。只有新的任务适配、资源或案例证据能够改变剩余候选的准入裁决时，才重开对应审查。若现有证据没有第二条可执行路线，项目仍须保持未完成状态，并明确列出解除该阻断所需的证据或资源。

### 2026-11-20 04:38 UTC 实时资源与候选审查

SSH 复核确认 Celloc worker PID 41802 和 launcher PID 41534 仍存活。worker 已运行 51:11，累计 CPU 时间 1:29:07，瞬时 CPU 使用率约 174%，RSS 133,991,616 KiB（约 127.8 GiB）；主机可用内存约 349.5 GiB，`/data` 可用空间约 3.69 TiB。生产配置仍为 24 CPU、384 GiB、48 小时、48 GiB 磁盘预留和 32 GiB 输出。当前快照显示任务尚未触及 CPU、内存或时限上限；提高已运行任务的上限不会自动增加其并行度，因此保持任务和现有限额，不调整进程亲和性、不重启、不另开生产者。继续按监督器终态处理，并在终态后立即接续冻结的 mapping、转移审计和评价链。

无资源候选审查也已完成：可用的 936-task 指标 CSV 中没有 DistMap 方法记录，项目既有准入记录也指出 DistMap 缺少任务匹配的选择证据。因此现有证据不能改变 DistMap 的准入结论，不启动 DistMap 生产者，也不扩展候选集。Celloc 仍是唯一在运行的 spot 候选，`spot_capacity` 两条互补合格路线仍是正式发行的科学阻断项。

### 2026-11-20 04:42 UTC CPU 配额诊断

同一 Celloc worker PID 41802 仍在运行。读取其线程快照时，主线程约使用 100% CPU，其余已创建线程处于休眠；worker 的 CPU affinity 为 0-23。对应用户会话的 cgroup v1 `cpu.cfs_quota_us` 为 `-1`，周期为 `100000` 微秒，即该会话没有额外 CPU 配额限制。由此确认当前慢速阶段受 Celloc 实际单线程计算限制，而非任务亲和范围或系统 cgroup CPU quota 限制。保持 24 CPU 配置，不修改运行中进程，不另启任务；只有生产者终态后再按冻结链路继续。

### 2026-11-20 04:47 UTC 内存使用复核

worker PID 41802 已运行 1:00:21，RSS 为 157,705,456 KiB（约 150.4 GiB）；04:38 UTC 快照约为 127.8 GiB。04:47 UTC 主机可用内存约 355,116,847,104 bytes（约 330.7 GiB），`/data` 可用空间约 3.69 TiB。worker 仍低于启动时计算的进程树 RSS 上限约 386.8 GB，监督日志仍为空，输出目录尚无结果文件。继续观察原进程；当前资源余量不支持提高上限或启动并行生产者，也没有理由重启该单次尝试。

### 2026-11-20 05:25 UTC Celloc 失败根因与一次定向修复

Celloc 首次生产者已终止。远端 `failure.json` 记录 worker exit code 1、运行 4,943.49 秒、进程树峰值 RSS 177,539,084,288 bytes、无监督器终止原因且输出为 0 bytes；`worker.log` 定位到上游 `Cal_Spatial_Net` 读取缺失的 `reference.obsm["X_pca"]`。因此本次失败不是超出 384 GiB 资源预算，而是适配器重建参考 AnnData 时漏传 Celloc 构图所需的表示矩阵。

一次限定修复已在项目适配器中准备：用 Scanpy 对 73,260 个训练参考细胞的 7,768 个冻结匹配特征执行 100 维 PCA，并记录零中心、Arpack solver 与随机种子 2024。已分发的 paired RNA 对象另有 10,237 特征 PCA，但其元数据表明使用了未保留特征掩码的高变基因选择，无法证明排除了留出特征，因此不复用。修复不改参考轴、容量、任务、Celloc 500 个 epoch、评分阈值或评价划分；新配置使用独立输出路径 `dbitplus_spot_rna_holdout_celloc_pca_retry1`，原失败记录保持不变。提交后先做语法/API核验、只读远端配置核验及一次实时完整路径预检；只有共享资源余量合格时才启动这次定向重试。重试再失败即关闭 Celloc 候选，不扩增重复次数或候选集。

### 当前有效状态（2026-11-20 07:11 UTC 远端复核）

本节取代上方 11–41 行中所有旧的“Polyomino/Celloc 正在运行”“等待原进程终态”及其 PID、时长和资源快照指令；这些内容只保留为历史记录。Polyomino 未通过资格门；Celloc 首次生产者因适配器缺少 `X_pca` 退出，未被资源监督器杀死。PCA 定向修复配置已在提交 `a4cb3446c564aad230d170bdbec38c8eebef036b` 下隔离部署，完整路径预检通过，唯一一次修复重试已于约 05:54 UTC 启动。07:11:54 UTC 核验时 launcher PID 40216、supervisor PID 40217 与 worker PID 40491 均存活；worker 已运行 1:17:52，累计 CPU 时间约 3:06，当前 CPU 占用约 239%，RSS 62,439,460 KiB，共有 94 个线程。与 07:07 时约 164 GiB 相比，RSS 已明显下降；`/proc` 显示 worker swap 为 0。worker 亲和范围为 CPU 0–23，线程环境配置为 24；用户级 cgroup 无 CPU quota、节流计数为 0。因此当前计算仅使用约 2.4 个 CPU 核，提高配置值没有已证实的提速途径。worker 日志和输出目录仍为空，没有终态监督记录；主机可用内存约 418 GiB，`/data` 剩余约 3.7 TiB。该进程仍在启动时确定的内存上限内。保持同一进程运行，不得重复启动或仅为提高未饱和的 CPU 上限而修改预算。若 producer 成功，再接续冻结 mapping、原值转移审计、两种 null 与 bootstrap 评价；若失败，保留终态证据并关闭该候选，不再重试。

### COVID-19 肺组织候选的有界来源复核（2026-11-20）

论文报告四个感染样本 LN1–LN4 共 2,615 个 Visium spots，每个样本 129–969 个 spots；研究另有 CODEX 单细胞蛋白数据。CODEX 与 Visium 来自相邻切片，作者使用仿射和 B-spline 配准，并把 CODEX 细胞坐标映射到 Visium 坐标，再按 55 μm 半径汇总信号。[论文](https://onlinelibrary.wiley.com/doi/10.1111/imm.13679) 与 [UQ 数据目录记录](https://researchdata.edu.au/a-robust-platform-lung-tissues/3367824) 声明 Visium、GeoMx、CODEX 图像和计数数据存于 UQ eSpace。Research Data Australia 记录 3367824 将数据 DOI 指向 `10.48610/1bfc10c`，其数据入口链接到 eSpace 记录 `UQ:1ed463d`。项目本地 `data/` 及 gs150 项目 `data/`、`jobs/` 的有界文件名检查没有发现该数据集文件。DOI 元数据未给出文件级关联标识，也没有可转用的镜像或归档清单。2026-11-20 从 gs150 对官方 eSpace 记录发送的 HEAD 请求仍返回 HTTP 403；浏览工具跟随同一数据入口也被拒绝，因此本轮无法核实归档目录、第四份矩阵、样本交叉表或 CODEX 坐标文件。

这条线索暂不准入 `spot_capacity`：相邻切片的配准细胞数不能直接称为 Visium 同切片实测容量。只有取得完整 LN 样本对应关系、全部所需 Visium 矩阵、原始 CODEX 细胞坐标及配准变换，并能预先定义可复核的整数容量和独立评价端点后，才进行无映射的准入裁决。当前不下载整包、不从论文的 1–9 cells/spot 概述推造容量，也不启动候选映射。

2026-11-20 08:35 UTC 的一次只读补查访问了 eSpace 的 DSpace API 根路径、PID 查询、条目文件列表和数据落地页。四个请求均返回 HTTP 403，响应类型为 `text/html`，因此仍无法取得文件目录或样本关联信息。本次未下载数据，也没有新增准入证据；该案例继续保持未准入。

重试配置当前上限为 24 CPU、384 GiB、48 小时；运行时 RSS 上限还受启动时可用内存的 75% 限制。该上限已高于通用计划中的 8 CPU/24 小时默认值，并非本次失败原因；不再仅因失败而提高。完整路径预检须用当时真实资源余量判定；若不通过，保留明确资源阻断，不缩减冻结参考池、特征或方法训练轮数。

### 2026-11-20 08:30 UTC 资源复核

SSH 复核确认 launcher PID 40216、supervisor PID 40217 和 worker PID 40491 均存活。worker 墙钟运行时间为 2 小时 36 分，累计 CPU 时间约 24 小时 51 分。`ps` 的 953% 是进程启动以来的累计平均值，不代表当前瞬时 CPU 占用；`ps` 的 `TIME` 字段记录累计 CPU 时间，也不代表墙钟运行时长。worker RSS 约 55.5 GiB，共 94 个线程。日志仍为 0 字节，输出目录尚无文件；`/data` 可用空间约 3.7 TiB。

### 2026-11-20 08:37–08:51 UTC CPU 采样口径修正

08:37 UTC 的 `pidstat -p 40491` 只报告进程主线程，不能代表整个 Python 进程组；此前据此判断任务只使用一个 CPU 核是错误的。08:51 UTC 的 `pidstat -t` 对 94 个线程逐一采样，其中 24 个线程有 CPU 活动，线程 CPU 百分比合计约 1,776%，相当于约 17.8 个逻辑 CPU。worker 亲和范围为 CPU 0–23，主机共有 72 个 CPU；RSS 约 55.4 GiB，swap 为 0，`/data` 可用空间约 3.7 TiB。该短时采样显示任务使用了大部分配置 CPU，但没有证明 24 核上限已饱和。运行中的监督任务已按 24 CPU 冻结，单独扩大 worker 亲和范围会使实测资源条件偏离监督记录，且现有线程数为 94、活跃线程为 24；因此不改该任务的 affinity、不重启、不并发启动生产者。日志和输出目录仍为空；继续等待同一监督任务终态，再按冻结 mapping、原值转移审计和一次性评价链处理。

### 2026-11-20 09:08 UTC Celloc 训练进度

09:08 UTC 核验时 launcher PID 40216、supervisor PID 40217 和 worker PID 40491 均存活。worker 日志显示已建立包含 791,686 条边、覆盖 73,260 个参考细胞的图，Celloc 训练进度为 362/500 epoch；tqdm 估算训练还需约 40 分钟。worker 日志大小为 21,990 bytes；此前一直检查的监督器日志仍为 0 bytes，输出目录仍无 score graph 或 producer report。因此训练有直接进度证据，但生产任务尚未终态，路线仍未资格化。继续保持原监督限额和唯一重试，训练结束后以监督器终态文件为准，再执行冻结 mapping、转移审计和评价链。

## 对 2026-11-19 思路版本的审查结论

以下四项记录的是 2026-11-19 的决策依据。候选执行状态已由本文件上方 2026-11-20 的更新取代；方法准入、冻结评价和正式发行门槛仍然有效。

现行计划已要求停止无限扩张候选，也正确要求保留阴性结果，但关键路径有四处需要纠正：

1. **Spot 路线数量不够，两个互补候选均未运行或资格化。** 注册表和定向公开数据筛查只找到 DBiT-Plus 一个符合来源支持容量的案例；HER2ST A1 的容量是估计值，Tonsil 与 Spatial-Mux 是 grid pixels，新增的两份 GSE308167 CODEX 表对应案例都大于 DBiT-Plus，且配对矩阵轴尚未审计。Tangram 在 DBiT-Plus 的冻结留出指标为负，TangramRefinement 超预算；Polyomino PyPI 1.0.1 不纳入，但 MIT 许可的官方源码 commit `9c46888a720fd1a52e75c0612023cfc64320d4e5` 已被单独审查并实现直接导入适配，完整参考轴和原生概率输出仍待服务端资源门；Celloc 以全参考轴和实测容量调用原生 mapping，其资源门也仍待执行。两者分别以空间条带余弦匹配和 Celloc 传输优化形成互补机制，均通过 SpatialMapKit 精确容量解码器；解码适配及坐标字段适配均须在报告中披露。CytoSPACE 上游会先按容量总数抽样，原生路径不覆盖完整参考候选轴；SpaTrio 缺合格配对空间多组学案例，SWOT 超预算。当前 gs150 共享负载门关闭，不运行映射或完整路径预检。解除正式版阻断仍须至少两条互补路线分别完成冻结评价并达到预定资格标准。
2. **蛋白证据的状态需要纠正，而不是继续搜索。** A02677B5 的 37 个预定靶标已由 GSE186078 补充抗体表与 BioLegend 官方 199901 条码/克隆表逐项链接。它关闭“至少一个符合任务假设的实测空间蛋白案例”最低门槛，但模式结果为弱/近零，不构成方法资格；单空间来源、预混面板差异与无校准限制仍须披露。C04776D6 与 UnumLocalia 不再是本版关键路径，不追加材料索取或候选搜索。
3. **不能把环境安装状态当作方法准入，也不能忽略共享重型任务。** CytoSPACE 已在项目自有 Python 3.9 环境中通过导入及依赖检查。已查明其上游原生流程在成本计算前按类型抽样至总容量；全池算分后接入项目解码器属于另一个适配算法，不是删除插件截断。2026-11-19 09:45 UTC 的 gs150 快照仍有高 CPU BWA、CelLink cohort clustering 和 Celloc mapping 任务，故共享重型任务门槛关闭。未来若出现已通过任务适配筛查的候选，仍须核对冻结输入/新输出路径、完整轴与动态资源预检，并至少保留一半可用内存；不得触碰无关运行。
4. **细胞级证据存在口径不一致。** 项目要求限定任务和场景的合格路线，并未要求每条路线都跨两个来源，也未要求留出 RNA 证明身份真值。Tangram M068 与适配 scVI Slide-tags 的结果可进入路线资格裁决，但资格只可覆盖各自已验证的样本、输入和公开披露的适配。来源处理链若影响输入语义或结果解释，补查该具体环节；不得以坐标单位等与矩阵恢复无关的问题扩大阻断，也不得将恢复结果写成真实身份准确率。

## 工作流和时限

下列时限从计划获执行之时起按工作日计算。目标是 **2 个工作日内关闭全部不依赖新生物学候选的产品、工程和文档事项**，并行启动干净安装与发行包准备。合格 spot 路线是 0.1.0 正式发行的强制科学门槛，不设以停止报告替代的“项目完成”日期。若 2 日内未取得可准入路线，则立即停止候选扩展，交付一份开发状态的停止报告，明确项目仍未完成、唯一阻断项、已完成事项及精确解阻条件；收到能改变准入结论的新证据后继续。此报告是阶段性收尾，不是项目完成或正式发行。任何长任务均使用现有监督器、资源上限和可追溯日志；远端断连时停止远端操作，恢复后先重新核实进程和产物。

### 已完成的首轮裁决（2026-11-18）

- `cell_unique`：M068 Tangram 与严格 Slide-tags scVI 已分别按命名样本和冻结留出 RNA 证据通过窄范围路线门槛。沿用的 Slide-tags Tangram mapping 已完成监督式配对转移和评价。四方法在共同 3,986 个相关特征上的 mean Pearson 为 Pearson 0.14270、Cosine 0.14117、Tangram −0.01685、scVI 0.16663；该比较不测量身份真值。
- `spot_capacity`：DBiT-Plus Tangram 负结果和 TangramRefinement 首个 loss 超预算均保留。Polyomino 官方许可源码快照的直接导入适配器、固定 DBiT-Plus 配置和资源监督器已准备，先等待共享负载解除后做一次完整输入/资源门；目前没有 spot 路线资格结果。Polyomino 到达终态后，仍须顺序审查 Celloc 的一次资源门，以完成第二条互补路线的尝试。CytoSPACE、SpaTrio 和 SWOT 的任务或资源阻断仍保留，不扩展候选。CytoSPACE 上游原生流程在算分前即按总容量抽样，因此不能满足全参考候选轴。不要将旧版 CelLink/DistMap 试验配置解释为当前获准任务。
- RNA 已有 M068 和 SCP2176/eSpatial 两个来源的窄范围证据；Slide-tags ATAC 保留 near-chance 阴性结果。A02677B5 的 37 目标试剂链接已核实，最低空间蛋白案例门槛关闭；该单来源负向模式结果不资格化任何方法。
- 包版本仍为 `0.1.0.dev1`。新会话 MCP/Skill、发行范围 Linux/WSL2 安装、最终验收表仍需签收。任何科学强制门槛未关闭前不冻结版本或打正式标签。

### 第 0 阶段：首个 2 小时锁定事实和决策

1. 核对当前提交、工作区、CytoSPACE 项目环境、细胞级四方法评价、路线筛查矩阵及正式产物。只核对会改变执行决策的事实，不重做历史审查。2026-11-19 已确认 CytoSPACE 导入及依赖检查通过，四方法评价 4/4 完成。
2. 更新验收矩阵，每项标为“已通过、一次定向补证、硬阻断、待外部条件”之一，并链接现成证据。蛋白最低案例门槛已关闭，不再占关键路径。
3. 对 `cell_unique` 的 Tangram M068 和 scVI Slide-tags 分别按预先冻结的主要指标、空分布、覆盖、不确定性、完整轴和适配披露作资格裁决。检查来源处理链时仅追查会改变输入有效性或数值解释的项目。结论按具体方法、样本和适配限定，不要求每条路线跨来源重复。
4. 依 936-task 分析与当前 case inventory 完成任务适配筛查，先核对更小真实容量案例，再逐条审查互补机制候选的 exact-version license、完整参考支持、实测端点匹配和资源可行性。Polyomino 是第一条一次性资源门；其生产与评价到达终态后，Celloc 作为满足双路线要求的第二候选，独立通过一次资源门后顺序执行；两者都不得并行；CelLink 仅当 task-fit 选择证据成立后才可入队，DistMap 不因 48 GiB 预检或 47-feature 排除列表自动入队。任一候选不满足任务契约即停止，不调参或换样本。

**出口：** 两条 cell 路线有明确资格结论；蛋白范围与限制已准确落表；spot 案例与候选筛查已关闭，并明确没有具备依据的计算队列项时不得发起重型运行；写明解除阻断所需的准确容量数据或任务匹配方法证据。

### 第 1 阶段：并行关闭科学门槛，最多 2 个工作日

#### A. `spot_capacity` 两条互补路线（关键路径）

1. 保留 Tangram 的负结果和 TangramRefinement 的资源失败。不得重复这两项运行。
2. 首先为 pinned Polyomino 官方源码快照执行一次完整路径资源门。只有 exact input/version/license、source path、动态内存预留和输出位置全部通过才可启动一次运行；失败即记录，不改算法、删轴、换环境反复试探或换样本。该门记录终态后，按顺序评估 Celloc 自身的一次资源门，无论 Polyomino 是否合格；不并发。
3. 任一候选映射成功都只形成一条路线，必须完成冻结评价、两种随机对照、覆盖、配对转移和结果审查后才能资格化。第一候选到达终态后，无论资格结果如何，都进入第二候选自己的单次资源门，因为发行要求两条互补路线；阴性结果不授权扩大候选集。不得因此启动 CelLink、DistMap 或其他 spot 重型方法。若两候选均不通过或未达资格，按 `REQUIREMENTS.md` 保留 spot 两路线未通过，列出精确解阻条件。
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

若强制科学门槛仍被阻断，则只交付开发状态的停止报告和已完成的无依赖事项，版本保持开发状态，不打正式版标签，也不宣称项目完成。当前用户计划进一步规定：若冻结 SWOT 运行失败，在其终态后进行一次、限半个工作日的候选复核。复核按 936 项定位基准顺序，要求新证据、明确任务依据、与 Celloc 不同的评分机制、完整参考池、可执行的精确容量分配和可承担的资源预算；此前不提前扩展搜索或启动计算。CytoSPACE 因原生采样会丢弃多数冻结参考池而不准入；不以全池实验性适配绕过这一机制。CellMap 保持关闭。若没有候选满足准入条件或唯一后备路线未通过，交付可复现开发版及具体缺失证据，保持项目未完成。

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

### Historical 2026-11-20 05:15 UTC execution priority and resource review (superseded by the 05:55 checkpoint above)

Per the user's latest instruction, continue release work that does not depend on additional compute resources while Celloc runs. The 05:13 UTC SSH snapshot confirmed worker PID 41802 and launcher PID 41534 remain active. The worker has run for about 1 hour 21 minutes, accumulated about 1 hour 59 minutes of CPU time, and uses about 165 GiB RSS. Its instantaneous CPU use is about 146%, or 1.5 cores. Host available memory is about 313 GiB; the supervisor log is still empty and the producer output directory still has no result files. The process has not reached its approximate 387 GB tree-RSS cap. Raising the running job's cap would not improve this serial phase and would reduce shared-host reserve, so keep the 24-CPU, 384-GiB budget and dynamic reserve unchanged. Do not restart the job, alter affinity, or launch a competing producer.

While Celloc runs, reconcile static release artifacts and evidence links against the acceptance matrix. Version freeze, release installation acceptance and the formal tag remain downstream of the mandatory scientific gates. The bounded COVID-lung source check is complete: Research Data Australia record 3367824 links DOI `10.48610/1bfc10c` to eSpace record `UQ:1ed463d`, and a 2026-11-20 HEAD request from gs150 to that official page returned HTTP 403. The local and gs150 project inventories contain no files from this dataset; the fourth matrix, sample correspondence, CODEX coordinates and a defensible capacity-estimation chain remain unverified. Keep this source outside `spot_capacity`; reopen only if a file-level public manifest or direct source access becomes available. Do not download the full archive or start mapping from it.
