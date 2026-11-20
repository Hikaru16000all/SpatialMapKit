# Codex 主机接入

本文说明如何把 SpatialMapKit 接入 Codex 桌面端。核心 Python 包、MCP 服务和 Skill 使用同一份项目操作定义。配置 Codex 只会开放固定 MCP 工具；所有路径仍受数据根目录限制。

## 1. 安装项目 Skill

Codex 从项目的 `.agents/skills/` 目录发现项目级 Skill，从用户级 `~/.agents/skills/` 目录发现该用户可用于所有项目的 Skill。SpatialMapKit 的可分发源文件位于 `skills/spatialmapkit/SKILL.md`，仓库同时在 `.agents/skills/spatialmapkit/SKILL.md` 安装同步副本，供打开仓库的新 Codex 会话发现。修改 Skill 时，以可分发源为准并同步项目副本：

```powershell
Copy-Item -LiteralPath skills\spatialmapkit\SKILL.md -Destination .agents\skills\spatialmapkit\SKILL.md -Force
```

若该 Skill 需要用于所有项目，请将整个 `skills/spatialmapkit/` 目录复制到用户级 `~/.agents/skills/spatialmapkit/`。Skill 会引用项目文档；使用者应保留 SpatialMapKit 检出目录，并在需要详细配置时从项目的 `README.md` 与 `docs/` 查阅。完成安装后，启动新的 Codex 对话以重新发现 Skill。

## 2. 配置 stdio MCP 服务

先在服务实际运行的 Linux/WSL 环境中安装 SpatialMapKit 及其 MCP 依赖，并准备一个专用数据根目录。MCP 服务只访问配置数据根目录中的输入、配置和输出。不要把包含无关文件的宽泛目录设为数据根目录。

在 Codex 的 `config.toml` 中加入以下示例，并将两处 `/mnt/d/SpatialMapKit` 替换为实际的 WSL 项目路径，将数据根目录替换为专用目录：

```toml
# Root-level setting. This grace period applies to optional MCP servers.
mcp_optional_startup_grace_ms = 5000

[mcp_servers.spatialmapkit]
command = "wsl.exe"
startup_timeout_sec = 30
args = [
  "--",
  "/mnt/d/SpatialMapKit/runtime/current-source-mcp-tangram-acceptance-20261116/env/bin/python",
  "-m",
  "spatialmapkit",
  "serve-mcp",
  "--root",
  "/mnt/d/SpatialMapKit/runtime/package-wheel-wsl-py312-v3/mcp-root"
]

[mcp_servers.spatialmapkit_scvi]
command = "wsl.exe"
startup_timeout_sec = 30
args = [
  "--",
  "/mnt/d/SpatialMapKit/runtime/scvi-mcp-acceptance-20261117/env/bin/python",
  "-m",
  "spatialmapkit",
  "serve-mcp",
  "--root",
  "/mnt/d/SpatialMapKit/runtime/package-wheel-wsl-py312-v3/mcp-root"
]
```

上述解释器路径对应仓库内的验收环境，只适用于本机复核。正式部署应将 `command` 与 `args` 指向已安装固定环境的解释器和用户专用数据根目录。MCP 服务使用标准输入输出承载协议消息；不要在启动命令外层添加会向标准输出写入文字的 shell 初始化命令。

重启 Codex 后，确认工具列表出现 `list_methods`、`inspect_mapping` 和 `submit_mapping` 等 SpatialMapKit 工具。先使用只读列表与配置检查，再由用户明确授权实际计算。长任务使用 detached submit，并查询作业状态。

## 3. 当前验收边界

仓库已用官方 MCP Python SDK 验证安装包的 stdio 启动、结构化工具响应、分离提交和任务状态查询。2026-11-16 的 Codex 桌面会话完成了只读目录查询及两个合成工作流；2026-11-19 的新 app-server 只读线程验证了项目级和用户级 Skill 自动发现、MCP 连接、只读目录调用及根目录越界拒绝。该验收不代表持久桌面线程已刷新；Codex CLI 的 Skill 正文读取和 MCP 工具调用仍受本机运行时与 approval policy 限制。当前配置和各会话证据见下方按日期记录。

### 本机 Codex CLI 探测记录

2026-11-14 使用 Codex CLI `0.167.0-alpha.4.1` 和上述全局 MCP 配置进行了三次临时只读探测。最初一次探测成功调用 `spatialmapkit.list_methods`，但随后两次未发现该工具。检查 Codex 配置文档后，发现可选 MCP 工具目录默认只等待 1 秒；Windows 启动 WSL 时，服务可能来不及进入首轮工具目录。将全局 `mcp_optional_startup_grace_ms` 设为 5 秒，并将 SpatialMapKit 服务的 `startup_timeout_sec` 设为 30 秒后，连续两次显式引用 `$spatialmapkit` Skill 的只读调用均成功。

成功调用返回 `scvi_latent` 与 `tangram` 为 `experimental`、`pearson` 与 `cosine` 为 `comparator_only`、`native_score_graph` 为 `interchange_only`，且没有正式推荐。调用未运行 shell 或 mapping。WSL stderr 的 UTF-8 解码警告仍出现，但本次没有阻止工具调用。`mcp_optional_startup_grace_ms` 是全局设置，会让 Codex 在构建初始工具目录时多等待最多 4 秒，以便其他可选 MCP 服务也完成初始化。

### 当前配置与桌面会话复核（2026-11-17）

通过 Python `tomllib` 读取当前 `%USERPROFILE%\.codex\config.toml` 中的 SpatialMapKit MCP 命令和参数后，确认 `spatialmapkit` 服务调用 WSL2 内的 `runtime/current-source-mcp-tangram-acceptance-20261116/env/bin/python`，并从当前仓库的 `src/spatialmapkit` 导入 `0.1.0.dev1`。`pip check` 通过。2026-11-17 使用配置中的隔离解释器直接核验源码注册表和 MCP 工具 schema：两者均暴露 36 个操作且 ID 完全相同；CLI 也从同一 `OPERATIONS` 注册表生成可选项。此处证明的是当前配置 runtime 的接口定义，不证明已运行的 Codex 桌面 MCP 进程已刷新该目录。`spatialmapkit` 和 `spatialmapkit_scvi` 共用隔离根 `runtime/package-wheel-wsl-py312-v3/mcp-root`；该根目录目前只有 `host_acceptance_synthetic_cell_20261116` 与 `host_acceptance_synthetic_spot_20261116` 两个合成验收目录。

当前会话的 MCP 目录与本地 CLI 目录一致：5 个方法 ID、6 个平台名、2 个任务 ID、28 个数据集 ID。MCP `get_run_status` 从根内读到合成 spot 运行完成，记录 3 个唯一参考细胞、容量 `[2, 0, 1]`、`truth_read=false`，worker exit code 为 0，采样峰值进程树内存为 238,002,176 字节。对根外绝对路径的查询返回 `path escapes configured MCP data root`。这些检查证明当前服务的目录同步、根隔离和合成运行状态读取；它们不证明该根能够读取 gs150 产物，也不证明真实数据 mapping、干净 wheel 安装或重启后的 Skill 自动发现。正式用户工作流仍须使用用户明确配置的数据根，并在目标环境完成验收。

截至 2026-11-14 本机 Codex CLI 探测结束时，尚无证据表明该项目 Skill 已自动发现；后续桌面 MCP 检查见下列按日期记录的验收。Skill 已安装，但自动发现仍需在新会话确认。

### WSL wheel runtime interoperability check (2026-11-15)

At the time of this 2026-11-15 check, the Codex configuration pointed to the isolated `package-wheel-wsl-py312-v3` runtime. Python's TOML parser read the saved configuration, and the configured interpreter and dedicated MCP root both exist. The runtime was built from the clean source at commit `10abb2e`, installed from the hash-locked core dependencies, and passed `uv pip check` for all 15 installed packages. A direct stdio JSON-RPC check initialized the v3 service, listed 12 tools, confirmed all 34 registered operations (including `spot_rna_holdout_prepare` and `spatial_feature_holdout_prepare`), and called `list_methods` successfully with 5 method records. An inventory comparison found that the former configured v2 wheel had only 32 operations; it remains intact for rollback and was not modified. Subsequent Codex desktop MCP use is recorded below. The project Skill source and project-level installed copy are both present; automatic discovery in a fresh session remains pending.
### Codex desktop MCP user-workflow acceptance (2026-11-16)

At the time of this acceptance (2026-11-16), the Codex desktop session used the configured `wsl.exe` service, the isolated `package-wheel-wsl-py312-v3` interpreter and the dedicated `mcp-root`. Read-only MCP calls to `list_methods`, `list_tasks` and `list_platforms` succeeded in that session. A supervised synthetic `cell_unique` mapping completed six unique assignments with `truth_read=false`; its separate identity evaluation completed 6/6 with `truth_read=evaluator_only`. A supervised synthetic `spot_capacity` mapping completed capacities `[2, 0, 1]` with three unique references; its separate ATAC transfer audit passed exact original values and stable-ID alignment. These two workflows demonstrate desktop MCP user operations and the evaluator boundary on synthetic fixtures only. Their reports and job outcomes are under `runtime/package-wheel-wsl-py312-v3/mcp-root/host_acceptance_synthetic_cell_20261116/` and `runtime/package-wheel-wsl-py312-v3/mcp-root/host_acceptance_synthetic_spot_20261116/`. They do not establish biological accuracy or scientific recommendation. The project Skill is installed under `.agents/skills/`, but automatic discovery in a fresh session has not yet been observed. The stale dynamic catalog observed at that time was rechecked on 2026-11-17; see the latest configuration snapshot below.
### 配置 MCP runtime 更新（2026-11-16）

在这次 2026-11-16 配置切换检查时，全局 `C:\Users\21852\.codex\config.toml` 从 34 操作的 `package-wheel-wsl-py312-v3` 运行环境切换到 `package-mcp-wsl-py312-v1/env/bin/python`。该环境来自同一版 Linux wheel，并安装了带哈希锁定的 MCP 客户端依赖；当时 `pip check` 通过，官方 MCP SDK 2.3.0 可通过 stdio 发现 12 个工具，`inspect_operation` 暴露全部 35 个注册操作，包括 `paired_assay_holdout_prepare`。当时的专用数据根目录为 `package-wheel-wsl-py312-v3/mcp-root`。这是配置切换历史，不是当前解释器路径；最新配置和 desktop 目录复核见 `IMPLEMENTATION_STATUS.md`。

当次复核通过 WSL2 TOML 解析器确认配置语法有效，并确认新解释器、数据根目录均存在。随后使用该次配置启动 stdio 服务，由官方 MCP SDK 2.3.0 初始化会话并调用 `tools/list`：服务返回 12 个工具，`inspect_operation` 参数表包含 35 个操作及 `paired_assay_holdout_prepare`。这验证的是该次配置目标的服务启动和工具目录。其后配置已再次更新，Codex 桌面端重载后的动态目录与 Skill 自动发现仍未验收；旧运行环境和本机工作流结果保留为历史记录。

### 当前源码 MCP 包验收（2026-11-16）

在提交 `8247b82` 后，从当前仓库源码构建 wheel。`environments/tangram-mcp-linux-py312.in` 合并了 Tangram 与 MCP SDK 的精确依赖，`environments/tangram-mcp-linux-py312.lock` 由 uv 针对 Linux/Python 3.12 生成并包含分发包哈希；它固定 PyPI 与 PyTorch CPU wheel 索引，统一使用 `threadpoolctl==3.5.0`。从干净环境复现时，按锁内索引配置安装依赖，并使用 `uv pip install --require-hashes --index-strategy unsafe-best-match -r environments/tangram-mcp-linux-py312.lock`；随后将当前 SpatialMapKit wheel 以 `--no-deps` 安装，再运行 `pip check`。验收使用 Python 3.12.16、SpatialMapKit 0.1.0.dev1、Tangram 1.0.4、MCP SDK 2.3.0 和 threadpoolctl 3.5.0，`pip check` 通过，Tangram 可导入。官方 MCP SDK 2.3.0 的 stdio 调用返回 12 个工具、35 个操作；`list_methods` 报告 Tangram `dependency_ready=true`，synthetic Tangram 配置的只读 `inspect_mapping` 通过，估算工作集约 1.25 GiB。随后经 MCP 完成两次 6 query × 12 reference 的受监督 Tangram 合成流程，均为 6/6 唯一分配且 `truth_read=false`。干净哈希锁环境的一次运行记录为 worker exit 0、wall time 57.96 s、采样峰值进程树 RSS 473,174,016 bytes、输出 137,684 bytes，结果位于 `run_tangram_clean_mcp_v1/`。这证明 Tangram MCP inspect/submit/status 的合成工程流程可运行；Tangram 仍为实验方法，不支持准确性结论或推荐。

### scVI MCP runtime acceptance (2026-11-17)

`environments/scvi-mcp-linux-py312.in` and `.lock` combine the scVI 1.2.1 and MCP SDK 2.3.0 dependencies for Linux/Python 3.12, keeping NumPy 1.26.4. A fresh environment installed the 115-package hash lock with `--require-hashes --index-strategy unsafe-best-match`; `uv pip check --python` passed for all 116 installed packages, and `scvi-tools==1.2.1` imported. Stdio MCP returned 12 tools and 35 operations; `list_methods` reported scVI ready and Tangram unavailable in this interpreter. A truth-free 6×20, 20-epoch supervised scVI run completed six unique assignments with worker exit 0, `truth_read=false`, 60.71 s wall time, 575,619,072-byte sampled peak tree RSS and 217,316 output bytes. A separately submitted `benchmark_evaluation`, after supervisor-confirmed mapping completion, scored the synthetic identity truth 6/6 with `truth_read=evaluator_only`; it reports no cross-method ranking. This is interface and small-fixture runtime evidence only. The configured scVI MCP environment is separate from Tangram because their NumPy pins conflict. Name the second Codex server `spatialmapkit_scvi`, point it at the same confined data root, and use its namespaced tools for scVI configs. Both methods remain experimental. At the time of this test, the open Codex session still needed a reload to discover updated server definitions and Skill content; the current catalog and root checks are recorded in the 2026-11-17 snapshot below, while automatic Skill discovery in a fresh session remains unverified.

### Current-source MCP runtime and interface checks (2026-11-17)

The configured `current-source-mcp-tangram-acceptance-20261116` interpreter resolves `spatialmapkit` and `spatialmapkit.cli` to `/mnt/d/SpatialMapKit/src/spatialmapkit`, version `0.1.0.dev1`. Running `tests/test_workflow.py` in that interpreter produced 24 passing checks. The first combined run of `tests/test_workflow.py` and `tests/test_mcp_interop.py` produced 25 passes and one CLI subprocess timeout: the tiny Python spot mapping itself completed in 16.09 seconds, while the MCP parity test's CLI subprocess limit was 30 seconds. After raising that test-only limit to 60 seconds, the affected `test_official_mcp_sdk_matches_python_and_cli_spot_mapping` passed in 116.47 seconds. It verified matching assignment pairs and capacities through Python, CLI and a newly launched stdio MCP server. This is a synthetic interface check, not biological evidence.

A local WSL process snapshot still showed three long-lived `serve-mcp` processes running from the older `package-wheel-wsl-py312-v3` environment. Therefore the configured current-source interpreter and a newly launched server have direct-source evidence, while the persistent Codex session has not yet been verified against this source. Restart or open a fresh Codex session before claiming live dynamic-catalog or Skill-discovery acceptance.

### Current-source protocol check (2026-11-18)

A new stdio session launched the configured Tangram acceptance interpreter with `PYTHONPATH` set to the current `src/spatialmapkit` tree. The official MCP SDK 2.3.0 listed the tools and read the methods, platforms, tasks and datasets catalogs. The `inspect_operation` MCP enum matched all 36 IDs in `spatialmapkit.operations.OPERATIONS`; the returned catalogs matched the current source registry at 5 methods, 6 platforms, 2 tasks and 31 datasets. The imported package path was `/mnt/d/SpatialMapKit/src/spatialmapkit/__init__.py`. This verifies a fresh source-backed stdio server and current source catalog parity, not the already-running Codex desktop sessions. A local process snapshot showed four long-lived MCP servers across the configured Tangram and scVI environments, but the snapshot does not prove which module each process loaded. The Codex window was minimized during this check, so live dynamic-catalog refresh and automatic Skill discovery remain unverified.

### Direct-source CLI/catalog parity recheck (2026-11-18)

Using the configured Linux/Python 3.12 acceptance environment with `PYTHONPATH=/mnt/d/SpatialMapKit/src`, a read-only check compared the CLI JSON for `methods`, `platforms`, `tasks` and `datasets` with the corresponding Python catalog functions. Counts and catalog payload lengths agreed: 5 methods, 6 platforms, 2 tasks and 31 datasets; the source operation registry contains 36 operation IDs. This confirms current CLI/Python catalog parity in that configured runtime. It does not exercise a complete CLI/Python/MCP operation or prove the persistent desktop MCP process refreshed; fresh-session Skill discovery is still unverified.

### Same-input operation parity after CelLink registration (2026-11-18)

The focused test `tests/test_mcp_interop.py::test_official_mcp_sdk_matches_python_and_cli_spot_mapping` passed on the current source (1 passed in 134.90 seconds). It launched a fresh stdio MCP server and compared the same synthetic spot mapping through Python, CLI and MCP; assignments and capacities matched. This closes code-side operation parity for this tested path and current source. It does not refresh the persistent Codex desktop server or observe automatic Skill discovery. The `computer-use` skill prohibits automating the Codex desktop app and its extensions, so those host-side checks remain explicit open items rather than being repeated through UI automation.

### Windows app-server Skill and MCP catalog check (2026-11-19)

A fresh Windows Codex `app-server` JSON-RPC session initialized successfully. With `skills/list` forced to reload for `D:\SpatialMapKit`, it reported both the repository Skill (`D:\SpatialMapKit\.agents\skills\spatialmapkit\SKILL.md`) and user Skill (`C:\Users\21852\.agents\skills\spatialmapkit\SKILL.md`) as enabled. A `mcpServerStatus/list` request filtered to `spatialmapkit` and `toolsAndAuthOnly` returned server info version `0.1.0.dev1`, 12 tools and `toolsError=null`. `runtimeStatus` was null because this standalone app-server was not attached to a Codex conversation thread. A follow-up request with the active conversation's thread ID returned `thread not found`; therefore this check proves fresh app-server Skill discovery and configured MCP catalog initialization, not that the persistent desktop conversation refreshed or invoked a tool. The temporary app-server exited with code 0. No desktop UI automation was used.

### Current-source MCP failure-path and root-confinement check (2026-11-19)

After commit `5457ebc`, the focused test `tests/test_mcp_interop.py::test_python_cli_mcp_share_validation_errors_and_mcp_root_confinement` passed in the configured WSL2 acceptance interpreter (1 passed, 48.08 s). It compares the same invalid mapping configuration's `ContractError` type and message across Python, CLI and a freshly launched stdio MCP server, then verifies MCP rejection of both relative and absolute config paths outside the configured data root and a valid in-root config whose spatial input resolves outside that root. Together with the previously passing success-path parity test, this covers one valid operation path and the specified validation/root-boundary paths. It does not exercise the persistent Codex desktop session; that UI invocation remains unverified.

### Fresh Codex CLI session check (2026-11-19)

Three ephemeral `codex exec` sessions were started from `D:\SpatialMapKit`. The first session discovered the project-level SpatialMapKit Skill and attempted to read `.agents/skills/spatialmapkit/SKILL.md`; its Node REPL failed before reading the file because the Windows sandbox reported `registered Core launch requires an installed app`. The same session's visible tool catalog contained the configured `spatialmapkit` MCP `list_methods` and `list_tasks` tools, but both read-only calls were rejected with `MCP tool call requires approval, but approval policy is never`. A second session using `--approve-for-me` and a third session using the CLI approval bypass did not expose those project tools. `codex mcp list` showed both `spatialmapkit` servers enabled but with auth status `Unsupported` in the CLI. No shell command, file change, or mapping job ran inside any session. This confirms project Skill discovery in a fresh CLI context but does not validate loading the Skill contents or invoking the project MCP from that CLI. The separate fresh Windows app-server `skills/list` and `mcpServerStatus/list` evidence and the direct stdio MCP root-confinement tests remain valid for their recorded scopes. Keep fresh CLI MCP invocation open; do not report it as passed.

### Ephemeral read-only app-server thread acceptance (2026-11-19)

A persistent Windows app-server stdio session started an ephemeral thread in `D:\SpatialMapKit` with `approvalPolicy=never` and `sandbox=read-only`; the thread was not attached to the active conversation and no global settings changed. A forced `skills/list` reload discovered the repository `spatialmapkit` Skill and user Skill with no scan errors. In that same fresh thread, `mcpServerStatus/list` reported the configured `spatialmapkit` server `runtimeStatus=connected`, version `0.1.0.dev1`, and 12 tools. Actual `mcpServer/tool/call` requests to `list_methods` and `list_tasks` both succeeded. In a second fresh read-only thread, calling `inspect_operation` with `config_path=../outside.json` returned `ContractError: path escapes configured MCP data root`; the app-server exited normally. This directly verifies fresh app-server Skill discovery, MCP availability, read-only catalog invocation and root confinement. It does not show that the persistent desktop thread refreshed, nor repair the separate `codex exec` Node REPL failure when that CLI attempts to read the Skill body. Do not change global approval settings or use approval bypasses.
