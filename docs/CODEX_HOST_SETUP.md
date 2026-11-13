# Codex 主机接入

本文说明如何把 SpatialMapKit 接入 Codex 桌面端。核心 Python 包、MCP 服务和 Skill 使用同一份项目操作定义。配置 Codex 只会开放固定 MCP 工具；所有路径仍受数据根目录限制。

## 1. 安装项目 Skill

Codex 从项目的 `.agents/skills/` 目录发现项目级 Skill，从用户级 `~/.agents/skills/` 目录发现该用户可用于所有项目的 Skill。SpatialMapKit 仓库中的可分发源文件位于 `skills/spatialmapkit/`。

若只在 SpatialMapKit 仓库中使用，可在仓库根目录执行：

```powershell
New-Item -ItemType Directory -Force .agents\skills | Out-Null
Copy-Item -Recurse skills\spatialmapkit .agents\skills\spatialmapkit
```

若该 Skill 需要用于所有项目，请将整个 `skills/spatialmapkit/` 目录复制到用户级 `~/.agents/skills/spatialmapkit/`。Skill 会引用项目文档；使用者应保留 SpatialMapKit 检出目录，并在需要详细配置时从项目的 `README.md` 与 `docs/` 查阅。完成安装后，启动新的 Codex 对话以重新发现 Skill。

## 2. 配置 stdio MCP 服务

先在服务实际运行的 Linux/WSL 环境中安装 SpatialMapKit 及其 MCP 依赖，并准备一个专用数据根目录。MCP 服务只访问配置数据根目录中的输入、配置和输出。不要把包含无关文件的宽泛目录设为数据根目录。

在 Codex 的 `config.toml` 中加入以下示例，并将两处 `/mnt/d/SpatialMapKit` 替换为实际的 WSL 项目路径，将数据根目录替换为专用目录：

```toml
[mcp_servers.spatialmapkit]
command = "wsl.exe"
args = [
  "--",
  "/mnt/d/SpatialMapKit/runtime/package-wheel-wsl-py312-v1/bin/python",
  "-m",
  "spatialmapkit",
  "serve-mcp",
  "--root",
  "/mnt/d/SpatialMapKit/runtime/package-wheel-wsl-py312-v1/mcp-root"
]
```

上述解释器路径对应仓库内的验收环境，只适用于本机复核。正式部署应将 `command` 与 `args` 指向已安装固定环境的解释器和用户专用数据根目录。MCP 服务使用标准输入输出承载协议消息；不要在启动命令外层添加会向标准输出写入文字的 shell 初始化命令。

重启 Codex 后，确认工具列表出现 `list_methods`、`inspect_mapping` 和 `submit_mapping` 等 SpatialMapKit 工具。先使用只读列表与配置检查，再由用户明确授权实际计算。长任务使用 detached submit，并查询作业状态。

## 3. 当前验收边界

仓库已用官方 MCP Python SDK 验证安装包的 stdio 启动、结构化工具响应、分离提交和任务状态查询。该验证没有连接 Codex 桌面端，因此不能证明 Codex 配置加载、Skill 自动发现或桌面端完整操作已经通过验收。Codex 主机验收需在目标主机完成 Skill 发现、MCP 工具列表、只读检查及一个小型用户示例后，记录客户端版本、安装环境和结果。

### 本机 Codex CLI 探测记录

2026-11-14 使用 Codex CLI `0.167.0-alpha.4.1` 和上述全局 MCP 配置进行了三次临时只读探测。一次探测成功调用 `spatialmapkit.list_methods`，返回 `scvi_latent` 与 `tangram` 为 `experimental`、`pearson` 与 `cosine` 为 `comparator_only`、`native_score_graph` 为 `interchange_only`，且没有正式推荐。该探测未运行 shell 或 mapping。

另一次显式引用 `$spatialmapkit` Skill 的探测和一次普通 MCP 探测都报告工具未出现在当前会话可用工具中。Codex 进程同时报告无法以 UTF-8 解码 `wsl.exe` 的 stderr。由于同一配置下工具可用性不稳定，当前记录仅证明 MCP 至少成功调用一次，不能作为稳定的 Codex CLI 或桌面端验收。下一步应在目标桌面新会话复核工具发现和只读调用，并查明会话间工具列表不一致的原因。
