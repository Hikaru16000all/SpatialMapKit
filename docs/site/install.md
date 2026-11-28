# 安装并检查输入

SpatialMapKit 当前核心环境支持 Python 3.11 及以上。项目提供 Linux/WSL2 Python 3.12 与 Windows Python 3.13 的锁文件。第一次使用时，请在项目目录创建独立环境。

## Windows PowerShell

```powershell
uv python install 3.13.3
uv venv --python 3.13.3 runtime\core-win-py313
uv pip sync --python runtime\core-win-py313\Scripts\python.exe `
  --require-hashes environments\core-win-py313.lock
uv pip install --python runtime\core-win-py313\Scripts\python.exe `
  --no-deps --no-build-isolation -e .
uv pip check --python runtime\core-win-py313\Scripts\python.exe
runtime\core-win-py313\Scripts\spatialmapkit.exe methods
```

## Linux 或 WSL2

```bash
python3.12 -m venv runtime/core-linux-py312
. runtime/core-linux-py312/bin/activate
python -m pip install --require-hashes --only-binary=:all: \
  -r environments/core-linux-py312.lock
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
spatialmapkit methods
```

## 输入矩阵

空间矩阵和参考矩阵使用 AnnData H5AD：细胞或空间点放在行，RNA 基因放在列，稳定 ID 分别放在 `obs_names` 与 `var_names`，测量值放在 `X`。空间坐标可以放在 `obsm["spatial"]`。配对 ATAC 或蛋白矩阵也要有稳定的参考细胞 ID；矩阵行顺序可以与 RNA 不同。

映射前检查所用数据层的含义。所有输入值必须有限。Pearson 和 cosine 可使用含负值的 z-score、SCTransform 残差、CLR 或批次校正表达；scVI 适配器要求原始非负整数 RNA 计数，Tangram 要求非负 RNA 层。配对测量按来源 ID 转移并保留原值。用 `spatialmapkit inspect CONFIG.json` 查看输入轴和资源估算，再运行 `spatialmapkit run CONFIG.json`。

完整的字段说明和各平台导入范围见仓库中的[配置指南](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/USER_GUIDE.md)和[平台支持矩阵](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/PLATFORM_SUPPORT_MATRIX.md)。

## CPU 与 GPU

核心安装不要求 CUDA。Pearson、cosine 和默认方法配置使用 CPU。Tangram、scVI 可在各自锁定的可选环境中设置 `method_parameters.accelerator` 为 `"gpu"` 或 `"auto"`；Cellpose-SAM 的分割配置使用顶层 `device: "cuda"` 或 `"auto"`。明确请求 GPU 时，启动该作业的 Python 环境必须能看到兼容的 CUDA 设备；适配器会在启动前检查可用性。受监督执行器会按该配置保留或屏蔽 `CUDA_VISIBLE_DEVICES`，并把请求模式和可见设备写入 `resource_usage.json`。

`budget.memory_gib` 约束的是主机进程树 RSS，不是 GPU 显存。GPU 作业仍需单独确认设备空闲显存和 CUDA/框架版本；当前工程验收尚未包含 GPU 实机运行，因此不要把 GPU 配置可用等同于 GPU 性能或显存门槛已验收。
