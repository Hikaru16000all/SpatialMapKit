# 图像容量与稀有类型抽样

## 从 Visium 图像估计空间点容量

### 准备 Brain Section 1 教程输入

教程使用 10x Genomics 的 [Adult Mouse Brain Section 1 (Coronal), DAPI](https://www.10xgenomics.com/datasets/adult-mouse-brain-section-1-coronal-stains-dapi-anti-neu-n-1-standard-1-1-0)。该样本是 C1 区域，10x 记录 2,903 个组织内 spot，并以 CC BY 4.0 发布。另一个名为“Mouse Brain Section (Coronal)”的 10x 样本有 2,702 个组织内 spot；不要把它与 Section 1 混用。

Notebook 需要以下文件：

| 环境变量 | 文件要求 |
|---|---|
| `SPATIALMAPKIT_BRAIN_DATA` | Section 1 数据目录；下含 `prepared/st_raw.h5ad`、`spatial_extracted/spatial/tissue_positions_list.csv` 和 `spatial_extracted/spatial/scalefactors_json.json` |
| `SPATIALMAPKIT_BRAIN_REFERENCE` | 皮层/海马参考 H5AD，73,347 个细胞，`obs` 含 `subclass_label`，`obs_names` 和 `var_names` 使用稳定 ID |
| `SPATIALMAPKIT_SEGMENTATION_MANIFEST` | Cellpose-SAM `result.json`；文件内 `labels` 指向 `labels.npz`。也可设 `SPATIALMAPKIT_BRAIN_MASK`，或用 `SPATIALMAPKIT_BRAIN_CENTROIDS` 指定含 `x`、`y` 列的 CSV/CSV.GZ |
| `CYTOSPACE_PYTHON` | 单独安装 CytoSPACE 1.1.0 的 Python 可执行文件 |

PowerShell 示例：

```powershell
$env:SPATIALMAPKIT_BRAIN_DATA = 'D:\data\brain_section_1'
$env:SPATIALMAPKIT_BRAIN_REFERENCE = 'D:\data\cortex_hippocampus_reference.h5ad'
$env:SPATIALMAPKIT_SEGMENTATION_MANIFEST = 'D:\data\cellpose\result.json'
$env:CYTOSPACE_PYTHON = 'D:\envs\cytospace\python.exe'
uv pip install --python runtime\core-win-py313\Scripts\python.exe "jupyterlab>=4,<5" "matplotlib>=3.8,<4"
runtime\core-win-py313\Scripts\jupyter-lab.exe docs\site\first_real_slice.ipynb
```

Notebook 使用的 JupyterLab 和 Matplotlib 属于可选依赖；上面的命令将它们安装到 SpatialMapKit 核心环境。Notebook 每次会创建新的输出目录，并打印 `capacities.csv` 路径。运行 RNA 留出教程前，把该路径设为 `SPATIALMAPKIT_BRAIN_CAPACITY_CSV`。空间数据、参考 H5AD 和 CytoSPACE 环境不包含在仓库中。

若设置了 `SPATIALMAPKIT_BRAIN_CENTROIDS`，容量计算使用该 CSV；若设置了 `SPATIALMAPKIT_BRAIN_MASK`，则使用该标签图。两者不能同时设置。未设置覆盖项时，Notebook 优先读取分割清单中的标签图，其次读取默认质心 CSV。

当前 73,347 细胞参考的 profile manifest 同时声明了 `complete_unselected` 和 `truth_n_used_for_pool_selection=true`。在这条来源记录得到解释前，Notebook 展示的是可追溯工作流，不构成独立生物学验证。

### 估计容量

对 Visium DAPI 图像，Cellpose-SAM 或其他经过核查的分割方法可以生成核标签。SpatialMapKit 将每个标签的质心分配给最近的组织内 spot；只有质心位于 spot 半径范围内时才计入该 spot。核数是图像来源的容量估计，不等于经过人工确认的细胞数，也不提供细胞身份。

项目可以从稀疏标签图或 Cellpose-SAM 输出的核中心点 CSV/CSV.GZ 生成容量表。后一种方式不需要把整张标签图读入内存。每个核中心只计入最近的一个组织内 spot，且距离不得超过 spot 半径；未落入任何 spot 的核单独计数。

```bash
spatialmapkit estimate-capacity \
  --centroids cellpose_sam_centroids.csv.gz \
  --positions tissue_positions.csv \
  --scalefactors scalefactors_json.json \
  --dataset-id DATASET --slice-id SECTION --split-id all \
  --memory-mib 512 --segmentation-manifest cellpose_result.json \
  --output capacities.csv
```

标签图输入仍可用 `--labels nuclei_labels.npz`。可选的 `--segmentation-manifest` 会把分割运行记录写入 `capacities.csv.manifest.json`；CSV 保持 CytoSPACE 兼容，sidecar 记录坐标规则、源文件和未使用评价真值。Visium 小鼠脑第一切片的端到端示例见[真实切片教程](first_real_slice.ipynb)。

容量表须覆盖待映射的完整空间 ID 轴，包括零容量点。先核对图像与空间坐标是否注册到同一坐标系，再对容量表做抽样可视检查。项目记录了七张切片上的自动分割容量比较，但自动分割结果不是人工金标准；具体样本、指标和适用范围见[容量比较记录](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/METHOD_SELECTION.md#prior-capacity-module-benchmark-evidence)。

## CytoSPACE 的稀有类型有放回补采

CytoSPACE 先按细胞类型估算每类所需细胞数，再从参考中抽取相应类型。某类型的需求超过参考细胞数时，抽样可以重复该类型中的来源细胞。每次抽样都有独立 `reference_instance_id`；`reference_id` 指回原始参考测量行，可以重复。解码器只会把每个抽样实例分配一次，因此分配槽仍然一对一对应抽样实例。

重复抽样表示算法重复使用同一条参考测量，不会创造新的实验观测。查看结果时应同时报告实例数、不同来源细胞数和重复次数。其他映射路线仍遵守各自的唯一性约束。
