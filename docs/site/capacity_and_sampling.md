# 容量估计与稀有类型抽样

## 从 Visium 图像估计空间点容量

### 准备 Brain Section 1 教程输入

教程使用 10x Genomics 的 [Adult Mouse Brain Section 1 (Coronal), DAPI](https://www.10xgenomics.com/datasets/adult-mouse-brain-section-1-coronal-stains-dapi-anti-neu-n-1-standard-1-1-0)。该样本是 C1 区域，10x 记录 2,903 个组织内 spot，并以 CC BY 4.0 发布。另一个名为“Mouse Brain Section (Coronal)”的 10x 样本有 2,702 个组织内 spot；不要把它与 Section 1 混用。

Notebook 需要以下文件：

| 环境变量 | 文件要求 |
|---|---|
| `SPATIALMAPKIT_BRAIN_DATA` | 仓库目录 `data/visium_dapi_mouse_brain_section_1`；其 `source/` 含 `tissue_positions_list.csv`、`scalefactors_json.json` 和配准图像 |
| `SPATIALMAPKIT_BRAIN_POSITIONS` | 可选；Space Ranger `tissue_positions_list.csv` 路径。Notebook 自动查找 `source/`、`source/spatial/` 和 `spatial_extracted/spatial/` |
| `SPATIALMAPKIT_BRAIN_SCALEFACTORS` | 可选；与坐标和配准图像对应的 `scalefactors_json.json` 路径；自动查找与坐标相同的目录 |
| `SPATIALMAPKIT_BRAIN_MATRIX` | 可选；10x filtered matrix 目录，默认是 `source/filtered_feature_bc_matrix/`。Notebook 按组织内 spot 条码生成 `prepared/st_raw.h5ad` |
| `SPATIALMAPKIT_BRAIN_REFERENCE` | 可选；优先使用仓库 `data/brain_cortex_hippocampus_73347/reference.h5ad`，否则使用数据目录 `reference/cellxgene_6f393853-d24f-4e75-bea5-92747b78f1d3.h5ad`；运行时核对细胞、特征 ID 和 `subclass_label` |
| `SPATIALMAPKIT_SEGMENTATION_MANIFEST` | Cellpose-SAM `result.json`；文件内 `labels` 指向 `labels.npz`。也可设 `SPATIALMAPKIT_BRAIN_MASK`，或用 `SPATIALMAPKIT_BRAIN_CENTROIDS` 指定含 `x`、`y` 列的 CSV/CSV.GZ |
| `CYTOSPACE_PYTHON` | 单独安装 CytoSPACE 1.1.0 的 Python 可执行文件 |
| `CYTOSPACE_RSCRIPT` | 项目锁定的 Rscript，搭配官方 Seurat 3.2.3 |

在 Windows PowerShell 中，可从 10x 官方发布地址下载 filtered matrix、spatial 文件和完整 DAPI TIFF。再从 CELLxGENE 下载参考 H5AD。全分辨率 TIFF 约 3.53 GB，参考 H5AD 约 2.16 GB；另为解压和分割输出预留空间。若你已经有 `source/` 中的图像和 Space Ranger 文件，可跳过对应下载命令。

CytoSPACE 的 Python 与 R 估计器使用同一个隔离环境。该环境基于官方 v1.1.0 锁，但将已无法从 PyPI 获取的 OR-Tools `9.2.9972` 替换为已验证可导入 `ortools.graph.pywrapgraph` 的 `9.3.10497`。映射使用 `lap_CSPR`，因此结果须标为依赖适配版；导入检查不等于求解器结果等价或方法资格。具体依据见 [CytoSPACE 运行环境说明](cytospace_runtime.md)。建议在 Linux/WSL2 从仓库根目录创建：

```bash
export CONDA_PKGS_DIRS="$PWD/runtime/conda-pkgs"
conda env create --prefix runtime/cytospace-v1.1.0 --file environments/cytospace-v1.1.0.yml
export CYTOSPACE_PYTHON="$PWD/runtime/cytospace-v1.1.0/bin/python"
export CYTOSPACE_RSCRIPT="$PWD/runtime/cytospace-v1.1.0/bin/Rscript"
```

Notebook 在导出大型 CytoSPACE 输入前会检查 Rscript、Seurat `3.2.3` 及估计器所需的 R 包；版本或依赖不符会立即停止。

```powershell
$env:SPATIALMAPKIT_BRAIN_DATA = (Resolve-Path 'data\visium_dapi_mouse_brain_section_1').Path
$source = Join-Path $env:SPATIALMAPKIT_BRAIN_DATA 'source'
$reference = Join-Path $env:SPATIALMAPKIT_BRAIN_DATA 'reference'
New-Item -ItemType Directory -Force $source, $reference | Out-Null
Invoke-WebRequest 'https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain_Coronal_Section_1/V1_Adult_Mouse_Brain_Coronal_Section_1_filtered_feature_bc_matrix.tar.gz' -OutFile (Join-Path $source 'filtered_feature_bc_matrix.tar.gz')
tar -xzf (Join-Path $source 'filtered_feature_bc_matrix.tar.gz') -C $source
Invoke-WebRequest 'https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain_Coronal_Section_1/V1_Adult_Mouse_Brain_Coronal_Section_1_spatial.tar.gz' -OutFile (Join-Path $source 'spatial.tar.gz')
tar -xzf (Join-Path $source 'spatial.tar.gz') -C $source
Invoke-WebRequest 'https://cf.10xgenomics.com/samples/spatial-exp/1.1.0/V1_Adult_Mouse_Brain_Coronal_Section_1/V1_Adult_Mouse_Brain_Coronal_Section_1_image.tif' -OutFile (Join-Path $source 'V1_Adult_Mouse_Brain_Coronal_Section_1_image.tif')
Invoke-WebRequest 'https://datasets.cellxgene.cziscience.com/6f393853-d24f-4e75-bea5-92747b78f1d3.h5ad' -OutFile (Join-Path $reference 'cellxgene_6f393853-d24f-4e75-bea5-92747b78f1d3.h5ad')
```

在 Windows 下载数据后，请从 WSL2 的仓库目录运行 Notebook。CytoSPACE 插件需要在同一 Linux 内核中启动项目 Python、CytoSPACE Python 和 Rscript；Windows Python 内核不能直接调用 WSL 环境里的 Rscript。

先按[安装页](install.md)创建 `runtime/core-linux-py312`，再按上文创建 `runtime/cytospace-v1.1.0`。然后在 WSL2 仓库根目录执行：

```bash
cd /mnt/d/SpatialMapKit
source runtime/core-linux-py312/bin/activate
export SPATIALMAPKIT_BRAIN_DATA="$PWD/data/visium_dapi_mouse_brain_section_1"
export CYTOSPACE_PYTHON="$PWD/runtime/cytospace-v1.1.0/bin/python"
export CYTOSPACE_RSCRIPT="$PWD/runtime/cytospace-v1.1.0/bin/Rscript"
python -m pip install "jupyterlab>=4,<5" "matplotlib>=3.8,<4"
python -m jupyter lab --no-browser docs/site/first_real_slice.ipynb
```

Notebook 使用的 JupyterLab 和 Matplotlib 属于可选依赖。对仓库登记的 Brain Section 1 数据，Notebook 会自动找到已有的 Cellpose-SAM 分割清单和质心表；不需要手动填写分割清单路径。若用户重新运行了分割，请按[用户指南](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/USER_GUIDE.md#estimate-spot-capacity-from-segmented-nuclei)检查并提交 `examples/segmentation/visium_dapi_mouse_brain_section_1_cellpose_sam_v1.json` 作业，再把新作业的 `result.json` 路径设为 `SPATIALMAPKIT_SEGMENTATION_MANIFEST`。Notebook 每次会创建新的输出目录，并打印 `capacities.csv` 路径。运行 RNA 留出教程前，把该路径设为 `SPATIALMAPKIT_BRAIN_CAPACITY_CSV`。

对于仓库中已登记的 Brain Section 1 数据布局，Notebook 会自动找到 `spatial_extracted/spatial/` 下的坐标文件、仓库中的脑参考 H5AD，以及 `segmentation_gpu/cellpose_sam/` 下的历史质心表和分割清单。自有文件放在其他位置时，再使用上述环境变量覆盖路径。历史清单仍按历史记录处理，不代表本轮重新分割或通过了独立分割准确性评价。

若设置了 `SPATIALMAPKIT_BRAIN_CENTROIDS`，容量计算使用该 CSV；若设置了 `SPATIALMAPKIT_BRAIN_MASK`，则使用该标签图。两者不能同时设置。未设置覆盖项时，Notebook 优先读取分割清单中的标签图，其次读取默认质心 CSV。

(cellpose-sam-segmentation)=
### 从 DAPI 图像运行 Cellpose-SAM

干净下载的数据不包含历史分割掩膜。要从图像重新生成核实例标签，在核心环境安装 Notebook 与分割可选依赖，然后从仓库根目录检查并提交 Cellpose-SAM 示例：

```bash
python -m pip install -e '.[notebooks,cellpose-sam]'
spatialmapkit inspect-operation examples/segmentation/visium_dapi_mouse_brain_section_1_cellpose_sam_v1.json \
  --operation cellpose_sam_segmentation
spatialmapkit submit examples/segmentation/visium_dapi_mouse_brain_section_1_cellpose_sam_v1.json \
  --operation cellpose_sam_segmentation \
  --job-directory jobs/visium-brain-section-1-cellpose-sam-v1
spatialmapkit job-status jobs/visium-brain-section-1-cellpose-sam-v1
```

配置从 OME 元数据选择 DAPI 通道，使用 Cellpose 4.2.1 与固定的 `cpsam_v2` 权重。首次运行会下载权重；权重不随软件包分发。当前示例预算为 32 GiB 内存、8 GiB 磁盘、4 线程和 4 小时。`inspect-operation` 先检查图像、预算与目标目录；通过预检后再提交任务。`device: auto` 在 PyTorch 检测到 CUDA 时使用 GPU，否则走 CPU。完整模型权重许可和运行限制见[用户指南](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/USER_GUIDE.md#estimate-spot-capacity-from-segmented-nuclei)。

任务成功后，将 `outputs/visium_dapi_mouse_brain_section_1_cellpose_sam_v1/result.json` 设为 `SPATIALMAPKIT_SEGMENTATION_MANIFEST`，再运行真实切片 Notebook。每次重跑应更换输出目录和 job directory。核数只作为图像容量估计；单靠分割实例数不能验证细胞数或空间映射准确性。

当前 73,347 细胞参考的来源清单保留了一个 schema 外字段 `truth_n_used_for_pool_selection=true`，与正式字段不一致。只读核对表明，原始 CELLxGENE 文件与教程使用的 H5AD 都有 73,347 个细胞，且全部 `obs_names` 按相同顺序一致；正式字段和参考构建代码均记录 `complete_unselected` 与 `truth_n_used_for_selection=false`。因此教程使用的是完整参考池，没有按空间真值删减细胞。来源清单中的矛盾字段仍会随来源记录保留；全量 ID 一致只说明参考池未被删减，不证明空间映射准确，映射能力由后续留出空间 RNA 评价检验。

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

### 从空间 RNA 估计容量

CytoSPACE 也可根据每个 spot 的 RNA 总量估计细胞数。它先按 spot 归一化到 CPM，计算 `log2(1 + CPM)` 并对基因求和，再以最小点和平均点拟合容量。最小点锚定为 1（若最小 RNA 总量为零则为 0），平均点锚定到 `mean_cell_numbers`；Visium 默认值为 5。

```bash
spatialmapkit estimate-capacity \
  --rna spatial_raw_counts.h5ad \
  --dataset-id DATASET --slice-id SECTION --split-id all \
  --mean-cell-numbers 5 --layer counts --output capacities_rna.csv
```

输入层必须是有限、非负整数计数。实现按行分块计算并保留 CSR/CSC 稀疏矩阵，不把整张稀疏矩阵转成稠密数组。容量表与图像估计使用相同列，可按 `spot_id` 逐点比较。该结果是 RNA 推算值；使用它作为映射容量时，不能再作为独立容量真值评价。

容量表须覆盖待映射的完整空间 ID 轴，包括零容量点。先核对图像与空间坐标是否注册到同一坐标系，再对容量表做抽样可视检查。项目记录了七张切片上的自动分割容量比较，但自动分割结果不是人工金标准；具体样本、指标和适用范围见[容量比较记录](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/METHOD_SELECTION.md#prior-capacity-module-benchmark-evidence)。

## CytoSPACE 的稀有类型有放回补采

CytoSPACE 先按细胞类型估算每类所需细胞数，再从参考中抽取相应类型。某类型的需求超过参考细胞数时，抽样可以重复该类型中的来源细胞。每次抽样都有独立 `reference_instance_id`；`reference_id` 指回原始参考测量行，可以重复。解码器只会把每个抽样实例分配一次，因此分配槽仍然一对一对应抽样实例。

重复抽样表示算法重复使用同一条参考测量，不会创造新的实验观测。查看结果时应同时报告实例数、不同来源细胞数和重复次数。其他映射路线仍遵守各自的唯一性约束。

Brain Section 1 的 10x 空间矩阵保留原始 `gene_ids`，参考 H5AD 以 Ensembl ID 为特征轴。真实切片 Notebook 先调用 `feature_link_prepare`，只按这些来源 ID 做精确匹配，并审计写出值；不猜测基因别名或合并重复特征。本切片得到 25,930 个匹配特征、6,355 个未匹配特征，2,903 个 spot 均保留。

该 73,347 细胞全量示例的 CytoSPACE 适配器静态预检约需 183 GiB 内存和 54 GiB 临时磁盘。这是保守规划估算，不是实测峰值。Notebook 会先检查资源；预算不足时应停止运行，不要自动裁掉参考细胞或特征。
