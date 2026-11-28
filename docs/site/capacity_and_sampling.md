# 图像容量与稀有类型抽样

## 从 Visium 图像估计空间点容量

对 Visium DAPI 图像，Cellpose-SAM 或其他经过核查的分割方法可以生成核标签。SpatialMapKit 将每个标签的质心分配给最近的组织内 spot；只有质心位于 spot 半径范围内时才计入该 spot。核数是图像来源的容量估计，不等于经过人工确认的细胞数，也不提供细胞身份。

项目可以从稀疏标签图或 Cellpose-SAM 输出的核中心点 CSV/CSV.GZ 生成容量表。后一种方式不需要把整张标签图读入内存。每个核中心只计入最近的一个组织内 spot，且距离不得超过 spot 半径；未落入任何 spot 的核单独计数。

```bash
spatialmapkit estimate-visium-capacity \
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
