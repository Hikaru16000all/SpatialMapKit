# 图像容量与稀有类型抽样

## 从 Visium 图像估计空间点容量

对 Visium DAPI 图像，Cellpose-SAM 或其他经过核查的分割方法可以生成核标签。SpatialMapKit 将每个标签的质心分配给最近的组织内 spot；只有质心位于 spot 半径范围内时才计入该 spot。核数是图像来源的容量估计，不等于经过人工确认的细胞数，也不提供细胞身份。

先按项目中的 [Cellpose-SAM 配置](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/examples/segmentation/visium_dapi_mouse_brain_section_1_cellpose_sam_v1.json)检查图像、通道和像素尺寸，再运行固定分割操作。分割结束后，使用 `result.json` 中的 `labels` 路径生成容量表：

```bash
spatialmapkit estimate-visium-capacity \
  --labels nuclei_labels.npz \
  --positions tissue_positions.csv \
  --scalefactors scalefactors_json.json \
  --dataset-id DATASET --slice-id SECTION --split-id all \
  --memory-mib 512 --output capacities.csv
```

容量表须覆盖待映射的完整空间 ID 轴，包括零容量点。先核对图像与空间坐标是否注册到同一坐标系，再对容量表做抽样可视检查。项目记录了七张切片上的自动分割容量比较，但自动分割结果不是人工金标准；具体样本、指标和适用范围见[容量比较记录](https://github.com/Hikaru16000all/SpatialMapKit/blob/main/docs/METHOD_SELECTION.md#prior-capacity-module-benchmark-evidence)。

## CytoSPACE 的稀有类型有放回补采

CytoSPACE 先按细胞类型估算每类所需细胞数，再从参考中抽取相应类型。某类型的需求超过参考细胞数时，抽样可以重复该类型中的来源细胞。每次抽样都有独立 `reference_instance_id`；`reference_id` 指回原始参考测量行，可以重复。解码器只会把每个抽样实例分配一次，因此分配槽仍然一对一对应抽样实例。

重复抽样表示算法重复使用同一条参考测量，不会创造新的实验观测。查看结果时应同时报告实例数、不同来源细胞数和重复次数。其他映射路线仍遵守各自的唯一性约束。
