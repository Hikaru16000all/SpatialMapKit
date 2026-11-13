# Native image segmentation (experimental)

## Real-image evidence and failed quality gate

An independent H&E nuclear-boundary candidate is [NuInsSeg](https://www.nature.com/articles/s41597-024-03117-2), which provides manually delineated instance masks. The [StarDist model documentation](https://github.com/stardist/stardist) identifies MoNuSeg training images and TNBC as the training sources for `2D_versatile_he`, not NuInsSeg; verify image-level overlap before calling a selected case independent. A bounded background listing of the public archive is in progress to identify the smallest matching original image and labeled mask without fetching the entire archive. A prior 120-second listing timed out under the observed network rate, so the retry has a 600-second cap. Any resulting case would test H&E nuclear segmentation against independent annotations, not automatically prove Visium HD registration, cell boundaries or biological reconstruction. Separately, the ENACT lung expert GeoJSON inspected from its [public annotation archive](https://zenodo.org/records/15211043) contains eight tissue-region annotations represented as multipolygons; those regions are not individual nuclear boundary truth and must not be used as such.

The Python function `spatialmapkit.segmentation_metrics.instance_segmentation_metrics(predicted, observed)` compares two already aligned, same-size nonnegative integer instance masks, with zero as background. It uses maximum-cardinality one-to-one matching at a declared IoU threshold (default 0.5), reports matched/false-positive/false-negative objects, precision, recall, F1 and mean matched IoU, and separately counts any-overlap split/merge diagnostics. Empty denominators remain undefined. An optional boolean `valid_mask` excludes ambiguous pixels, discloses completely and partially excluded objects, and evaluates partially covered objects only on valid pixels. It does not rescale or register inputs, establish truth independence or claim whole-cell quality.

The same calculation is exposed as the resource-supervised `segmentation_instance_evaluation` operation through `spatialmapkit submit ... --operation segmentation_instance_evaluation` and MCP `inspect_operation` / `submit_operation`. It accepts the segmentation stage's sparse `prediction` NPZ, a single-frame integer `truth` TIFF or PNG, an optional integer `ambiguous_mask` image where nonzero pixels are excluded, a new `output` directory, `truth_provenance` and `coordinate_system` declarations, optional `iou_threshold` and `memory_mib`, and a resource `budget`. File paths resolve relative to the JSON config. Pillow 11.0.0 is available via the project's `image-evaluation` extra or the existing segmentation runtime. Shape checks do not prove registration or annotation independence; the report explicitly marks both unverified. `examples/segmentation/nuinsseg_human_bladder_01.json` and its `_evaluation.json` companion freeze the first case, the authors' recommended modified instance mask and the accompanying ambiguous-region mask. A real execution and quality evaluation remain pending.

The first direct-download run reached its 600-second wall limit while fetching the 5,294,730-byte fixed model asset; its partial archive and supervisor failure remain in `outputs/visium_hires_stardist_v1`. No inference result was claimed. The offline-bundle retry `outputs/visium_hires_stardist_v2_offline` completed natively with the original thresholds (`prob_thresh=0.692478`, `nms_thresh=0.3`): 588 objects, 3,842,000 pixels, worker wall 75.30 s, sampled peak RSS 1,282,424,832 bytes and one enforced CPU.

**Visual QC failed:** the source/boundary preview shows most detected objects on external fiducial circles while tissue nuclei are largely missed. This is a functional execution test on a downscaled hires image, not a qualified cell-segmentation example. The native output remains unchanged and is not used to recommend segmentation quality. No threshold was tuned after viewing it.

The original uncompressed RGB TIFF is 11,757 × 11,291 pixels, versus the supplied hires scale factor 0.17011142. Its original image coordinates match the measured spot coordinate system; physical pixel calibration is not independently verified. The full-resolution example uses its original pixels and the same pretrained weights/thresholds, under a separately declared 4-CPU, 12-GiB, 1,800-second budget. Actual execution and quality acceptance are recorded separately; this configuration alone does not prove a successful result.

The full-resolution run subsequently completed: `jobs/visium-fullres-stardist-v1`, output `outputs/visium_fullres_stardist_v1`, 8,999 native objects on 132,748,287 pixels; worker wall 555.41 s, sampled peak RSS 3,108,298,752 bytes, four enforced CPUs, exit 0. Original default thresholds remained unchanged. Whole-image overview and a fixed central original-pixel ROI `[5145,5378,6145,6378]` were inspected. Many tissue-associated nuclear structures are outlined without an obvious global offset, but numerous smaller visible structures remain unlabelled and a few background objects persist. `visual_review.json` records **partial**, with no accuracy estimate or formal recommendation. Native labels were not cleaned or retuned.

Diagnostic rendering supports `--roi LEFT TOP RIGHT BOTTOM`. The default overview samples labels only at displayed pixels (maximum side 1,600), avoiding a full-resolution dense mask/float RGB copy. ROI figures use the stated original-pixel bounds; display-only scaling never changes stored labels. Neither overview nor selected ROI is a quantitative accuracy test.

For offline reuse, `fetch-model --model 2D_versatile_he --output NEW_BUNDLE_DIRECTORY` downloads the fixed release ZIP and source record without importing TensorFlow. A segmentation config may set `prepared_model_bundle` to that directory; the requested model/release/URL and recorded byte size must agree. The asset is then staged into the supervised run before extraction. This permits downloading on a connected workstation and transferring the small immutable bundle to a server, without repeating slow server downloads or changing the inference budget. Source declarations and structural checks are not cryptographic content authentication; no file hashes are calculated.

`inspect-segmentation CONFIG` checks dependencies, explicit image coordinates, channel count, tiling and RAM/disk budget. `segment-image CONFIG` invokes the unchanged `bin2cell.stardist` image normalization, tiling and inference routine under the common supervised worker. This stage produces a sparse `labels.npz`, native asset manifest, configuration, QC and resources, not an expression matrix or an accuracy score.

For a single-series 2-D OME-TIFF with one plane per channel, fluorescence
configs may provide both `image_channel_index` (zero-based) and
`image_channel_name`. Preflight checks the requested name against OME metadata,
requires one page per channel and a directly memory-mappable source plane, and
accounts for a lossless single-channel TIFF staged inside the supervised output
directory. The selected plane keeps the original pixel values and XY geometry;
the staging manifest records the channel, physical pixel metadata, and identity
coordinate transform. Bin2cell's own OpenCV 8-bit conversion and native
percentile normalization remain unchanged. Unsupported OME layouts fail rather
than silently selecting a page or loading the full multi-channel image.

The existing 10x Visium DAPI mouse-brain source was reused from prior
benchmarking data; no biological source data were downloaded. The original
three-channel 24,240 × 24,240 OME-TIFF was staged under
`/data/linzishu/spatialmapkit/data/visium_dapi_mouse_brain_section_1/source`.
The `DAPI` plane at zero-based channel 0 was selected explicitly and losslessly
staged. `jobs/visium-dapi-mouse-brain-stardist-v2` completed with the fixed
`2D_versatile_fluo` release and native StarDist thresholds, 4-CPU affinity,
32-GiB declared memory budget, and 1,543.08 s wall time. The sparse output
contains 64,025 objects / 41,493,192 assigned pixels over 587,577,600 image
pixels; sampled peak process-tree RSS was 9,827,856,384 bytes and output size
was 1,196,670,680 bytes. Runtime versions were Bin2cell 0.3.5, StarDist 0.9.2,
TensorFlow CPU 2.18.0, and CSBDeep 0.8.2. The full overview and original-pixel
ROI `[10500,10500,11500,11500]` are retained as
`outputs/visium_dapi_mouse_brain_section_1_stardist_v2/segmentation_preview.png`
and `segmentation_preview_roi.png`. At this ROI, many DAPI-positive nuclei
have closely corresponding outlines, while crowded regions and large bright
clusters remain visually ambiguous. No independent nuclear boundary truth is
available, so this is exploratory visual evidence only, not an accuracy claim
or segmentation quality acceptance. Spot-overlap statistics are separately
documented in `SEGMENTATION_SPOT_AGGREGATION.md`.

The preview renderer uses memory-mapped TIFF sampling for large, uncompressed
grayscale/RGB TIFFs. Compressed TIFF fallback permits explicit inputs only when
estimated decode size is at most 512 MiB; Pillow's pixel guard is bypassed only
through header validation and crop decode, then restored. Larger fallback
decodes fail before pixel loading. The fallback may decode the full compressed
source before cropping. Previews sample only for display; stored labels are
never modified.

Pinned runtime: Bin2cell 0.3.5, StarDist 0.9.2, CSBDeep 0.8.2 and TensorFlow CPU 2.18.0. Supported models are `2D_versatile_he` (RGB H&E) and `2D_versatile_fluo` (single-channel 2-D fluorescence). Their fixed `stardist-models` v0.1 release ZIP URLs must match the pinned native registry. Assets are downloaded and expanded within the supervised run output, capped at 128 MiB compressed / 256 MiB expanded, checked for traversal and links, and loaded through the official custom-model constructor. No weights are redistributed in source, rewritten, or modified. Project verification does not calculate file hashes.

On the existing Space Ranger 4.0.1 Visium HD developer fixture, the default H&E threshold produced 107 objects. A separately recorded run used `prob_thresh=0.01`, following the [upstream Bin2cell demo](https://bin2cell.readthedocs.io/en/latest/notebooks/demo.html), and produced 1,830 objects / 1,037,775 labeled pixels in 666.21 s, with 6,068,142,080-byte sampled peak RSS and one enforced CPU. A source-to-boundary preview and ROI `[400,4100,1400,5100]` are saved under `data/visium_hd_tiny_mouse_brain_sr401_v1/stardist_labels_prob001_v1/`. The ROI shows many contours around visible nuclei but does not establish boundary accuracy. The hires image is about 1.003 µm/pixel; this does not reproduce the upstream demo's 0.5 µm/pixel scaled-H&E workflow, which needs explicit cropped-coordinate registration. The run remains exploratory and does not qualify the developer fixture for biological conclusions.

The coordinate-aware follow-up now runs native `scaled_he_image` at 0.5 µm/pixel and records the cropped coordinate key/transform in `data/visium_hd_tiny_mouse_brain_sr401_v1/scaled_he_mpp05_v1`. Preparation completed in 53.95 s supervisor wall with 1,239,978,984-byte sampled peak process-tree RSS, producing a 10,699 × 12,037 RGB image while retaining 330,035 bins. StarDist H&E job `visium-hd-scaled-he-stardist-prob001-v3` completed in 2,992.83 s worker time with 7,461 objects and 3,010,183,168-byte sampled peak RSS under one enforced CPU. A fixed ROI `[800,8200,2800,10200]` is saved at `data/visium_hd_tiny_mouse_brain_sr401_v1/scaled_he_mpp05_v3_roi2.png`; contours broadly align with visible nuclei, but the review is partial and cannot establish segmentation accuracy. A separate GEX expression-grid operation completed on the same bins, using pinned `b2c.destripe(..., adjust_counts=False)` and `b2c.grid_image(mpp=0.5, sigma=5)`: 13,400 × 13,400 TIFF, 276.05 s, 4,663,234,560-byte sampled RSS, raw count matrix unchanged. The first single-CPU fluorescence StarDist attempt was cancelled after 2/16 tiles because the measured throughput would exceed its 2-hour cap. That v2 job later completed with zero objects due to the all-zero destriped grid; its root cause and raw-count v3 follow-up are detailed below. The fixed model bundle was reused and no download was made. GEX v3 and mixed reconstruction v3 now run through completion on this fixture; independent biological boundary truth remains pending.

Coordinate units are explicitly image pixels. `pixel_size_um` is optional declared calibration, not an inferred fact. Model thresholds stay native unless explicitly supplied as valid [0,1] parameters; no truth tuning or output cleanup is performed. Background and object-area counts are reported; boundary accuracy remains undefined without independent masks. A zero-object segmentation remains a zero-object result and must not be fabricated into cells.

The real-image example uses the official Visium mouse-brain **hires** PNG. Its coordinate system differs from the original full-resolution image. Such a mask cannot be applied to full-resolution bin coordinates without a declared, verified scale/registration. The example is image-stage validation, not a Visium HD reconstruction dataset.

Whole-image header dimensions are used for preflight; native normalization still loads the image in memory even though inference is tiled. This version does not claim streaming support for terabyte images. Oversized images must fail resource preflight, rather than silently downsample. Direct inputs are single 2-D RGB/single-channel files; multi-channel input is limited to the explicit single-series OME-TIFF channel-selection path described above, not arbitrary multi-channel/3-D stacks.

`scripts/segmentation_environment.sh` installs into the project-owned Linux runtime with caches/temporary files redirected under `/data/linzishu/spatialmapkit`. This environment uses NumPy 1.26.4 and a single headless OpenCV 4.10 provider; it is separate from the NumPy 2 / SpatialData environment. Bin2cell is installed without dependency resolution after supplying its required APIs explicitly, avoiding its metadata-triggered competing GUI cv2 wheel. Full runtime versions are retained after import checks. Environment preparation and real native-image execution are separate milestones.

### Visium HD GEX sparse-fixture diagnosis (2026-11-13)

The first four-CPU GEX fluorescence run completed natively but yielded 0 objects over a 13,400 × 13,400 image. Inspection confirmed its v2 TIFF was all zero: the 330,035-row source matrix had only 27,954 nonzero bin sums (maximum 7). Reproducing Bin2cell 0.3.5's configured 0.99 row/column destriping exposed zero quantiles in 88/382 rows and 229/1,210 columns and 105,087 non-finite adjusted values; native grid min-max conversion therefore yielded zero everywhere. This is a data-density/preprocessing limitation of the developer-format fixture, not a StarDist accuracy finding. The failed image and zero-object mask remain preserved.

A separate raw-count grid completed at the same geometry with 3,263,849 nonzero pixels and no count-matrix changes. Its fixed-release StarDist job `visium-hd-gex-stardist-fluo-v3` completed with 5,564 objects / 1,703,896 pixels in 697.22 s (sampled peak RSS 5,670,670,336 bytes, four enforced CPUs). The 4,000 × 1,400 ROI preview (`data/visium_hd_tiny_mouse_brain_sr401_v1/stardist_gex_labels_v3/preview_tissue_roi.png`) shows a dense set of adjacent contours over the GEX signal region; visual evidence is partial only and does not qualify cell boundaries. Mixed reconstruction completed with 7,673 output cells, using 281,566 H&E-primary and 3,165 GEX-rescued bins, retaining exact assigned-bin raw counts across the original 32,285-feature axis. This sparse fixture cannot qualify biological segmentation quality or validate reconstructed cell boundaries.
