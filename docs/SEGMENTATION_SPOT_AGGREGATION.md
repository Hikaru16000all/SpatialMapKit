# Segmentation overlap per Visium spot

`spatialmapkit evaluate-visium-labels` summarizes an existing integer label
image over each nominal Space Ranger spot footprint. It accepts current
headered `tissue_positions.csv` and legacy six-column
`tissue_positions_list.csv`, requires full-resolution pixel coordinates, and
uses `spot_diameter_fullres` from the source scalefactors. Source spot rows and
segmentation labels are not changed.

For each spot, the report retains whether Space Ranger marks it in tissue, its
centroid label, distinct positive object IDs intersecting the nominal circle,
labelled pixels, labelled-pixel fraction, and the largest object's fraction.
The report also summarizes in-tissue coverage. Pixel centers are tested against
the nominal circular footprint; boundary clipping is reported in the in-image
circle pixel denominator.

The evaluator processes one bounded spot footprint at a time and indexes a
CSR sparse label map; it never constructs a dense labels-by-spots or full-image
mask. It retains the small source coordinate table and per-spot report in
memory, which are included conservatively in preflight. Report output must be a
new path. CPU time depends on spot diameter, spot count, and label sparsity;
use the detached supervisor for long runs.

This is a spatial-overlap diagnostic. It does not provide ground-truth cell
boundaries, segmentation accuracy, cell identity, mapping accuracy, or a
method ranking. Overlapping spot circles are evaluated independently, so an
object can contribute to multiple spots. Counts describe objects intersecting
the nominal spot footprint, not cells assigned to that spot. DAPI-specific
segmentation requires a matching DAPI image and a fluorescence model; an H&E
segmentation must not be described as DAPI validation.

## Existing Visium mouse-brain diagnostic

At source commit `110cee6`, this command reused the already staged
Space Ranger 1.1.0 mouse-brain coordinates and the existing full-resolution
H&E StarDist labels at `/data/linzishu/spatialmapkit/outputs/visium_fullres_stardist_v1`.
No image or biological data were transferred or downloaded. The 11,757 ×
11,291 label image was aligned to 4,992 source spots, including 2,702 marked
in-tissue. Among in-tissue spots, 1,996 nominal circles intersected at least
one positive label, 125 centroids landed on a positive label, 1,270 circles
intersected multiple distinct labels, and mean positive-label pixel fraction
was 0.0420. The preflight estimate was 92,583,712 bytes under a 512 MiB
declared cap. The per-spot output is retained at
`/data/linzishu/spatialmapkit/outputs/visium_fullres_spot_overlap_v1/summary.json`.

The low centroid coverage and modest mean labelled-pixel fraction are
descriptive only. The source is H&E rather than DAPI, has no independent
boundary truth, and its previous visual review was partial. These results do
not qualify segmentation quality or cell mapping and should not be used to
rank methods.

The OME-TIFF DAPI example is a separate source-aligned diagnostic. It reused
the same 4,992 Visium positions and scale factors with DAPI StarDist labels at
`/data/linzishu/spatialmapkit/outputs/visium_dapi_mouse_brain_section_1_stardist_v2/labels.npz`.
The MCP-registerable `segmentation_spot_evaluation` operation completed in
210.38 s under a 1-CPU affinity and a declared 512 MiB working-memory cap;
sampled peak tree RSS was 473,137,152 bytes. Its report is
`/data/linzishu/spatialmapkit/outputs/visium_dapi_spot_overlap_v1/summary.json`.
Of 2,903 in-tissue spots, 2,884 intersected at least one positive label, 613
centroids landed on a label, and 2,842 intersected multiple objects. Mean
labelled-pixel fraction was 0.2143. The preflight working-set estimate was
436,300,932 bytes. These measurements describe nominal 178.5987-pixel spot
circles against predicted labels; they do not measure whether boundaries are
correct. No independent nuclear masks are available.
