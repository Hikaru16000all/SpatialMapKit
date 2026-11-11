# Bin2cell bridge and disclosure

Upstream: https://github.com/Teichlab/bin2cell, `bin2cell==0.3.5`, MIT. No third-party source modified.

`inspect-reconstruction CONFIG` and `reconstruct CONFIG` currently cover the native **mask/label insertion, optional destriping/expansion and bin aggregation stages**. A trained image segmenter is a separate input-producing stage, still pending end-to-end qualification. The implemented bridge must not be advertised as completed image segmentation.

Only explicitly declared 2 µm Visium HD bins in original-image pixel coordinates are accepted. Config requires `schema_version`, `source`, new `output`, `dataset_id`, `source_platform: visium_hd`, `bin_size_um: 2`, positive `pixel_size_um` and `labels_source`. Supply exactly one `labels_column` in the H5AD or an integer sparse `labels_npz` image; optional `labels_image_mpp` records image scaling. Original finite nonnegative integer counts, unique bin IDs/grid coordinates, image coordinate alignment and calibration conflicts are checked.

Native `insert_labels` uses x/y → image row/column orientation and its own coordinate sampling unchanged. The wrapper fixes only the stored absolute mask-source path on Windows, where upstream prepends cwd to a drive path. No label, probability or count rectification occurs. Out-of-image and unassigned bins are counted; if every bin is outside, reconstruction fails. Labels with value zero are not cells.

Optional `destripe` defaults false; when true it invokes native correction and records adjusted count semantics, preserving exact original-bin sums in `layers['raw_bin_counts']`. `expand_distance_bins` defaults zero (no expansion); a positive integer invokes native `max_bin_distance` expansion, using declared `expansion_k` (default 4) and refusing fewer seeded bins than k. Native algorithm behavior is not replaced. The supervisor enforces worker CPU affinity where supported in addition to numerical thread variables, and records whether this succeeded.

If the input lacks classic Visium plotting metadata, only the required bin-diameter/pixel-size metadata is constructed from the user's declared physical calibration; it is not claimed independently measured. Existing contradictory calibration fails. Native `bin_to_cell` performs expression sums and coordinate means. An independent sparse membership calculation verifies its result.

Outputs: `spatial.h5ad`, complete `bin_membership.csv` (including background), `reconstruction_qc.json`, configuration/code identity, and supervisor resources. Reconstructed cells retain source unit and label provenance and explicitly do not claim ground-truth boundaries. Mapping can consume `spatial.h5ad` using the same cell-unique contract.

`example-reconstruction NEW_DIRECTORY` produces a constructed grid/mask with no biological data. Native label insertion/aggregation tests verify row/column orientation, raw-count sums, unassigned bins and centroid means. These are mechanics tests; real Visium HD reconstruction and image-segmentation accuracy remain separate acceptance requirements.
