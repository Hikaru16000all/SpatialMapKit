import argparse
import json
from pathlib import Path
import sys

from . import __version__
from .errors import ContractError, ResourceLimit
from .operations import OPERATIONS


def main(argv=None):
    parser = argparse.ArgumentParser(prog="spatialmapkit")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("methods", help="list actual implementation status")
    commands.add_parser("tasks", help="list supported mapping task contracts and evaluation evidence")
    commands.add_parser("datasets", help="list existing qualified and limited data assets")
    commands.add_parser("platforms", help="list audited platform versions, input layers and qualification limits")
    audit_dataset = commands.add_parser("audit-dataset-paths", help="check declared dataset paths without scanning or reading data")
    audit_dataset.add_argument("dataset_id")
    audit_dataset.add_argument("--data-root", type=Path, required=True)
    audit_dataset.add_argument("--project-root", type=Path,
                               help="project source root for registered examples/ and skills/ files")
    audit_dataset.add_argument("--allow-external", action="store_true",
                               help="check registered read-only external paths under the fixed external-root allowlist")
    reference = commands.add_parser("import-10x-reference", help="import complete source Gene Expression axis from 10x HDF5")
    reference.add_argument("source", type=Path)
    reference.add_argument("--output", type=Path, required=True)
    reference.add_argument("--memory-gib", type=float, default=4)
    multiome_reference = commands.add_parser("prepare-10x-multiome-reference",
        help="split 10x Gene Expression and Peaks into exact paired reference H5ADs")
    multiome_reference.add_argument("source", type=Path)
    multiome_reference.add_argument("--output", type=Path, required=True)
    multiome_reference.add_argument("--memory-gib", type=float, default=16)
    multiome_reference.add_argument("--disk-gib", type=float, default=1,
        help="free-disk reserve kept after the projected outputs")
    multiome_reference.add_argument("--max-output-gib", type=float, default=8)
    reference.add_argument("--cells-csv", type=Path, help="optional Xenium cells.csv[.gz] to retain cell metadata and centroids")
    region = commands.add_parser("select-region", help="select all cells inside an explicit source-coordinate rectangle")
    region.add_argument("source", type=Path)
    region.add_argument("--output", type=Path, required=True)
    region.add_argument("--bounds", type=float, nargs=4, required=True, metavar=("XMIN", "YMIN", "XMAX", "YMAX"))
    region.add_argument("--coordinate-system", required=True)
    region.add_argument("--reason", required=True)
    example = commands.add_parser("example", help="create tiny synthetic paired-modality example")
    example.add_argument("directory", type=Path)
    spot_example = commands.add_parser("example-spot", help="create tiny synthetic spot-capacity example")
    spot_example.add_argument("directory", type=Path)
    reconstruction_example = commands.add_parser("example-reconstruction", help="construct tiny Bin2cell mask/grid example")
    reconstruction_example.add_argument("directory", type=Path)
    mcp = commands.add_parser("serve-mcp", help="stdio MCP tools confined to an explicit data root")
    mcp.add_argument("--root", type=Path, required=True)
    scale = commands.add_parser("benchmark-decoder", help="synthetic sparse decoder/IO scale acceptance, not biological accuracy")
    scale.add_argument("directory", type=Path)
    scale.add_argument("--spatial", type=int, default=10000)
    scale.add_argument("--reference", type=int, default=100000)
    scale.add_argument("--candidates", type=int, default=32)
    scale.add_argument("--features", type=int, default=50)
    native_scale = commands.add_parser("prepare-native-scale-benchmark",
        help="prepare a truth-free native Pearson/Cosine scale campaign and separate synthetic evaluator")
    native_scale.add_argument("directory", type=Path, help="new input/data directory")
    native_scale.add_argument("--output-directory", type=Path, required=True,
        help="new result directory under an existing outputs parent")
    native_scale.add_argument("--spatial", type=int, default=10000)
    native_scale.add_argument("--reference", type=int, default=100000)
    native_scale.add_argument("--features", type=int, default=50)
    native_scale.add_argument("--seed", type=int, default=20261112)
    native_scale.add_argument("--methods", nargs="+", choices=["pearson", "cosine"],
        default=["pearson", "cosine"])
    native_scale.add_argument("--memory-gib", type=float, default=64)
    native_scale.add_argument("--disk-gib", type=float, default=20)
    native_scale.add_argument("--threads", type=int, default=1)
    native_scale.add_argument("--timeout-seconds", type=int, default=3600)
    native_scale.add_argument("--max-output-gib", type=float, default=12)
    for name in ("benchmark-run", "benchmark-evaluate"):
        command = commands.add_parser(name)
        command.add_argument("manifest", type=Path)
        command.add_argument("--output", type=Path, required=True)
    split = commands.add_parser("split-groups", help="freeze independent group-level train/validation/test split")
    split.add_argument("units", type=Path)
    split.add_argument("--group-kind", choices=["donor", "animal", "section"], required=True)
    split.add_argument("--seed", type=int, default=0)
    split.add_argument("--output", type=Path, required=True)
    split_data = commands.add_parser("prepare-split-data", help="materialize one frozen biological split from H5AD")
    split_data.add_argument("source", type=Path)
    split_data.add_argument("--split-manifest", type=Path, required=True)
    split_data.add_argument("--unit-column", required=True, help="obs column containing the frozen split unit ID")
    split_data.add_argument("--partition", choices=["train", "validation", "test"], required=True)
    split_data.add_argument("--unit-id", help="optionally materialize only one unit from the selected partition")
    split_data.add_argument("--include-obs-column", action="append", default=[],
        help="retain an explicitly selected non-truth obs covariate; repeat as needed")
    split_data.add_argument("--memory-mib", type=int, default=4096)
    split_data.add_argument("--output", type=Path, required=True)
    paired_holdout = commands.add_parser("prepare-paired-assay-holdout",
        help="prepare a truth-separated cell holdout from an existing 10x RNA/protein matrix")
    paired_holdout.add_argument("source", type=Path)
    paired_holdout.add_argument("output", type=Path)
    paired_holdout.add_argument("--test-fraction", type=float, default=0.1)
    paired_holdout.add_argument("--seed", type=int, default=20261113)
    paired_holdout.add_argument("--memory-gib", type=float, default=4)
    paired_holdout.add_argument("--dataset-id", required=True,
        help="stable source identifier; required for every paired assay holdout")
    paired_holdout.add_argument("--cells-csv", type=Path,
        help="optional Xenium cells.csv[.gz]; validates the complete barcode order and attaches query centroids")
    paired_holdout.add_argument("--mapping-memory-gib", type=float, default=8)
    paired_holdout.add_argument("--mapping-disk-gib", type=float, default=4)
    paired_holdout.add_argument("--mapping-timeout-seconds", type=int, default=2400)
    paired_holdout.add_argument("--mapping-max-output-gib", type=float, default=4)
    paired_reference = commands.add_parser("prepare-paired-reference", help="prepare complete paired 10x RNA/protein reference and audit values")
    paired_reference.add_argument("source", type=Path)
    paired_reference.add_argument("output", type=Path)
    paired_reference.add_argument("--memory-gib", type=float, default=2)
    paired_audit = commands.add_parser("audit-paired-reference", help="independently compare a paired 10x RNA/protein reference to HDF5 or MEX source")
    paired_audit.add_argument("source", type=Path)
    paired_audit.add_argument("output", type=Path)
    paired_audit.add_argument("report", type=Path)
    paired_audit.add_argument("--memory-mib", type=int, default=512)
    for command_name in ("inspect-paired-cohort", "prepare-paired-cohort"):
        cohort = commands.add_parser(command_name,
            help="inspect or prepare a sample-namespaced paired RNA/protein cohort from explicit Matrix Market sources")
        cohort.add_argument("config", type=Path)
    for command_name in ("inspect-paired-cohort-audit", "audit-paired-cohort"):
        cohort_audit = commands.add_parser(command_name,
            help="inspect or independently audit a paired cohort against its ordered original sources")
        cohort_audit.add_argument("config", type=Path)
    for name in ("inspect-feature-link", "prepare-feature-link"):
        feature_link = commands.add_parser(name,
            help="inspect or prepare an explicit source-feature link config under resource supervision")
        feature_link.add_argument("config", type=Path)
    for name in ("inspect-spatial-atac-truth", "prepare-spatial-atac-truth"):
        truth_prepare = commands.add_parser(name,
            help="inspect or prepare evaluator-only spatial ATAC truth from fragments and a fixed peak registry")
        truth_prepare.add_argument("config", type=Path)
    submit = commands.add_parser("submit", help="submit a detached bounded job")
    submit.add_argument("config", type=Path)
    submit.add_argument("--job-directory", type=Path, required=True)
    submit.add_argument("--operation", choices=OPERATIONS, default="mapping")
    for name in ("inspect-operation", "run-operation"):
        command = commands.add_parser(name, help="inspect or run any registered bounded operation")
        command.add_argument("config", type=Path)
        command.add_argument("--operation", choices=OPERATIONS, required=True)
    for name in ("job-status", "job-cancel"):
        command = commands.add_parser(name)
        command.add_argument("job_directory", type=Path)
    for name in ("inspect-platform", "import-platform"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
    for name in ("inspect-reconstruction", "reconstruct"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
    for name in ("inspect-segmentation", "segment-image"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
    for name in ("inspect-scaled-he", "prepare-scaled-he"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
    for name in ("inspect-gex-grid", "prepare-gex-grid"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
    fetch_model = commands.add_parser("fetch-model", help="prepare a fixed native release model for offline use")
    fetch_model.add_argument("--model", choices=["2D_versatile_he", "2D_versatile_fluo"], required=True)
    fetch_model.add_argument("--output", type=Path, required=True)
    preview = commands.add_parser("preview-segmentation", help="render a source/boundary diagnostic without altering masks")
    preview.add_argument("--image", type=Path, required=True)
    preview.add_argument("--labels", type=Path, required=True)
    preview.add_argument("--output", type=Path, required=True)
    preview.add_argument("--roi", nargs=4, type=int, metavar=("LEFT", "TOP", "RIGHT", "BOTTOM"))
    spot_labels = commands.add_parser("evaluate-visium-labels", help="summarize segmentation overlap per Space Ranger spot; not accuracy")
    spot_labels.add_argument("--labels", type=Path, required=True)
    spot_labels.add_argument("--positions", type=Path, required=True)
    spot_labels.add_argument("--scalefactors", type=Path, required=True)
    spot_labels.add_argument("--block-spots", type=int, default=128)
    spot_labels.add_argument("--memory-mib", type=int, default=512)
    spot_labels.add_argument("--output", type=Path, required=True)
    estimate_capacity = commands.add_parser("estimate-visium-capacity", aliases=["estimate-capacity"],
        help="estimate mapping-ready spot capacities from segmentation or spatial RNA")
    capacity_input = estimate_capacity.add_mutually_exclusive_group(required=True)
    capacity_input.add_argument("--labels", type=Path, help="sparse label image (.npz)")
    capacity_input.add_argument("--centroids", type=Path, help="segmented-object CSV or CSV.GZ with x and y columns")
    capacity_input.add_argument("--rna", type=Path, help="spatial RNA H5AD with raw integer counts (CytoSPACE estimate)")
    estimate_capacity.add_argument("--positions", type=Path,
        help="Space Ranger tissue positions CSV (required for image-based estimates)")
    estimate_capacity.add_argument("--scalefactors", type=Path,
        help="Space Ranger scale factors JSON (required for image-based estimates)")
    estimate_capacity.add_argument("--dataset-id", required=True)
    estimate_capacity.add_argument("--slice-id", required=True)
    estimate_capacity.add_argument("--split-id", required=True)
    estimate_capacity.add_argument("--memory-mib", type=int, default=512)
    estimate_capacity.add_argument("--mean-cell-numbers", type=float, default=5.0,
        help="CytoSPACE RNA estimate anchor; Visium default is 5 cells per spot")
    estimate_capacity.add_argument("--layer", help="AnnData layer for RNA counts; default: X")
    estimate_capacity.add_argument("--block-rows", type=int, default=128)
    estimate_capacity.add_argument("--segmentation-manifest", type=Path,
        help="optional segmentation run manifest or result.json to embed in the capacity sidecar")
    estimate_capacity.add_argument("--output", type=Path, required=True)
    stage = commands.add_parser("stage-visium", help="safely stage spatial archive without copying original counts")
    stage.add_argument("--counts", type=Path, required=True)
    stage.add_argument("--spatial-archive", type=Path, required=True)
    stage.add_argument("--output", type=Path, required=True)
    stage.add_argument("--dataset-id", required=True)
    stage.add_argument("--export-version", required=True)
    xenium_stage = commands.add_parser("stage-xenium", help="stage full native cell counts and boundaries, omitting images/molecules")
    xenium_stage.add_argument("--archive", type=Path, required=True)
    xenium_stage.add_argument("--output", type=Path, required=True)
    xenium_stage.add_argument("--dataset-id", required=True)
    xenium_audit = commands.add_parser("audit-xenium-import", help="compare every original panel count, cell ID and centroid")
    xenium_audit.add_argument("--source", type=Path, required=True)
    xenium_audit.add_argument("--imported", type=Path, required=True)
    xenium_audit.add_argument("--spatialdata", type=Path)
    xenium_audit.add_argument("--genes-only", action="store_true", help="require and audit the complete Gene Expression axis while allowing controls to be excluded")
    xenium_audit.add_argument("--memory-gib", type=float, default=2)
    xenium_audit.add_argument("--output", type=Path, required=True)
    audit = commands.add_parser("audit-10x-import", help="compare canonical values and IDs against original 10x HDF5")
    audit.add_argument("--counts", type=Path, required=True)
    audit.add_argument("--imported", type=Path, required=True)
    audit.add_argument("--positions", type=Path)
    audit.add_argument("--output", type=Path, required=True)
    h5ad_audit = commands.add_parser("audit-h5ad-import", help="compare a generic H5AD import to its source values, IDs and coordinates")
    h5ad_audit.add_argument("--source", type=Path, required=True)
    h5ad_audit.add_argument("--imported", type=Path, required=True)
    h5ad_audit.add_argument("--output", type=Path, required=True)
    h5ad_audit.add_argument("--memory-mib", type=int, default=512)
    h5ad_audit.add_argument("--block-rows", type=int, default=256)
    h5ad_audit.add_argument("--coordinate-file", type=Path)
    h5ad_audit.add_argument("--coordinate-id-column")
    h5ad_audit.add_argument("--coordinate-columns", nargs="+")
    cosmx_audit = commands.add_parser("audit-cosmx-csv", help="compare cell-table-only CosMx import to raw expression and metadata CSVs")
    cosmx_audit.add_argument("config", type=Path)
    cosmx_audit.add_argument("--imported", type=Path, required=True)
    cosmx_audit.add_argument("--output", type=Path, required=True)
    cosmx_audit.add_argument("--memory-mib", type=int, default=8192)
    merfish_stage = commands.add_parser("stage-merfish-csv", help="stage a full MERFISH cell-by-gene CSV without label columns")
    merfish_stage.add_argument("--counts", type=Path, required=True)
    merfish_stage.add_argument("--genes", type=Path, required=True)
    merfish_stage.add_argument("--dataset-id", required=True)
    merfish_stage.add_argument("--export-version", required=True, help="use an explicit source description when software version is unknown")
    merfish_stage.add_argument("--output", type=Path, required=True)
    merfish_stage.add_argument("--memory-mib", type=int, default=512)
    merfish_audit = commands.add_parser("audit-merfish-csv", help="compare every imported MERFISH count, ID and centroid to source CSVs")
    merfish_audit.add_argument("--counts", type=Path, required=True)
    merfish_audit.add_argument("--genes", type=Path, required=True)
    merfish_audit.add_argument("--imported", type=Path, required=True)
    merfish_audit.add_argument("--output", type=Path, required=True)
    merfish_audit.add_argument("--memory-mib", type=int, default=512)
    merfish_audit.add_argument("--block-rows", type=int, default=256)
    merscope_audit = commands.add_parser("audit-merscope-cell-tables", help="compare native MERSCOPE cell tables to the imported data")
    merscope_audit.add_argument("--source", type=Path, required=True)
    merscope_audit.add_argument("--imported", type=Path, required=True)
    merscope_audit.add_argument("--output", type=Path, required=True)
    merscope_audit.add_argument("--memory-mib", type=int, default=512)
    merscope_audit.add_argument("--block-rows", type=int, default=2048)
    hd_region_audit = commands.add_parser("audit-visium-hd-region", help="compare every imported regional count and coordinate to source")
    hd_region_audit.add_argument("--source", type=Path, required=True)
    hd_region_audit.add_argument("--imported", type=Path, required=True)
    hd_region_audit.add_argument("--output", type=Path, required=True)
    labelme = commands.add_parser("rasterize-labelme", help="convert explicit LabelMe polygons into independent instance-evaluation inputs")
    labelme.add_argument("--image", type=Path, required=True)
    labelme.add_argument("--annotation", type=Path, required=True)
    labelme.add_argument("--label", required=True)
    labelme.add_argument("--output", type=Path, required=True)
    labelme.add_argument("--memory-mib", type=int, default=512)
    segmented_merfish = commands.add_parser("import-segmented-merfish", help="import source cell-by-gene counts with linked Cellpose multi-z polygons")
    segmented_merfish.add_argument("--source", type=Path, required=True)
    segmented_merfish.add_argument("--dataset-id", required=True)
    segmented_merfish.add_argument("--output", type=Path, required=True)
    segmented_merfish.add_argument("--memory-mib", type=int, default=4096)
    segmented_merfish_audit = commands.add_parser("audit-segmented-merfish", help="audit counts, centroids and linked source polygons")
    segmented_merfish_audit.add_argument("--source", type=Path, required=True)
    segmented_merfish_audit.add_argument("--imported", type=Path, required=True)
    segmented_merfish_audit.add_argument("--boundaries", type=Path, required=True)
    segmented_merfish_audit.add_argument("--output", type=Path, required=True)
    segmented_merfish_audit.add_argument("--memory-mib", type=int, default=4096)
    transfer_audit = commands.add_parser("audit-mapping-transfer", help="compare every selected reference row to original values by stable IDs")
    transfer_audit.add_argument("--reference", type=Path, required=True)
    transfer_audit.add_argument("--selected", type=Path, required=True)
    transfer_audit.add_argument("--output", type=Path, required=True)
    transfer_audit.add_argument("--block-features", type=int, default=128)
    transfer_audit.add_argument("--memory-mib", type=int, default=512)
    for name in ("inspect", "run"):
        command = commands.add_parser(name)
        command.add_argument("config", type=Path)
    evaluate = commands.add_parser("evaluate", help="separate identity-truth evaluation")
    evaluate.add_argument("mapping", type=Path)
    evaluate.add_argument("--identity-truth", type=Path, required=True)
    evaluate.add_argument("--output", type=Path, required=True)
    modality = commands.add_parser("evaluate-modality", help="separate ID-aligned measured feature recovery")
    modality.add_argument("--predicted", type=Path, required=True)
    modality.add_argument("--observed", type=Path, required=True)
    modality.add_argument("--evidence", choices=["paired_measured_modality", "heldout_features", "generated_auxiliary"], required=True)
    modality.add_argument("--block-features", type=int, default=64)
    modality.add_argument("--memory-mib", type=int, default=512)
    modality.add_argument("--coverage-policy", choices=["exact", "observed_subset"], default="exact")
    modality.add_argument("--output", type=Path, required=True)
    compare_modality = commands.add_parser("compare-modality-reports", help="compare existing reports on their shared measured axes")
    compare_modality.add_argument("--report", nargs=2, action="append", metavar=("NAME", "PATH"), required=True)
    compare_modality.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare-10x-multiome-reference":
            from .paired_10x import prepare_10x_multiome_reference
            result = prepare_10x_multiome_reference(args.source, args.output,
                memory_gib=args.memory_gib, disk_gib=args.disk_gib,
                max_output_gib=args.max_output_gib)
        elif args.command == "import-10x-reference":
            from .data import import_10x_reference
            result = import_10x_reference(args.source, args.output, memory_gib=args.memory_gib,
                                          cells_csv=args.cells_csv)
        elif args.command == "select-region":
            from .region import select_rectangle
            result = select_rectangle(args.source, args.output, bounds=args.bounds,
                                      coordinate_system=args.coordinate_system, reason=args.reason)
        elif args.command == "serve-mcp":
            from .mcp_server import serve
            serve(args.root)
            return 0
        elif args.command == "preview-segmentation":
            from .previews import segmentation_preview
            result = segmentation_preview(args.image, args.labels, args.output, roi=args.roi)
        elif args.command == "evaluate-visium-labels":
            from .segmentation_spots import evaluate_visium_spot_labels
            result = evaluate_visium_spot_labels(args.labels, args.positions, args.scalefactors, args.output,
                block_spots=args.block_spots, memory_mib=args.memory_mib)
        elif args.command in {"estimate-visium-capacity", "estimate-capacity"}:
            if args.rna is not None:
                if args.positions is not None or args.scalefactors is not None or args.segmentation_manifest is not None:
                    parser.error("--positions, --scalefactors and --segmentation-manifest apply only to image estimates")
                from .rna_capacity import estimate_cytospace_rna_capacity
                result = estimate_cytospace_rna_capacity(
                    args.rna, args.output, dataset_id=args.dataset_id, slice_id=args.slice_id,
                    split_id=args.split_id, mean_cell_numbers=args.mean_cell_numbers,
                    layer=args.layer, memory_mib=args.memory_mib, block_rows=args.block_rows)
            else:
                if args.positions is None or args.scalefactors is None:
                    parser.error("image-based capacity estimation requires --positions and --scalefactors")
                if args.layer is not None or args.mean_cell_numbers != 5.0:
                    parser.error("--layer and --mean-cell-numbers apply only to RNA estimates")
                from .segmentation_spots import estimate_visium_spot_capacity
                result = estimate_visium_spot_capacity(args.labels, args.positions, args.scalefactors, args.output,
                    dataset_id=args.dataset_id, slice_id=args.slice_id, split_id=args.split_id,
                    memory_mib=args.memory_mib, centroids_path=args.centroids,
                    segmentation_manifest_path=args.segmentation_manifest)
        elif args.command == "fetch-model":
            from .segmentation import fetch_model_bundle
            result = fetch_model_bundle(args.model, args.output)
        elif args.command in {"inspect-segmentation", "segment-image"}:
            from .segmentation import load_segmentation_config, inspect_segmentation
            config = load_segmentation_config(args.config)
            inspection = inspect_segmentation(config)
            if args.command == "inspect-segmentation":
                result = inspection
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config, worker_module="spatialmapkit.segmentation_worker", inspection=inspection)
        elif args.command in {"inspect-scaled-he", "prepare-scaled-he"}:
            from .morphology import load_scaled_he_config, inspect_scaled_he
            config = load_scaled_he_config(args.config)
            inspection = inspect_scaled_he(config)
            if args.command == "inspect-scaled-he":
                result = inspection
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config, worker_module="spatialmapkit.morphology_worker", inspection=inspection)
        elif args.command in {"inspect-gex-grid", "prepare-gex-grid"}:
            from .gex_grid import load_gex_grid_config, inspect_gex_grid
            config = load_gex_grid_config(args.config)
            inspection = inspect_gex_grid(config)
            if args.command == "inspect-gex-grid":
                result = inspection
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config, worker_module="spatialmapkit.gex_grid_worker", inspection=inspection)
        elif args.command in {"inspect-reconstruction", "reconstruct"}:
            from .reconstruction import load_reconstruction_config, inspect_reconstruction
            config = load_reconstruction_config(args.config)
            inspection = inspect_reconstruction(config)
            if args.command == "inspect-reconstruction":
                result = inspection
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config, worker_module="spatialmapkit.reconstruction_worker", inspection=inspection)
        elif args.command == "audit-10x-import":
            from .source_audit import audit_10x_import
            from .workflow import write_json
            result = audit_10x_import(args.counts, args.imported, positions_path=args.positions)
            write_json(args.output, result)
        elif args.command == "audit-xenium-import":
            from .source_audit import audit_xenium_gene_panel, audit_xenium_import
            from .workflow import write_json
            if args.spatialdata and args.genes_only:
                raise ContractError("--spatialdata geometry audit is unavailable for the cells.csv-only export route")
            result = (audit_xenium_gene_panel(args.source, args.imported, memory_gib=args.memory_gib)
                      if args.genes_only else audit_xenium_import(args.source, args.imported,
                          memory_gib=args.memory_gib, spatialdata_path=args.spatialdata))
            write_json(args.output, result)
        elif args.command == "audit-h5ad-import":
            from .source_audit import audit_h5ad_import
            from .workflow import write_json
            result = audit_h5ad_import(args.source, args.imported,
                memory_mib=args.memory_mib, block_rows=args.block_rows,
                coordinate_file=args.coordinate_file, coordinate_id_column=args.coordinate_id_column,
                coordinate_columns=args.coordinate_columns)
            write_json(args.output, result)
        elif args.command == "audit-cosmx-csv":
            from .cosmx_csv import audit_cosmx_csv
            from .platforms import load_import_config
            from .workflow import write_json
            config = load_import_config(args.config)
            if config["platform"] != "cosmx" or not config.get("reader_options", {}).get("cell_table_only", False):
                raise ContractError("audit-cosmx-csv requires a CosMx cell_table_only import configuration")
            result = audit_cosmx_csv(config, args.imported, memory_mib=args.memory_mib)
            write_json(args.output, result)
        elif args.command == "stage-merfish-csv":
            from .merfish_csv import stage_merfish_csv
            result = stage_merfish_csv(args.counts, args.genes, args.output,
                dataset_id=args.dataset_id, export_version=args.export_version, memory_mib=args.memory_mib)
        elif args.command == "audit-merfish-csv":
            from .merfish_csv import audit_merfish_csv
            from .workflow import write_json
            result = audit_merfish_csv(args.counts, args.genes, args.imported,
                memory_mib=args.memory_mib, block_rows=args.block_rows)
        elif args.command == "audit-merscope-cell-tables":
            from .merscope_audit import audit_merscope_cell_tables
            from .workflow import write_json
            result = audit_merscope_cell_tables(args.source, args.imported,
                memory_mib=args.memory_mib, block_rows=args.block_rows)
            write_json(args.output, result)
        elif args.command == "audit-visium-hd-region":
            from .visium_hd_region_audit import audit_region
            result = audit_region(args.source, args.imported, args.output)
        elif args.command == "rasterize-labelme":
            from .labelme_annotations import rasterize_labelme
            result = rasterize_labelme(args.image, args.annotation, args.output, label=args.label, memory_mib=args.memory_mib)
        elif args.command == "import-segmented-merfish":
            from .merfish_segmentation import import_segmented_merfish
            result = import_segmented_merfish(args.source, args.output,
                dataset_id=args.dataset_id, memory_mib=args.memory_mib)
        elif args.command == "audit-segmented-merfish":
            from .merfish_segmentation import audit_segmented_merfish
            from .workflow import write_json
            result = audit_segmented_merfish(args.source, args.imported, args.boundaries,
                memory_mib=args.memory_mib)
            write_json(args.output, result)
        elif args.command == "audit-mapping-transfer":
            from .source_audit import audit_mapping_transfer
            from .workflow import write_json
            result = audit_mapping_transfer(args.reference, args.selected,
                block_features=args.block_features, memory_mib=args.memory_mib)
            write_json(args.output, result)
        elif args.command == "stage-xenium":
            from .datasets import stage_xenium_assets
            result = stage_xenium_assets(args.archive, args.output, dataset_id=args.dataset_id)
        elif args.command == "stage-visium":
            from .datasets import stage_visium_assets
            result = stage_visium_assets(args.counts, args.spatial_archive, args.output,
                                         dataset_id=args.dataset_id, export_version=args.export_version)
        elif args.command in {"inspect-platform", "import-platform"}:
            from .platforms import load_import_config, inspect_import
            config = load_import_config(args.config)
            inspection = inspect_import(config)
            if args.command == "inspect-platform":
                result = inspection
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config, worker_module="spatialmapkit.platform_worker", inspection=inspection)
        elif args.command in {"submit", "job-status", "job-cancel"}:
            from .jobs import submit_job, job_status, cancel_job
            if args.command == "submit":
                result = submit_job(args.config, args.job_directory, operation=args.operation)
            else:
                result = (job_status if args.command == "job-status" else cancel_job)(args.job_directory)
        elif args.command == "split-groups":
            from .benchmark import frozen_group_split
            from .workflow import write_json
            result = frozen_group_split(json.loads(args.units.read_text(encoding="utf-8")), group_kind=args.group_kind, seed=args.seed)
            write_json(args.output, result)
        elif args.command == "prepare-split-data":
            from .benchmark import prepare_split_dataset
            result = prepare_split_dataset(args.source, args.split_manifest, args.output,
                unit_column=args.unit_column, partition=args.partition, memory_mib=args.memory_mib,
                unit_id=args.unit_id, include_obs_columns=args.include_obs_column)
        elif args.command == "prepare-paired-assay-holdout":
            from .paired_10x import prepare_assay_holdout
            result = prepare_assay_holdout(args.source, args.output,
                test_fraction=args.test_fraction, seed=args.seed, memory_gib=args.memory_gib,
                dataset_id=args.dataset_id, cells_csv=args.cells_csv,
                mapping_budget={"memory_gib": args.mapping_memory_gib,
                    "disk_gib": args.mapping_disk_gib, "timeout_seconds": args.mapping_timeout_seconds,
                    "max_output_gib": args.mapping_max_output_gib})
        elif args.command == "prepare-paired-reference":
            from .paired_10x import prepare_paired_reference
            result = prepare_paired_reference(args.source, args.output, memory_gib=args.memory_gib)
        elif args.command == "audit-paired-reference":
            from .paired_reference_audit import audit_paired_reference
            result = audit_paired_reference(args.source, args.output, args.report, memory_mib=args.memory_mib)
        elif args.command in {"inspect-paired-cohort", "prepare-paired-cohort"}:
            from .paired_cohort_operation import load_cohort_config, inspect_cohort_config
            from .runner import run_bounded
            config = load_cohort_config(args.config)
            inspection = inspect_cohort_config(config)
            result = (inspection if args.command == "inspect-paired-cohort" else
                run_bounded(args.config, config, worker_module="spatialmapkit.paired_cohort_worker",
                            inspection=inspection))
        elif args.command in {"inspect-paired-cohort-audit", "audit-paired-cohort"}:
            from .paired_cohort_operation import load_cohort_audit_config, inspect_cohort_audit
            from .runner import run_bounded
            config = load_cohort_audit_config(args.config)
            inspection = inspect_cohort_audit(config)
            result = (inspection if args.command == "inspect-paired-cohort-audit" else
                run_bounded(args.config, config, worker_module="spatialmapkit.paired_cohort_audit_worker",
                            inspection=inspection))
        elif args.command in {"inspect-feature-link", "prepare-feature-link"}:
            from .feature_link import load_feature_link_config, inspect_feature_link
            from .runner import run_bounded
            config = load_feature_link_config(args.config)
            inspection = inspect_feature_link(config)
            result = (inspection if args.command == "inspect-feature-link" else
                run_bounded(args.config, config, worker_module="spatialmapkit.feature_link_worker", inspection=inspection))
        elif args.command in {"inspect-spatial-atac-truth", "prepare-spatial-atac-truth"}:
            from .spatial_atac_truth import load_spatial_atac_truth_config, inspect_spatial_atac_truth
            config = load_spatial_atac_truth_config(args.config)
            inspection = inspect_spatial_atac_truth(config)
            if args.command == "inspect-spatial-atac-truth":
                result = inspection
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config,
                    worker_module="spatialmapkit.spatial_atac_truth_worker", inspection=inspection)
        elif args.command in {"inspect-feature-link", "prepare-feature-link"}:
            from .feature_link import load_feature_link_config, inspect_feature_link
            from .runner import run_bounded
            config = load_feature_link_config(args.config)
            inspection = inspect_feature_link(config)
            result = (inspection if args.command == "inspect-feature-link" else
                run_bounded(args.config, config, worker_module="spatialmapkit.feature_link_worker", inspection=inspection))
        elif args.command in {"benchmark-run", "benchmark-evaluate"}:
            from .benchmark import run_campaign, evaluate_campaign
            result = (run_campaign if args.command == "benchmark-run" else evaluate_campaign)(args.manifest, args.output)
        elif args.command == "benchmark-decoder":
            from .scale_acceptance import run_scale_case
            result = run_scale_case(args.directory, n_spatial=args.spatial, n_reference=args.reference,
                                    candidates=args.candidates, features=args.features)
        elif args.command == "prepare-native-scale-benchmark":
            from .scale_acceptance import prepare_native_method_scale_case
            result = prepare_native_method_scale_case(args.directory, args.output_directory,
                n_spatial=args.spatial, n_reference=args.reference, features=args.features,
                seed=args.seed, methods=args.methods, memory_gib=args.memory_gib,
                disk_gib=args.disk_gib, threads=args.threads, timeout_seconds=args.timeout_seconds,
                max_output_gib=args.max_output_gib)
        elif args.command == "methods":
            from .registry import method_catalog
            result = method_catalog()
        elif args.command == "tasks":
            from .registry import task_catalog
            result = task_catalog()
        elif args.command == "datasets":
            from .registry import dataset_catalog
            result = dataset_catalog()
        elif args.command == "platforms":
            from .registry import platform_catalog
            result = platform_catalog()
        elif args.command == "audit-dataset-paths":
            from .registry import audit_dataset_paths
            result = audit_dataset_paths(args.dataset_id, args.data_root,
                                        project_root=args.project_root,
                                        allow_external=args.allow_external)
        elif args.command == "evaluate-modality":
            from .modality_evaluation import evaluate_modality
            from .workflow import write_json
            result = evaluate_modality(args.predicted, args.observed, evidence=args.evidence,
                block_features=args.block_features, memory_mib=args.memory_mib,
                coverage_policy=args.coverage_policy)
            write_json(args.output, result)
        elif args.command == "compare-modality-reports":
            from .modality_comparison import compare_modality_reports
            if len({name for name, _ in args.report}) != len(args.report):
                raise ContractError("comparison report names must be unique")
            result = compare_modality_reports(dict(args.report), args.output)
        elif args.command == "example-reconstruction":
            from .examples import create_reconstruction_example
            result = create_reconstruction_example(args.directory)
        elif args.command == "example":
            from .examples import create_example
            result = create_example(args.directory)
        elif args.command == "example-spot":
            from .examples import create_spot_example
            result = create_spot_example(args.directory)
        elif args.command in {"inspect-operation", "run-operation"}:
            from .api import inspect_operation, run_operation
            result = (inspect_operation(args.config, operation=args.operation)
                      if args.command == "inspect-operation" else
                      run_operation(args.config, operation=args.operation))
        elif args.command in {"inspect", "run"}:
            from .workflow import inspect_run, load_config
            config = load_config(args.config)
            if args.command == "inspect":
                result = inspect_run(config)
            else:
                from .runner import run_bounded
                result = run_bounded(args.config, config)
        else:
            from .evaluation import identity_metrics
            from .matching import MappingResult
            from .workflow import write_json
            payload = json.loads(args.mapping.read_text(encoding="utf-8"))
            pairs = payload["assignments"]
            mapping = MappingResult(tuple(p["spatial_id"] for p in pairs),
                tuple(p["reference_id"] for p in pairs), tuple(p["score"] for p in pairs),
                payload["task"], payload["provenance"])
            truth = json.loads(args.identity_truth.read_text(encoding="utf-8"))
            result = identity_metrics(mapping, truth)
            write_json(args.output, result)
        print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        return 0
    except (ContractError, ResourceLimit, OSError, ValueError, KeyError) as exc:
        print(json.dumps({"status": "failed", "error_type": type(exc).__name__, "message": str(exc)},
                         ensure_ascii=False), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
