"""Lazy fixed operation registry; no arbitrary module/command execution."""
from pathlib import Path

from .errors import ContractError

OPERATIONS = ("mapping", "platform_import", "reconstruction", "segmentation", "snare_control",
              "cellpose_sam_segmentation",
              "segmentation_spot_evaluation", "segmentation_instance_evaluation", "labelme_rasterization", "image_crop_registration", "xenium_image_stage", "xenium_image_audit", "visium_hd_region_prepare", "scaled_he_prepare", "gex_grid_prepare",
              "benchmark_run", "benchmark_evaluation", "modality_comparison", "feature_link_prepare", "slidetags_split_prepare", "grid_tsv_stage", "grid_tsv_audit", "paired_reference_prepare", "paired_reference_audit", "paired_cohort_prepare", "paired_cohort_audit", "paired_spatial_subquery_prepare", "paired_assignment_transfer", "random_unique_control", "random_null_evaluation", "spatial_protein_pattern_evaluation",
              "paired_assay_holdout_prepare",
              "multiome_reference_prepare", "spatial_atac_truth_prepare", "dbitplus_prepare",
              "spot_rna_holdout_prepare", "spatial_feature_holdout_prepare", "cytospace_score_graph")


def operation_api(kind):
    if kind == "cytospace_score_graph":
        from .cytospace_producer import load_cytospace_producer_config, inspect_cytospace_producer
        return load_cytospace_producer_config, inspect_cytospace_producer, "spatialmapkit.cytospace_score_graph_worker"
    if kind == "grid_tsv_audit":
        from .grid_tsv_audit import load_grid_audit_config, inspect_grid_audit
        return load_grid_audit_config, inspect_grid_audit, "spatialmapkit.grid_tsv_audit_worker"
    if kind == "grid_tsv_stage":
        from .grid_tsv_stage import load_grid_tsv_config, inspect_grid_tsv
        return load_grid_tsv_config, inspect_grid_tsv, "spatialmapkit.grid_tsv_stage_worker"
    if kind == "xenium_image_audit":
        from .xenium_image_audit import load_image_audit_config, inspect_image_audit
        return load_image_audit_config, inspect_image_audit, "spatialmapkit.xenium_image_audit_worker"
    if kind == "xenium_image_stage":
        from .xenium_image_stage import load_image_stage_config, inspect_image_stage
        return load_image_stage_config, inspect_image_stage, "spatialmapkit.xenium_image_stage_worker"
    if kind == "modality_comparison":
        from .modality_comparison_operation import load_comparison_config, inspect_comparison
        return load_comparison_config, inspect_comparison, "spatialmapkit.modality_comparison_worker"
    if kind == "paired_reference_audit":
        from .paired_audit_operation import load_paired_audit_config, inspect_paired_audit
        return load_paired_audit_config, inspect_paired_audit, "spatialmapkit.paired_audit_worker"
    if kind == "paired_reference_prepare":
        from .paired_reference import load_paired_reference_config, inspect_paired_reference
        return load_paired_reference_config, inspect_paired_reference, "spatialmapkit.paired_reference_worker"
    if kind == "paired_assay_holdout_prepare":
        from .paired_assay_holdout import load_assay_holdout_config, inspect_assay_holdout
        return load_assay_holdout_config, inspect_assay_holdout, "spatialmapkit.paired_assay_holdout_worker"
    if kind == "paired_cohort_prepare":
        from .paired_cohort_operation import load_cohort_config, inspect_cohort_config
        return load_cohort_config, inspect_cohort_config, "spatialmapkit.paired_cohort_worker"
    if kind == "paired_cohort_audit":
        from .paired_cohort_operation import load_cohort_audit_config, inspect_cohort_audit
        return load_cohort_audit_config, inspect_cohort_audit, "spatialmapkit.paired_cohort_audit_worker"
    if kind == "paired_spatial_subquery_prepare":
        from .paired_spatial_subquery import load_subquery_config, inspect_spatial_subquery
        return load_subquery_config, inspect_spatial_subquery, "spatialmapkit.paired_spatial_subquery_worker"
    if kind == "paired_assignment_transfer":
        from .paired_assignment_transfer import load_assignment_transfer_config, inspect_assignment_transfer
        return load_assignment_transfer_config, inspect_assignment_transfer, "spatialmapkit.paired_assignment_transfer_worker"
    if kind == "random_unique_control":
        from .random_unique_control import load_random_control_config, inspect_random_control
        return load_random_control_config, inspect_random_control, "spatialmapkit.random_unique_control_worker"
    if kind == "random_null_evaluation":
        from .random_null_evaluation import load_random_null_config, inspect_random_null
        return load_random_null_config, inspect_random_null, "spatialmapkit.random_null_evaluation_worker"
    if kind == "spatial_protein_pattern_evaluation":
        from .spatial_protein_pattern_evaluation import load_pattern_evaluation_config, inspect_pattern_evaluation
        return load_pattern_evaluation_config, inspect_pattern_evaluation, "spatialmapkit.spatial_protein_pattern_evaluation_worker"
    if kind == "spatial_feature_holdout_prepare":
        from .spatial_feature_holdout import load_feature_holdout_config, inspect_feature_holdout
        return load_feature_holdout_config, inspect_feature_holdout, "spatialmapkit.spatial_feature_holdout_worker"
    if kind == "slidetags_split_prepare":
        from .slidetags_split import load_split_config, inspect_split
        return load_split_config, inspect_split, "spatialmapkit.slidetags_split_worker"
    if kind == "snare_control":
        from .snare_control import load_control_config, inspect_control
        return load_control_config, inspect_control, "spatialmapkit.snare_control_worker"
    if kind == "benchmark_run":
        from .benchmark_ops import load_benchmark_run_config, inspect_benchmark_run
        return load_benchmark_run_config, inspect_benchmark_run, "spatialmapkit.benchmark_run_worker"
    if kind == "benchmark_evaluation":
        from .benchmark_ops import load_benchmark_evaluation_config, inspect_benchmark_evaluation
        return load_benchmark_evaluation_config, inspect_benchmark_evaluation, "spatialmapkit.benchmark_evaluation_worker"
    if kind == "feature_link_prepare":
        from .feature_link import load_feature_link_config, inspect_feature_link
        return load_feature_link_config, inspect_feature_link, "spatialmapkit.feature_link_worker"
    if kind == "multiome_reference_prepare":
        from .multiome_reference import load_multiome_reference_config, inspect_multiome_reference
        return load_multiome_reference_config, inspect_multiome_reference, "spatialmapkit.multiome_reference_worker"
    if kind == "spatial_atac_truth_prepare":
        from .spatial_atac_truth import load_spatial_atac_truth_config, inspect_spatial_atac_truth
        return load_spatial_atac_truth_config, inspect_spatial_atac_truth, "spatialmapkit.spatial_atac_truth_worker"
    if kind == "dbitplus_prepare":
        from .dbitplus import load_dbitplus_config, inspect_dbitplus
        return load_dbitplus_config, inspect_dbitplus, "spatialmapkit.dbitplus_worker"
    if kind == "spot_rna_holdout_prepare":
        from .spot_rna_holdout import load_spot_rna_holdout_config, inspect_spot_rna_holdout
        return load_spot_rna_holdout_config, inspect_spot_rna_holdout, "spatialmapkit.spot_rna_holdout_worker"
    if kind == "mapping":
        from .workflow import load_config, inspect_run
        return load_config, inspect_run, "spatialmapkit.worker"
    if kind == "platform_import":
        from .platforms import load_import_config, inspect_import
        return load_import_config, inspect_import, "spatialmapkit.platform_worker"
    if kind == "reconstruction":
        from .reconstruction import load_reconstruction_config, inspect_reconstruction
        return load_reconstruction_config, inspect_reconstruction, "spatialmapkit.reconstruction_worker"
    if kind == "scaled_he_prepare":
        from .morphology import load_scaled_he_config, inspect_scaled_he
        return load_scaled_he_config, inspect_scaled_he, "spatialmapkit.morphology_worker"
    if kind == "gex_grid_prepare":
        from .gex_grid import load_gex_grid_config, inspect_gex_grid
        return load_gex_grid_config, inspect_gex_grid, "spatialmapkit.gex_grid_worker"
    if kind == "segmentation":
        from .segmentation import load_segmentation_config, inspect_segmentation
        return load_segmentation_config, inspect_segmentation, "spatialmapkit.segmentation_worker"
    if kind == "cellpose_sam_segmentation":
        from .cellpose_sam import load_cellpose_sam_config, inspect_cellpose_sam
        return load_cellpose_sam_config, inspect_cellpose_sam, "spatialmapkit.cellpose_sam_worker"
    if kind == "segmentation_spot_evaluation":
        from .spot_evaluation import load_spot_evaluation_config, inspect_spot_evaluation
        return load_spot_evaluation_config, inspect_spot_evaluation, "spatialmapkit.segmentation_spot_worker"
    if kind == "segmentation_instance_evaluation":
        from .segmentation_evaluation import load_segmentation_evaluation_config, inspect_segmentation_evaluation
        return load_segmentation_evaluation_config, inspect_segmentation_evaluation, "spatialmapkit.segmentation_evaluation_worker"
    if kind == "labelme_rasterization":
        from .labelme_annotations import load_labelme_config, inspect_labelme
        return load_labelme_config, inspect_labelme, "spatialmapkit.labelme_worker"
    if kind == "image_crop_registration":
        from .image_crop_registration import load_registration_config, inspect_registration
        return load_registration_config, inspect_registration, "spatialmapkit.image_crop_registration_worker"
    if kind == "visium_hd_region_prepare":
        from .visium_hd_region import load_region_config, inspect_region
        return load_region_config, inspect_region, "spatialmapkit.visium_hd_region_worker"
    raise ContractError("unknown registered operation")


def declared_paths(kind, config):
    if kind == "grid_tsv_audit":
        return [config["source"], config["imported"], config["output"]]
    if kind == "grid_tsv_stage":
        return [config["source"], config["output"]]
    if kind == "xenium_image_audit":
        return [config[key] for key in ("source_image", "source_metadata", "spatialdata", "output")]
    if kind == "xenium_image_stage":
        return [config["archive"], config["output"]]
    if kind == "modality_comparison":
        return [config["output"], *config["reports"].values()]
    if kind == "paired_reference_audit":
        source, ref = Path(config["source"]), Path(config["reference"])
        return [str(source), str(ref), config["output"],
                *(str(source / x) for x in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")),
                *(str(ref / f"reference_{x}.h5ad") for x in ("rna", "protein"))]
    if kind == "paired_reference_prepare":
        source = Path(config["source"])
        children = [str(source / x) for x in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz")] if source.is_dir() else []
        return [str(source), config["output"], *children]
    if kind == "paired_assay_holdout_prepare":
        paths = [config["source"], config["output"]]
        if "cells_csv" in config:
            paths.append(config["cells_csv"])
        source = Path(config["source"])
        if source.is_dir():
            paths.extend(str(source / name) for name in
                         ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))
        return paths
    if kind == "paired_cohort_prepare":
        paths = [config["output"]]
        for sample in config["samples"]:
            source = Path(sample["source"])
            paths.extend([str(source), *(str(source / name) for name in
                          ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))])
        return paths
    if kind == "paired_cohort_audit":
        paths = [config["reference"], config["output"]]
        for sample in config["samples"]:
            source = Path(sample["source"])
            paths.extend([str(source), *(str(source / name) for name in
                          ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"))])
        paths.extend(str(Path(config["reference"]) / f"reference_{assay}.h5ad")
                     for assay in ("rna", "protein"))
        return paths
    if kind == "spatial_feature_holdout_prepare":
        return [config[key] for key in ("spatial_source", "reference_source", "output")]
    if kind == "paired_spatial_subquery_prepare":
        return [config[key] for key in ("rna_source", "protein_source", "query_manifest", "output")]
    if kind == "paired_assignment_transfer":
        return [config[key] for key in ("mapping", "query_manifest", "paired_modality", "output")]
    if kind == "random_unique_control":
        return [config[key] for key in ("query_manifest", "reference_protein", "output")]
    if kind == "random_null_evaluation":
        return [config[key] for key in ("mapping", "prediction", "query_manifest",
            "reference_modality", "observed", "output")]
    if kind == "spatial_protein_pattern_evaluation":
        return [config[key] for key in ("predicted", "observed", "query_manifest", "output")]
    if kind == "slidetags_split_prepare":
        from .slidetags_split import source_files
        return [config["source"], config["output"], *(str(x) for x in source_files(Path(config["source"]))) ]
    if kind in {"benchmark_run", "benchmark_evaluation"}:
        from .benchmark_ops import declared_benchmark_paths
        return declared_benchmark_paths(kind, config)
    if kind == "feature_link_prepare":
        return [config[key] for key in ("source", "reference", "output")]
    if kind == "cytospace_score_graph":
        return [config[key] for key in ("spatial", "reference", "capacity_file", "cytospace_python",
            "plugin_script", "output_root", "output", "r_library_preload") if config[key] is not None]
    if kind == "multiome_reference_prepare":
        return [config[key] for key in ("source", "output")]
    if kind == "spatial_atac_truth_prepare":
        return [config[key] for key in ("source_fragments", "spatial_query", "peak_registry", "output")]
    if kind == "dbitplus_prepare":
        return [config[key] for key in ("source_matrix", "spot_catalogue", "reference", "registered_cells", "output")]
    if kind == "spot_rna_holdout_prepare":
        return [config[key] for key in ("spatial", "reference", "capacity_file", "output")]
    paths = [config["output"]]
    if kind == "snare_control":
        from .snare_control import source_paths
        paths.extend(str(path) for path in source_paths(config["source"]).values())
    elif kind == "mapping":
        paths.extend([config["spatial"], config["reference"], *config["paired_modalities"].values()])
        if "score_graph" in config:
            paths.extend(str(Path(config["score_graph"]) / name) for name in ("manifest.json", "edges.npz"))
    elif kind == "platform_import":
        paths.append(config["source"])
        if "coordinate_file" in config:
            paths.append(config["coordinate_file"])
        if "coordinate_archive" in config:
            paths.append(config["coordinate_archive"])
        for key in ("counts_file", "fullres_image_file", "tissue_positions_file", "scalefactors_file"):
            value = config["reader_options"].get(key)
            if value is not None:
                paths.append(str((Path(config["source"]) / value).resolve()))
    elif kind == "reconstruction":
        paths.append(config["source"])
        paths.extend(config[key] for key in ("labels_npz", "secondary_labels_npz") if key in config)
    elif kind == "scaled_he_prepare":
        paths.extend([config["source"], config["image"]])
    elif kind == "gex_grid_prepare":
        paths.append(config["source"])
    elif kind == "segmentation":
        paths.append(config["image"])
        if "prepared_model_bundle" in config:
            paths.extend(str(Path(config["prepared_model_bundle"]) / name) for name in ("source.json", "model.zip"))
    elif kind == "cellpose_sam_segmentation":
        paths.append(config["image"])
    elif kind == "segmentation_spot_evaluation":
        paths.extend([config["labels"], config["positions"], config["scalefactors"]])
    elif kind == "segmentation_instance_evaluation":
        paths.extend(config[key] for key in ("prediction", "truth", "ambiguous_mask") if key in config)
    elif kind == "labelme_rasterization":
        paths.extend(config[key] for key in ("image", "annotation"))
    elif kind == "image_crop_registration":
        paths.extend(config[key] for key in ("source_image", "template_image"))
    elif kind == "visium_hd_region_prepare":
        paths.append(config["source"])
        paths.extend(str(Path(config["source"]) / name) for name in
                     ("filtered_feature_bc_matrix.h5", "tissue_positions.parquet", "scalefactors_json.json"))
    else:
        raise ContractError("unknown registered operation")
    return paths
