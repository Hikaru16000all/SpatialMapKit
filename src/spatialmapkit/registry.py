"""Capabilities distinguish implemented routes from unvalidated candidates."""
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

METHODS = {
    "scvi_latent": {"status": "experimental_adapter", "source": "scvi-tools", "version": "1.2.1",
                    "tasks": ["cell_unique"], "license": "BSD-3-Clause",
                    "environment_locks": {"linux": "environments/scvi-linux-py312.lock"},
                    "adaptation": "joint raw-RNA scVI representation, project latent distance, exact unique decoding",
                    "resource_evidence": [{"dataset_id": "xenium_breast_region_vs_flex", "query_cells": 7860,
                        "reference_cells": 30365, "shared_genes": 284, "epochs": 20, "threads": 1,
                        "wall_seconds": 299.04, "sampled_peak_tree_rss_bytes": 7234617344,
                        "output_bytes": 1900817289,
                        "scope": "engineering run only; no independent identity truth or convergence evidence"}]},
    "native_score_graph": {"status": "developer_interchange", "source": "project", "version": "1",
                           "tasks": ["cell_unique", "spot_capacity"],
                           "environment_locks": {"linux": "environments/core-linux-py312.lock"},
                           "environment_records": {"windows": "environments/core-win-py313.txt"},
                           "environment_record_scope": "Windows file records tested direct dependency versions; it is not a portable resolved lock",
                           "external_producer_policy": "producer supplies complete package/runtime versions, parameters, model assets and adaptation provenance"},
    "pearson": {"status": "reference_comparator", "source": "project", "version": "1",
                "tasks": ["cell_unique", "spot_capacity"],
                "environment_locks": {"linux": "environments/core-linux-py312.lock"},
                "environment_records": {"windows": "environments/core-win-py313.txt"},
                "environment_record_scope": "Windows file records tested direct dependency versions; it is not a portable resolved lock",
                "resource_evidence": [{"dataset_id": "native_method_scale_10k_100k_v1",
                    "query_cells": 10000, "reference_cells": 100000, "features": 50, "threads": 1,
                    "wall_seconds": 1416.38, "sampled_peak_tree_rss_bytes": 25225170944,
                    "output_bytes": 6979957393, "source_commit": "79d6075e12b9dfffbaca88320508b9c70abc3752",
                    "scope": "synthetic planted-identity scale evidence; not biological accuracy"},
                    {"dataset_id": "m068_animal12_heldout_merfish", "query_cells": 5787,
                    "reference_cells": 14284, "shared_features": 155, "reference_features": 27998,
                    "threads": 1, "worker_wall_seconds": 198.73, "supervisor_wall_seconds": 200.32,
                    "sampled_peak_tree_rss_bytes": 2522103808, "output_bytes": 743646458,
                    "preflight_memory_gib": 8, "source_commit": "5bbb4158b214934dd08403c668bcbb87fc2d0ef7",
                    "scope": "real-data technical mapping and transfer fidelity only; no identity truth or accuracy evaluation"}]},
    "cosine": {"status": "reference_comparator", "source": "project", "version": "1",
               "tasks": ["cell_unique", "spot_capacity"],
               "environment_locks": {"linux": "environments/core-linux-py312.lock"},
               "environment_records": {"windows": "environments/core-win-py313.txt"},
               "environment_record_scope": "Windows file records tested direct dependency versions; it is not a portable resolved lock",
               "resource_evidence": [{"dataset_id": "native_method_scale_10k_100k_v1",
                   "query_cells": 10000, "reference_cells": 100000, "features": 50, "threads": 1,
                   "wall_seconds": 2747.07, "sampled_peak_tree_rss_bytes": 25254109184,
                   "output_bytes": 6178970463, "source_commit": "79d6075e12b9dfffbaca88320508b9c70abc3752",
                   "scope": "synthetic planted-identity scale evidence; not biological accuracy"},
                   {"dataset_id": "m068_animal12_heldout_merfish", "query_cells": 5787,
                   "reference_cells": 14284, "shared_features": 155, "reference_features": 27998,
                   "threads": 1, "worker_wall_seconds": 253.79, "supervisor_wall_seconds": 255.10,
                   "sampled_peak_tree_rss_bytes": 2518274048, "output_bytes": 732953699,
                   "preflight_memory_gib": 8, "source_commit": "5bbb4158b214934dd08403c668bcbb87fc2d0ef7",
                   "scope": "real-data technical mapping and transfer fidelity only; no identity truth or accuracy evaluation"}]},
    "tangram": {"status": "experimental_adapter", "source": "tangram-sc", "version": "1.0.4",
                "tasks": ["cell_unique", "spot_capacity"], "license": "BSD-3-Clause",
                "environment_locks": {"linux": "environments/tangram-linux-py312.lock"},
                "adaptation": "native cells-mode scores followed by independent exact unique decoding",
                "resource_evidence": [{"dataset_id": "xenium_breast_region_vs_flex", "query_cells": 7860,
                    "reference_cells": 30365, "training_genes": 283, "epochs": 20, "threads": 1,
                    "wall_seconds": 468.36, "sampled_peak_tree_rss_gib_approx": 7.52,
                    "supported_score_edges": 238668900,
                    "scope": "engineering run only; 1000-epoch default timed out at 3600 seconds; no independent identity truth"}]},
}

DATASETS = [
    {"id": "native_method_scale_10k_100k_v1", "path": "data/native_method_scale_10k_100k_v1",
     "platform": "synthetic H5AD positive control", "availability": "existing_gs150",
     "inputs": {"spatial": "data/native_method_scale_10k_100k_v1/spatial.h5ad",
                "reference": "data/native_method_scale_10k_100k_v1/reference.h5ad"},
     "use": ["cell_unique", "resource_comparison", "synthetic_scale_positive_control"],
     "evidence": "10k_query_by_100k_reference_planted_identity_positive_control",
     "identity_truth": True,
     "truth_access": "evaluator-only; separate truth-free method manifests and evaluator manifest are retained",
     "limitations": "synthetic copied rows establish workflow/scale mechanics only; not biological mapping accuracy or method recommendation"},
    {"id": "her2st_A1_spot_capacity", "path": "/data/linzishu/explore/core_15x24_mapping_campaign_v1_20261006_v0108_retry/sections/HER2ST__A1/prepared/_inputs/real_input_adapter/base_sanitized",
     "platform": "Visium", "availability": "existing_gs150_external_read_only",
     "inputs": {"spatial": "/data/linzishu/explore/core_15x24_mapping_campaign_v1_20261006_v0108_retry/sections/HER2ST__A1/prepared/_inputs/real_input_adapter/base_sanitized/st.sanitized.h5ad",
                "reference": "/data/linzishu/explore/core_15x24_mapping_campaign_v1_20261006_v0108_retry/sections/HER2ST__A1/prepared/_inputs/real_input_adapter/base_sanitized/sc.sanitized.h5ad",
                "capacity_estimate": "/data/linzishu/explore/core_15x24_mapping_campaign_v1_20261006_v0108_retry/sections/HER2ST__A1/prepared/_inputs/real_input_adapter/base_sanitized/full_method_frozen_capacity.csv"},
     "use": ["spot_capacity", "resource_comparison"], "evidence": "Pearson_and_cosine_technical_runs_transfer_audited",
     "identity_truth": False, "capacity_truth": False,
     "limitations": "capacity is CytoSPACE v1.1.0 training-panel mean_cell_numbers=5 estimate; no independent cell-spot identity or measured capacity truth"},
    {"id": "m068_animal13_merfish", "path": "data/m068_merfish_v1", "platform": "MERFISH",
     "availability": "existing_gs150", "use": ["cell_unique", "paired_RNA_transfer", "resource_comparison"],
     "evidence": "technical_mapping_and_transfer_audit", "identity_truth": False,
     "limitations": "5,726 query vs 16,288 reference; exact cosine run exists; no independent identity truth"},
    {"id": "m068_animal12_heldout_merfish", "path": "data/m068_merfish_v1", "platform": "MERFISH",
     "availability": "existing_gs150", "use": ["cell_unique", "cell_type_label_agreement", "resource_comparison"],
     "inputs": {"spatial": "data/m068_merfish_v1/prepared/benchmark_split_v1/spatial_test_animal_12.h5ad",
                "reference": "data/m068_merfish_v1/prepared/benchmark_split_v1/reference_train.h5ad"},
     "evidence": "seed0_animal_heldout_cosine_pearson_exact_transfer_and_evaluator_only_cell_type_agreement", "identity_truth": False,
     "evaluator_truth": "post-run processed annotation fields; see data/m068_merfish_v1/evaluator/animal12_annotation_truth_provenance_v1.json",
     "limitations": "5,787 query vs 14,284 training references; full-pool cosine and sparse Pearson completed with 8 GiB budget; cell-type ARI is auxiliary cross-assay annotation agreement, not independent cell identity truth or a method recommendation"},
    {"id": "cosmx_kizhakeyil_F2_1", "path": "data/cosmx_kizhakeyil_F2_1", "platform": "CosMx",
     "availability": "existing_gs150", "use": ["platform_import", "resource_acceptance"],
     "evidence": "source_table_audit", "identity_truth": False,
     "limitations": "775,829 cells vs 107,677 reference; current one-to-one mapping infeasible and no verified identity pairing"},
    {"id": "xenium_breast_region_vs_flex", "path": "data/xenium_center_1mm_v1", "platform": "Xenium",
     "inputs": {"spatial": "data/xenium_center_1mm_v1/spatial.h5ad",
                "reference": "data/xenium_flex_reference_v1/reference_rna.h5ad"},
     "availability": "existing_gs150", "use": ["resource_comparison", "adapter_engineering"],
     "evidence": "technical_mapping_runs", "identity_truth": False,
     "limitations": "cross-sample comparison; no independent identity truth"},
    {"id": "xenium_gsm9035023", "path": "data/xenium_gsm9035023_existing", "platform": "Xenium",
     "inputs": {"source_matrix": "data/xenium_gsm9035023_existing/cell_feature_matrix.h5",
                "cell_metadata": "data/xenium_gsm9035023_existing/cells.csv.gz",
                "gene_panel": "data/xenium_gsm9035023_existing/gene_panel.json.gz",
                "rna_import": "outputs/xenium_gsm9035023_rna_spatial_v3/reference_rna.h5ad",
                "full_panel_import": "outputs/xenium_gsm9035023_reference_all_features_v1/spatial.h5ad"},
     "availability": "existing_gs150", "use": ["cell_rna_centroid_import", "panel_table_import"],
     "evidence": "full_count_axis_centroid_and_panel_audit", "identity_truth": False,
     "limitations": "export version unknown; no boundaries or independent mapping truth"},
    {"id": "cosmx_kizhakeyil_F1_6", "path": "data/cosmx_kizhakeyil_f1_6_v1", "platform": "CosMx",
     "availability": "existing_gs150", "use": ["platform_import", "resource_acceptance"],
     "evidence": "source_table_audit", "identity_truth": False,
     "limitations": "58 expression-only IDs excluded under explicit policy; export version and physical calibration unknown"},
    {"id": "allen_merfish_M067", "path": "data/merfish_allen_m067_v1", "platform": "MERFISH-derived CSV",
     "availability": "existing_gs150", "use": ["cell_by_gene_import", "technical_mapping"],
     "evidence": "source_count_and_axis_audit", "identity_truth": False,
     "limitations": "not a native MERSCOPE export; source software and independent coordinate calibration unknown"},
    {"id": "merfish_cellpose_4320_region0", "path": "data/merfish_cellpose_4320_region0", "platform": "MERFISH with Cellpose polygons",
     "availability": "existing_gs150", "use": ["segmentation_geometry_import"],
     "evidence": "count_centroid_and_polygon_id_wkb_audit", "identity_truth": False,
     "limitations": "preservation evidence only; segmentation biological accuracy unknown"},
    {"id": "visium_mouse_coronal", "path": "data/visium_mouse_coronal", "platform": "Visium",
     "availability": "existing_gs150", "use": ["reference_platform_import", "segmentation_development"],
     "evidence": "platform_source_audit", "identity_truth": False,
     "limitations": "segmentation quality requires separate review; no independent mapping identity truth"},
    {"id": "visium_dapi_mouse_brain_section_1", "path": "data/visium_dapi_mouse_brain_section_1",
     "platform": "Visium with OME-TIFF DAPI", "availability": "existing_gs150",
     "inputs": {"segmentation_config": "examples/segmentation/visium_dapi_mouse_brain_section_1.json",
                "spot_overlap_config": "examples/segmentation/visium_dapi_spot_overlap_v1.json",
                "labels": "outputs/visium_dapi_mouse_brain_section_1_stardist_v2/labels.npz",
                "spot_overlap_report": "outputs/visium_dapi_spot_overlap_v1/summary.json"},
     "use": ["native_DAPI_resegmentation", "visium_spot_label_overlap", "resource_comparison"],
     "evidence": "StarDist_execution_visual_review_and_MCP_spot_overlap_completed",
     "identity_truth": False,
     "limitations": "native image execution and exploratory visual/overlap evidence only; no independent nuclear boundary truth or segmentation accuracy"},
    {"id": "visium_hd_tiny_mouse_brain", "path": "data/visium_hd_tiny_mouse_brain_sr401_v1", "platform": "Visium HD",
     "availability": "existing_gs150", "use": ["reconstruction_development", "segmentation_diagnostics"],
     "evidence": "partial_reconstruction_chain", "identity_truth": False,
     "limitations": "current reconstruction labels leave substantial bins unassigned; not qualified for biological mapping benchmark"},
    {"id": "snareseq_mouse_cortex_assay_control", "path": "data/GSE126074_mouse_adult_brain_cortex_SNAREseq", "platform": "SNARE-seq",
     "availability": "existing_gs150", "use": ["paired_RNA_ATAC_transfer_control"],
     "evidence": "assay_control_only", "identity_truth": False,
     "limitations": "single-cell paired assay control; not a spatial benchmark"},
    {"id": "snareseq_mouse_cortex_cell_heldout_atac_v1", "path": "data/snare_cell_heldout_v2",
     "platform": "SNARE-seq", "availability": "existing_gs150",
     "inputs": {"split_manifest": "data/snare_cell_heldout_v2/split_manifest.json",
                "cosine_config": "data/snare_cell_heldout_v2/mapping_cosine.json",
                "pearson_config": "data/snare_cell_heldout_v2/mapping_pearson.json",
                "evaluator_manifest": "data/snare_cell_heldout_v2/evaluate.json",
                "evaluator_report": "outputs/snare_cell_heldout_v2/modality_evaluation.json"},
     "use": ["cell_heldout_RNA_to_ATAC_transfer", "comparator_resource_evaluation"],
     "evidence": "heldout_cells_measured_ATAC_evaluated_for_cosine_and_pearson",
     "identity_truth": False,
     "limitations": "within pooled source cell holdout only; no donor/animal metadata, spatial mapping, identity accuracy or train-only peak discovery"},
    {"id": "gse205055_p21_primary_spatial_atac_candidate", "path": "data/gse205055_p21_primary_spatial_atac_v1",
     "platform": "Zhang2023 GSE205055; 20 um spatial RNA and evaluator-only spatial ATAC candidate",
     "availability": "existing_gs150",
     "inputs": {"source_spatial_h5ad": "data/gse205055_p21_primary_spatial_atac_v1/source/spatial/P21_primary/ST.h5ad",
                "coordinate_sidecar": "data/gse205055_p21_primary_spatial_atac_v1/source/spatial/P21_primary/coords.csv",
                "source_rna_matrix": "data/gse205055_p21_primary_spatial_atac_v1/source/spatial/P21_primary/GSM6204636_MouseBrain_20um_matrix.tsv.gz",
                "position_archive": "data/gse205055_p21_primary_spatial_atac_v1/source/spatial/P21_primary/GSM6204636_MouseBrain_20um_spatial.tar.gz",
                "import_config": "examples/platforms/gse205055_p21_primary_generic_h5ad.json",
                "spatial_rna": "data/gse205055_p21_primary_spatial_atac_v1/spatialmapkit_import_v3/spatial.h5ad",
                "import_audit": "data/gse205055_p21_primary_spatial_atac_v1/spatialmapkit_import_v3/source_audit.json",
                "reference_rna": "data/gse205055_p21_primary_spatial_atac_v1/reference/scRNA.h5ad",
                "reference_atac": "data/gse205055_p21_primary_spatial_atac_v1/reference/scATAC_repaired.h5ad",
                "reference_peak_registry": "data/gse205055_p21_primary_spatial_atac_v1/reference/mousedevvis_mm10_500bp_v1_p14.fixed_tile_registry.tsv"},
     "evaluator_only": {"observed_atac": "data/gse205055_p21_primary_spatial_atac_v1/evaluator/atac_truth_v2/observed_atac.h5ad",
                         "evaluation_manifest": "examples/benchmark/gse205055_p21_primary_atac_evaluator_v1.json"},
     "use": ["generic_h5ad_spatial_query_import", "paired_RNA_ATAC_reference", "spatial_RNA_ATAC_feature_transfer_evaluated"],
     "evidence": "truth_free_cosine_and_pearson_mapping_2373_of_2373; exact_original_ATAC_transfer_audits_passed_for_882075_features; separate_evaluator_scored_both_with_exact_spatial_peak_alignment; mean_feature_Pearson_near_zero_AP_about_0.0101_AUROC_about_0.5_no_winner",
     "identity_truth": False,
     "limitations": "P21 primary single section only; each 20um spatial unit receives one unique reference-cell profile, not a validated cell identity or spot-capacity mixture; weak near-zero/chance ATAC recovery does not support method ranking; reference is P14 visual cortex with stage/region shift; remaining legacy sections/folds and donor/animal generalization are pending; legacy contract lists 2372 while exact current query and evaluator axes contain 2373 (documented reconciliation); no independently supported spot capacity; coordinates remain uncalibrated source units; donor/animal identity unknown; evaluator-only ATAC must never be used as a mapping input"},
    {"id": "gse205055_p21_rep2_spatial_atac_candidate", "path": "data/gse205055_additional_sections_v1/P21_rep2",
     "platform": "Zhang2023 GSE205055; 20 um spatial RNA and evaluator-only spatial ATAC candidate",
     "availability": "existing_gs150",
     "inputs": {"source_rna_matrix": "data/gse205055_additional_sections_v1/source/GSM6753041_MouseBrain_20um_repATAC_matrix.tsv.gz",
                "position_archive": "data/gse205055_additional_sections_v1/source/GSM6753041_MouseBrain_20um_repATAC_spatial.tar.gz",
                "import_config": "examples/platforms/gse205055_p21_rep2_generic_tsv_v1.json",
                "spatial_rna": "data/gse205055_additional_sections_v1/P21_rep2/spatialmapkit_import_v1/spatial.h5ad",
                "import_audit": "data/gse205055_additional_sections_v1/P21_rep2/spatialmapkit_import_v1/source_audit.json",
                "reference_rna": "data/gse205055_p21_primary_spatial_atac_v1/reference/scRNA.h5ad",
                "reference_atac": "data/gse205055_p21_primary_spatial_atac_v1/reference/scATAC_repaired.h5ad",
                "pearson_config": "examples/benchmark/gse205055_p21_rep2_pearson_v1.json",
                "cosine_config": "examples/benchmark/gse205055_p21_rep2_cosine_v1.json"},
     "evaluator_only": {"observed_atac": "data/gse205055_additional_sections_v1/P21_rep2/evaluator/atac_truth_v1/observed_atac.h5ad",
                         "evaluation_manifest": "examples/benchmark/gse205055_p21_rep2_atac_evaluator_v1.json",
                         "evaluation_report": "outputs/gse205055_p21_rep2_atac_evaluation_v1/evaluation.json"},
     "use": ["existing_data_generic_tsv_import", "paired_RNA_ATAC_reference", "spatial_RNA_ATAC_feature_transfer_evaluated"],
     "evidence": "truth_free_cosine_and_pearson_mapping_2498_of_2498; exact_original_ATAC_transfer_audits_passed_for_882075_features; separate_evaluator_scored_both; near_zero_feature_correlation_and_chance_AUROC_no_winner",
     "identity_truth": False,
     "limitations": "P21 replicate 2 only; 2,498 source matrix observations versus 2,497 legacy common-unit count are preserved as a documented discrepancy; 2,498/2,498 query IDs have ATAC fragment evidence, while 2,498×882075 is a dense semantic axis with undefined feature metrics reported explicitly; each 20um unit receives one unique reference-cell profile; reference is P14 visual cortex with stage/region shift; no identity, capacity, animal-generalization or method-winner claim; evaluator-only ATAC is not a mapping input"},
    {"id": "gse205055_p22_whole_hemisphere_spatial_atac_candidate", "path": "data/gse205055_additional_sections_v1/P22_whole_hemisphere",
     "platform": "Zhang2023 GSE205055; 20 um whole-hemisphere spatial RNA and evaluator-only spatial ATAC candidate",
     "availability": "existing_gs150",
     "inputs": {"source_rna_matrix": "data/gse205055_additional_sections_v1/source/GSM6753043_MouseBrain_20um_100barcodes_ATAC_matrix.tsv.gz",
                "position_archive": "data/gse205055_additional_sections_v1/source/GSM6753043_MouseBrain_20um_100barcodes_ATAC_spatial.tar.gz",
                "import_config": "examples/platforms/gse205055_p22_whole_hemisphere_generic_tsv_v1.json",
                "spatial_rna": "data/gse205055_additional_sections_v1/P22_whole_hemisphere/spatialmapkit_import_v1/spatial.h5ad",
                "import_audit": "data/gse205055_additional_sections_v1/P22_whole_hemisphere/spatialmapkit_import_v1/source_audit.json",
                "reference_rna": "data/gse205055_p21_primary_spatial_atac_v1/reference/scRNA.h5ad",
                "reference_atac": "data/gse205055_p21_primary_spatial_atac_v1/reference/scATAC_repaired.h5ad",
                "pearson_config": "examples/benchmark/gse205055_p22_pearson_v2.json",
                "cosine_config": "examples/benchmark/gse205055_p22_cosine_v2.json"},
     "evaluator_only": {"observed_atac": "data/gse205055_additional_sections_v1/P22_whole_hemisphere/evaluator/atac_truth_v1/observed_atac.h5ad",
                         "evaluation_manifest": "examples/benchmark/gse205055_p22_atac_evaluator_v2.json",
                         "evaluation_report": "outputs/gse205055_p22_atac_evaluation_v2/evaluation.json"},
     "use": ["existing_data_generic_tsv_import", "paired_RNA_ATAC_reference", "spatial_RNA_ATAC_feature_transfer_evaluated"],
     "evidence": "truth_free_cosine_and_pearson_mapping_9215_of_9215; exact_original_ATAC_transfer_audits_passed_for_882075_features; separate_evaluator_pending",
     "identity_truth": False,
     "limitations": "P22 whole-hemisphere single section only; 9,215 source matrix observations versus 9,214 legacy common-unit count are preserved as a documented discrepancy; 9,215/9,215 query IDs have ATAC fragment evidence, while 785 additional position IDs have fragment evidence but no expression and were not query-filled; each 20um unit receives one unique reference-cell profile; reference is P14 visual cortex with stage/region shift; no identity, capacity, animal-generalization or method-winner claim; evaluator-only ATAC is not a mapping input"},
    {"id": "gse233153_mge_multiome_reference", "path": "data/gse233153_mge_multiome_reference_v1",
     "platform": "10x multiome RNA+ATAC; single-cell MGE reference",
     "availability": "existing_gs150",
     "inputs": {"source_10x_h5": "data/gse233153_mge_multiome_reference_v1/source/GSM7404731_e15_WT.h5",
                "prepare_operation": "examples/benchmark/gse233153_mge_multiome_reference_prepare_v1.json",
                "reference_rna": "data/gse233153_mge_multiome_reference_v1/reference_import_v1/reference_rna.h5ad",
                "reference_atac": "data/gse233153_mge_multiome_reference_v1/reference_import_v1/reference_atac.h5ad"},
     "use": ["paired_RNA_ATAC_reference_import", "multiome_mapping_development"],
     "evidence": "10x_RNA_Peaks_complete_barcode_axis_roundtrip_audit",
     "identity_truth": False,
     "limitations": "import/reference development only; GEO H5 name says E15.5 WT but its existing paired-fragment file header says het_1; MGE region and condition conflict prevent formal biological admission or accuracy ranking"},
    {"id": "mosta_processed_h5ad", "path": "data/mosta_processed_h5ad_v1", "platform": "Stereo-seq-derived H5AD",
     "availability": "existing_gs150", "use": ["generic_h5ad_import"], "evidence": "source_axis_audit",
     "identity_truth": False, "limitations": "processed H5AD does not qualify native Stereo-seq GEF or cell-bin reader"},
    {"id": "pbmc_10k_rna_protein_source", "path": "data/pbmc_10k_protein_v3", "platform": "10x Chromium RNA plus antibody-derived tags",
     "availability": "existing_gs150", "use": ["paired_protein_source", "feature_type_import"],
     "evidence": "source_assay_control", "identity_truth": False,
     "limitations": "single-cell assay control; no spatial mapping accuracy evidence"},
    {"id": "pbmc_10k_protein_random_cell_holdout_v2", "path": "data/pbmc_protein_holdout_v2",
     "platform": "10x Chromium RNA plus antibody-derived tags",
     "availability": "existing_gs150",
     "inputs": {"query_rna": "data/pbmc_protein_holdout_v2/query_rna.h5ad",
                "reference_rna": "data/pbmc_protein_holdout_v2/train_rna.h5ad",
                "reference_protein": "data/pbmc_protein_holdout_v2/train_protein.h5ad",
                "split_manifest": "data/pbmc_protein_holdout_v2/split_manifest.json",
                "cosine_config": "data/pbmc_protein_holdout_v2/mapping_cosine.json",
                "pearson_config": "data/pbmc_protein_holdout_v2/mapping_pearson.json",
                "evaluator_manifest": "data/pbmc_protein_holdout_v2/campaign_evaluate.json"},
     "use": ["cell_heldout_RNA_to_protein_transfer", "comparator_resource_evaluation"],
     "evidence": "heldout_cells_measured_protein_evaluated_for_cosine_and_pearson",
     "identity_truth": False,
     "limitations": "random holdout within one nonspatial source; source identities are excluded from candidate references; no identity accuracy, spatial mapping, donor or cross-study generalization"},
    {"id": "pbmc_protein_transfer_control", "path": "data/pbmc_protein_control_v1", "platform": "paired RNA/protein assay control",
     "availability": "existing_gs150", "use": ["paired_protein_transfer_mechanics"],
     "evidence": "exact_self_control_transfer", "identity_truth": False,
     "limitations": "query cells are copied from the reference pool; expected self-control only"},
    {"id": "gse308167_gsm9239734_dbitplus_spot_capacity_v1",
     "path": "data/gse308167_dbitplus_gsm9239734_v1", "platform": "DBiT-Plus spatial RNA with same-section CODEX",
     "availability": "existing_gs150",
     "inputs": {"spatial": "data/gse308167_dbitplus_gsm9239734_v1/spatialmapkit_import_v6/mapping_inputs/spatial.h5ad",
                "reference": "data/gse308167_dbitplus_gsm9239734_v1/reference/sc.h5ad",
                "capacity_file": "data/gse308167_dbitplus_gsm9239734_v1/spatialmapkit_import_v6/mapping_inputs/capacity.csv",
                "pearson_config": "examples/benchmark/gse308167_dbitplus_gsm9239734_pearson_v1.json",
                "cosine_config": "examples/benchmark/gse308167_dbitplus_gsm9239734_cosine_v1.json",
                "evaluator_manifest": "examples/benchmark/gse308167_dbitplus_gsm9239734_label_evaluator_v1.json",
                "evaluator_report": "outputs/gse308167_dbitplus_gsm9239734_label_eval_v1/evaluation.json"},
     "use": ["spot_capacity_mapping", "comparator_resource_evaluation", "auxiliary_label_composition"],
     "evidence": "clean_preparation_and_truth_free_Pearson_Cosine_runs_completed; evaluator_only_label_JSD_completed_on_common_domain",
     "identity_truth": False, "capacity_truth": True,
     "evaluator_truth": "data/gse308167_dbitplus_gsm9239734_v1/spatialmapkit_import_v6/evaluator_only/label_truth.json",
     "limitations": "1,991 registered spots and 9,814 measured CODEX capacities; no direct spatial cell identity truth; broad label crosswalk covers 8,326/9,814 cells and excludes Large B cells; 509 RNA-only spots omitted; coordinates are grid indices without micron calibration; reference paired protein matrix unavailable"},
]

TASKS = {
    "cell_unique": {"status": "implemented_core", "unit": "one spatial cell to one observed reference cell",
        "capacity": "one distinct reference per spatial cell; unused references allowed",
        "production_truth_policy": "identity truth is evaluation-only and must not guide prediction",
        "direct_evaluation": "requires independent spatial-cell to reference-cell identity truth",
        "auxiliary_evaluation": ["held-out feature recovery", "regional agreement", "stability", "resource use"]},
    "spot_capacity": {"status": "implemented_core", "unit": "distinct reference cells assigned to each spatial spot",
        "capacity": "integer capacity per spot with explicit user, image, or independent-estimate provenance",
        "production_truth_policy": "hidden evaluation capacities and identities are forbidden as prediction inputs",
        "direct_evaluation": "requires independent spot composition or identity truth",
        "auxiliary_evaluation": ["held-out feature recovery", "regional agreement", "stability", "resource use"]},
}


def task_catalog():
    return {"tasks": [dict(record, id=name) for name, record in TASKS.items()],
            "recommendation_evidence": "task-specific cross-dataset validation pending; no universal best method"}


def method_catalog():
    items = []
    for name, record in METHODS.items():
        item = dict(record, id=name, recommended_best=False)
        if record["source"] != "project":
            try:
                installed = version(record["source"])
            except PackageNotFoundError:
                installed = None
            item.update(installed_version=installed, dependency_ready=installed == record["version"])
        items.append(item)
    return {"methods": items, "formal_recommendation_evidence": "pending cross-dataset validation"}


def dataset_catalog():
    return {"datasets": [dict(item) for item in DATASETS],
            "data_root": "/data/linzishu/spatialmapkit",
            "external_read_only_roots": ["/data/linzishu/explore"],
            "policy": "existing data only; paths under data_root are relative and explicitly declared external assets use absolute paths; truth claims require independent evidence"}


def audit_dataset_paths(dataset_id, data_root, *, project_root=None, allow_external=False):
    """Check only explicitly registered paths; never scan a dataset directory."""
    records = {record["id"]: record for record in DATASETS}
    if dataset_id not in records:
        raise ValueError(f"unknown dataset id: {dataset_id}")
    record = records[dataset_id]
    root = Path(data_root).resolve(strict=True)
    if not root.is_dir():
        raise ValueError("data root must be an existing directory")
    code_root = (Path(project_root).resolve(strict=True) if project_root is not None else
                 (root / "source" if (root / "source").is_dir() else root))
    if not code_root.is_dir():
        raise ValueError("project source root must be an existing directory")
    declarations = record.get("inputs")
    directory_declaration = declarations is None
    declarations = declarations or {"dataset": record["path"]}
    checked = {}
    for name, declared in declarations.items():
        candidate = Path(declared)
        if candidate.is_absolute():
            if not allow_external:
                checked[name] = {"path": str(candidate), "state": "external_not_authorized"}
                continue
            allowed_roots = [Path(item).resolve() for item in dataset_catalog()["external_read_only_roots"]]
            resolved = candidate.resolve()
            if not any(resolved.is_relative_to(allowed) for allowed in allowed_roots):
                checked[name] = {"path": str(candidate), "state": "outside_allowed_external_roots"}
                continue
        else:
            base = code_root if candidate.parts and candidate.parts[0] in {"examples", "skills"} else root
            resolved = (base / candidate).resolve()
            if not resolved.is_relative_to(base):
                checked[name] = {"path": declared, "state": "outside_data_root"}
                continue
        try:
            exists = resolved.is_dir() if directory_declaration else resolved.is_file()
            entry = {"path": str(resolved), "kind": "directory" if directory_declaration else "file",
                     "state": "present" if exists else "missing"}
            if exists and not directory_declaration:
                entry["size_bytes"] = resolved.stat().st_size
            checked[name] = entry
        except OSError as exc:
            checked[name] = {"path": str(resolved), "state": "inaccessible", "error": str(exc)}
    states = {item["state"] for item in checked.values()}
    overall = ("registered_paths_present" if states == {"present"} else
               "registered_paths_missing" if "present" not in states else
               "registered_paths_partial")
    return {"dataset_id": dataset_id, "state": overall, "checked_inputs": checked,
            "scope": "path existence only; does not verify file contents, import audits, mapping execution or truth eligibility",
            "filesystem_scan": False, "content_read": False, "downloaded": False}
