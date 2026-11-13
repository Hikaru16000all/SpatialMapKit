# Current implementation status

Updated 2026-11-13. The complete internal release remains **in progress and incomplete**. Acceptance requirements are in `REQUIREMENTS.md`; previous work and superseded conclusions are retained in `IMPLEMENTATION_HISTORY.md`.

| Requirement | Current state and evidence | Next necessary action |
|---|---|---|
| Unique cell and spot assignment contracts | Implemented and exercised on known-answer and real technical cases; see `REQUIREMENTS.md` and `METHOD_DEVELOPER_GUIDE.md`. | Validate qualified methods and task-admissible biological cases; retain explicit capacity and feasibility failures. |
| At least two complementary qualified routes per task | **Incomplete.** Pearson/Cosine are comparators; Tangram and scVI remain experimental. M068 shared-domain label comparison is auxiliary only; see `METHOD_SELECTION.md`. | Establish admissible comparisons, fixed environments and resources for two complementary routes per task. |
| Independent spatial RNA, ATAC and protein evaluation | **Incomplete.** P21 ATAC was near chance, P22 timed out without a report, and DBiT-Plus label truth is reference-dependent. | Admit task-compatible paired measurements and independent spatial truth; do not substitute exploratory spot-as-cell runs. |
| Six versioned platform families | **Incomplete.** SPATCH 2 µm count metadata identifies Space Ranger 3.0.0; GSM8253800 native MERSCOPE cell-table counts and coordinates passed source audit, but its software version and geometry remain unknown. Other platform limits are in `PLATFORM_INGESTION.md`. | Verify applicable source geometry and versions, particularly Stereo-seq GEF, then record exact supported layers. |
| Real HD reconstruction and independent segmentation quality | **Incomplete.** SPATCH human Visium HD manual-nucleus tile comparison is complete, with F1 0.6034 at IoU 0.5; source H&E is still downloading. See `IMAGE_SEGMENTATION.md` and `BIN2CELL_ADAPTATION.md`. | Verify bin/image registration, execute biological Bin2cell reconstruction and retain all selected-bin membership and unassigned counts. |
| User/developer workflows and release | **Incomplete.** Core Linux and WSL2 isolated installations and synthetic examples are exercised; external score interchange is available. | Finish real user and external-method examples, optional environments, interfaces, reproducibility review and formal package acceptance. |

Current long-running acquisition records are under `/data/linzishu/spatialmapkit/data/spatch_visium_hd_coad_v1/` and `data/tonsil_atlas_cite_v1/`. Recheck process identity, logs and actual files before continuing; transferred bytes alone are not validation.
