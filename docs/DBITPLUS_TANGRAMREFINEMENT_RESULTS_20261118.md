# DBiT-Plus TangramRefinement resource screen (2026-11-18)

> **Execution-order update (2026-11-19):** The next-candidate text below records the 2026-11-18 decision and is superseded. The exact PyPI Polyomino-sc 1.0.1 artifact remains closed, but the separately pinned MIT-licensed official-source snapshot is now selected for one frozen-input gate. Run Polyomino first; only after its producer/evaluation chain reaches a terminal outcome may Celloc enter its own resource gate. Both remain unrun and unqualified while shared-host heavy jobs are active.

## Decision basis

TangramRefinement remains first in the cross-session Methods v0.5.0 simulated spot-localization shortlist (dataset-equal exact ACC 0.9538). That result is descriptive, has overlapping bootstrap intervals and no pairwise significance tests, and does not establish performance under this project's exact capacity decoder or held-out RNA evaluation. The following is one project-input feasibility screen; its runtime cannot revise the prior benchmark order.

## Frozen case

- Project config freeze: commit `11630f7`; repair-run config freeze: `ceead56`.
- Spatial and reference mapping inputs: `/data/linzishu/spatialmapkit/outputs/dbitplus_rna_feature_holdout_v3/mapping_inputs/{spatial_training.h5ad,reference_training.h5ad}`.
- Axes: 1,991 spots, 73,260 reference cells, 7,768 frozen training features. Pinned upstream preprocessing retained 7,722 nonzero shared genes.
- Reference annotations: full reference H5AD `CellType`, joined to the training reference by exact unique cell IDs. Labels are method-training annotations for the native cell-island loss; they are not spatial evaluation truth.
- Method: upstream `refined-tangram==0.1.0`, commit `5e9eae39cace605d0563563c6df1a49c11651abf`; `combi`, `mode=cells`, 1,000 epochs, seed 50, CPU, `rna_count_based` density prior (effective `lambda_d=1`).
- Producer budget: 32 GiB RSS, 4 GiB disk reserve, 8 threads, 86,400 seconds and 20 GiB max output. Producer preflight estimated 23,177,989,760 working bytes and a 3,500,655,840-byte score-graph upper bound. It explicitly reports `truth_input_used=false`.
- The project mapping, held-out evaluator, and 99-replicate null configs were frozen before the producer run. None were invoked because no graph was produced.

## Attempts and root cause

1. At project commit `11630f7`, the first detached producer completed input preflight but failed in 4.30 seconds before training. The parent supervisor had opened `score_graph.worker.log`; the child re-ran preflight and rejected that expected sibling file as evidence of a previous run. Exit code was 1, peak sampled tree RSS was 509,497,344 bytes and output size was zero. This is an orchestration bug, not a method or input failure. The failed run and its logs remain under `/data/linzishu/spatialmapkit/outputs/dbitplus_tangramrefinement_combi_featureholdout_v1/`.
2. The minimal worker-mode check was fixed at `39438a6`; the one targeted repair run used a new output root and frozen config at `ceead56`. It entered the pinned upstream optimizer with the same inputs and parameters. After 5,091.76 seconds, no epoch-0 loss had completed, no progress beyond the first upstream loss calculation was logged, and no graph file existed. The worker remained CPU-active at approximately 7.4 cores with peak sampled process-tree RSS 15,338,369,024 bytes; memory and disk budgets were not exceeded.

The pinned optimizer calls `_loss_fn(verbose=True)` at epoch 0, then repeats the same loss computation each epoch. The main expression product `M_probs.T @ S` has dimensions 73,260 × 1,991 × 7,722, approximately 1.13 trillion multiply-accumulate terms per epoch, before backward propagation and the remaining spatial regularizers. Because not even the first loss calculation completed within 84.86 minutes and this computation repeats for each of 1,000 epochs, the frozen run cannot complete within its 24-hour CPU budget. The worker was therefore sent SIGTERM after verifying its exact PID and command line; the supervisor exited and recorded worker code `-15`, peak RSS and wall time. Its `termination_reason` field says `completed` because the supervisor treats any unbudgeted worker exit as `completed`; this must not be interpreted as successful training.

The repair-run artifacts are under `/data/linzishu/spatialmapkit/outputs/dbitplus_tangramrefinement_combi_featureholdout_v1_retry1/`: `producer_preflight_ceead56.json`, `score_graph.worker.log`, `score_graph.supervisor.json`, and `producer.nohup.log`. There is no score graph, mapping, transferred modality, evaluator output or scientific score.

## Outcome and next decision

TangramRefinement remains the highest-ranked benchmark candidate, but is not executable on this exact case under the current full-reference CPU contract. Do not reduce epochs, shrink the feature/reference axes, change the upstream method, or rerun the same case with a larger timeout to obtain an apparent result. Standard Tangram's previous DBiT-Plus held-out result remains negative and is not repeated. The next benchmark-ranked complementary candidate is Polyomino, whose exact PyPI release remains license-blocked; resolve that release-specific license before any use. If the license gate remains unresolved, CytoSPACE is the lower-scoring license-eligible capacity-mechanism backup for a separately frozen common-input resource and held-out evaluation. None of these project-case screens changes the prior cross-session performance ordering.
