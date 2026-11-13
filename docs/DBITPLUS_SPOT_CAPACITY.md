# DBiT-Plus RNA/CODEX spot-capacity case

`dbitplus_prepare` adapts the already-staged GSE308167 GSM9239734 files into a truth-separated spot-capacity case. It reads the raw tab-delimited RNA matrix, the spot-position catalogue, the paired single-cell RNA reference and the registered CODEX cell table. It does not download data or run a mapping method.

The mapping inputs contain the 1,991 RNA spots that have registered CODEX cells, all 35,457 source `__transcript` columns, and a per-spot capacity equal to the number of unique CODEX cell IDs registered to that spot. The reference has 73,260 cells and 10,237 features; 9,710 gene symbols overlap exactly. Original feature column IDs remain in `var.source_feature_id`. Spot IDs are parsed as one-based source grid coordinates; no micron calibration or image transform is claimed.

Cell-type labels are excluded from mapping inputs. `evaluator_only/label_truth.json` stores CODEX label proportions per spot and the broad reference `Subset_Broad` crosswalk. The crosswalk covers 8,326 of 9,814 CODEX cells (84.8%); the 1,488 `Large B cells` are excluded because the reference annotation has no reviewed equivalent. This supports only auxiliary spot label-composition evaluation (Jensen-Shannon divergence), not cell identity accuracy. 509 RNA spots have no CODEX registered-cell records and are outside this case. The auxiliary reference labels are not independent spatial identities.

Prepare from the example config with the supervised operation:

```bash
spatialmapkit submit examples/benchmark/gse308167_dbitplus_gsm9239734_prepare_v6.json \
  --operation dbitplus_prepare \
  --job-directory /data/linzishu/spatialmapkit/jobs/gse308167-dbitplus-prepare-v6
```

The operation enforces declared memory, disk, thread, output and wall-time budgets, checks exact source axes and count values after writing, and emits `source_audit.json`, `resource_usage.json`, mapping inputs and evaluator-only truth. A successful preparation is not itself a mapping or a scientific accuracy result. See `docs/IMPLEMENTATION_STATUS.md` for the accepted run evidence and remaining biological limitations.

The paired truth-free run configs `gse308167_dbitplus_gsm9239734_pearson_v1.json` and `gse308167_dbitplus_gsm9239734_cosine_v1.json` use the full reference pool and the measured CODEX capacities. They do not name or load the evaluator truth. Once both mapping runs finish, `gse308167_dbitplus_gsm9239734_label_evaluation_operation_v1.json` submits the separate evaluator, which reads `label_truth.json` and reports spot-level Jensen-Shannon divergence. This score describes broad label-composition agreement only; it does not select a method winner or measure cell identity accuracy.

On the completed run, per-case mean JSD was 0.4548 for Pearson and 0.4478 for Cosine on 1,940/1,991 mapped spots each (truth contains 1,942 spots). Reference-label coverage was 97.62% and 97.99%, respectively. The evaluator's common comparison domain retained only 79 spots and 93 assigned reference cells after requiring consistent reference labels across both mappings; mean JSD on that smaller domain was 0.6321 for Pearson and 0.6447 for Cosine. The differing per-case and common-domain values are descriptive auxiliary results, not a robust method comparison or a ranking. Direct spatial cell identity truth is absent.

Truth-free mapping completed with the exact 73,260-cell reference pool and 9,814 capacity slots. Pearson used one CPU for 1,834 s, with sampled peak tree RSS 22,874,554,368 bytes and 1,300,025,963 output bytes. Cosine used one CPU for 1,648 s, with sampled peak tree RSS 22,700,658,688 bytes and 1,341,142,891 output bytes. Both assigned 9,814 unique references, matched all 1,991 per-spot CODEX capacities exactly, and recorded `truth_read=false`. These are measured resource results for this dataset and implementation; they are not generic runtime guarantees.
