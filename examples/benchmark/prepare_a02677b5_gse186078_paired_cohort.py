"""Build the frozen A02677B5/GSE186078 paired count reference."""

import argparse
import csv
import gzip
import json
from pathlib import Path

from audit_gse186078_b6_wt_reference import SAMPLES, TARGETS, _normalize_target


def build(audit_path, panel_path, matrix_root, metadata_root, output_path, code_version):
    audit = json.loads(Path(audit_path).read_text(encoding="utf-8"))
    if audit.get("status") != "admitted_for_preparation" or not audit.get("all_candidate_targets_measured_in_every_library"):
        raise ValueError("source count audit has not admitted the seven-library cohort")
    common_ids = None
    names_by_sample = []
    for gsm, library in SAMPLES:
        feature_path = Path(metadata_root) / f"{gsm}_{library}_features.tsv.gz"
        with gzip.open(feature_path, "rt", encoding="utf-8", newline="") as stream:
            rows = list(csv.reader(stream, delimiter="\t"))
        sample_names = {row[0]: row[1] for row in rows if len(row) == 3 and row[2] == "Gene Expression"}
        names_by_sample.append(sample_names)
        ids = set(sample_names)
        common_ids = ids if common_ids is None else common_ids & ids
    common_ids = sorted(common_ids or ())
    if len(common_ids) != audit["common_gene_id_count"]:
        raise ValueError("current source feature axes differ from the admitted count audit")
    if any(len({sample[feature_id] for sample in names_by_sample}) != 1 for feature_id in common_ids):
        raise ValueError("common RNA feature IDs have conflicting display names")
    with Path(panel_path).open("r", encoding="utf-8", newline="") as stream:
        panel = list(csv.DictReader(stream, delimiter="\t"))
    panel_by_normalized_name = {_normalize_target(row["PIDName"]): row["PIDName"] for row in panel}
    panel_targets = {target: panel_by_normalized_name[_normalize_target(target)] for target in TARGETS}
    if len(set(panel_targets.values())) != len(TARGETS):
        raise ValueError("official panel does not provide a unique row for every frozen target")
    sample_items = []
    for gsm, library in SAMPLES:
        source = Path(matrix_root) / f"{gsm}_{library}"
        sample_items.append({"sample_id": gsm, "source": str(source)})
    protein_sources = {}
    for sample_report in audit["samples"]:
        protein_sources[sample_report["gsm"]] = {
            target: sample_report["targets"][target]["feature_id"] for target in TARGETS
        }
    config = {"schema_version": 1,
              "samples": sample_items, "rna_feature_ids": common_ids,
              "protein_feature_ids": list(TARGETS),
              "protein_feature_sources": protein_sources,
              "cohort_metadata": {"source_audit": str(Path(audit_path).resolve()),
                  "source_audit_code_version": audit["code_version"], "code_version": code_version,
                  "protein_target_labels": list(TARGETS),
                  "protein_feature_names_by_target": panel_targets},
              "output": str(Path(output_path).resolve()),
              "budget": {"memory_gib": 16, "disk_gib": 2, "threads": 1,
                         "timeout_seconds": 7200, "max_output_gib": 8}}
    return config


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("audit")
    parser.add_argument("panel")
    parser.add_argument("matrix_root")
    parser.add_argument("metadata_root")
    parser.add_argument("output")
    parser.add_argument("--code-version", required=True)
    parser.add_argument("--write", required=True)
    args = parser.parse_args()
    config = build(args.audit, args.panel, args.matrix_root, args.metadata_root,
                   args.output, args.code_version)
    Path(args.write).write_text(json.dumps(config, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"sample_count": len(config["samples"]),
                      "rna_feature_count": len(config["rna_feature_ids"]),
                      "protein_feature_count": len(config["protein_feature_ids"]),
                      "output": config["output"]}, indent=2))


if __name__ == "__main__":
    main()
