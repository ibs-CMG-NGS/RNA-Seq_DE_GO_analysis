# 파일 경로: src/analysis/06c_check_seqviewer_manifest.py
# SeqViewer 납품 manifest 점검. 아래는 cmg-seqviewer 레포 scripts/check_manifest.py(기준 사본)를 그대로 옮긴 것이다.
# 받는 쪽과 같은 기준으로 점검하도록 본문은 고치지 않는다. 새 사본을 받으면 통째로 바꾼다.
# 받은 사본: 2026-12-13, cmg-passbox 20261212T193327Z-laptop-seqviewer-manifest-answer2-be878827
# Usage: python 06c_check_seqviewer_manifest.py <seqviewer_dir>   (OK면 종료 코드 0)
"""Check a CMG pipeline run folder before it is delivered to CMG-SeqViewer.

Usage:  python check_manifest.py <run folder>

Prints "OK: N datasets" (exit code 0), or one problem per line (exit code 1).
Standard library only, so it runs without the app installed.

This file in the cmg-seqviewer repository (scripts/check_manifest.py) is the
reference copy; the pipelines run a copy of it as their last step. The rules
it checks are in docs/developer/pipeline-integration.md section 10. When the
app's accepted types or required fields change, change this file and section
10 together and send the new copy to the pipeline team
(test/test_check_manifest.py checks the types against the app).
"""
import json
import sys
from pathlib import Path

# Every dataset_type the app imports (RNA-seq, ATAC-seq and scRNA-seq results),
# with the aliases it maps. Anything else would come in as an unknown type.
TYPES = {
    "differential_expression", "go_analysis", "atac_seq", "multi_group",
    "multi_omics", "motif_enrichment", "tf_footprint", "chromvar_diff_tf",
    "composition", "expression_summary", "expression_distribution",
    "differential_accessibility", "time_series", "coexpression_module",
    "cell_composition", "composition_analysis", "expression_atlas",
    "cell_type_expression", "pseudobulk", "expression_pseudobulk", "cell_type_distribution",
}
# Results that make up an experiment, the unit Meta-analysis combines: they need
# an experiment_id. Pairwise ones also need their contrast.
EXPERIMENT = {"differential_expression", "go_analysis", "atac_seq", "multi_group",
              "differential_accessibility", "time_series", "coexpression_module"}
CONTRAST = {"differential_expression", "go_analysis", "atac_seq", "differential_accessibility"}
REQUIRED = ["dataset_type", "file_path", "organism", "project_name"]


def check(run):
    """Return (problems, number of datasets) for the run folder ``run``."""
    run = Path(run)
    manifest = run / "seqviewer_manifest.json"
    if not manifest.exists():
        return ["seqviewer_manifest.json not found"], 0
    errors, seen = [], {}
    if (run / "metadata.json").exists():
        errors.append("metadata.json exists: the app reads it instead of seqviewer_manifest.json")
    items = json.loads(manifest.read_text(encoding="utf-8"))["datasets"]
    for i, it in enumerate(items, 1):
        name = it.get("file_path") or f"item {i}"
        for key in REQUIRED:
            if not it.get(key):
                errors.append(f"{name}: {key} is empty")
        if it.get("dataset_type") in EXPERIMENT and not it.get("experiment_id"):
            errors.append(f"{name}: experiment_id is empty")
        if it.get("dataset_type") and it["dataset_type"] not in TYPES:
            errors.append(f"{name}: unknown dataset_type {it['dataset_type']!r}")
        if it.get("dataset_type") in CONTRAST and not (it.get("contrast_case") and it.get("contrast_control")):
            errors.append(f"{name}: contrast_case / contrast_control is empty")
        if it.get("file_path") and not (run / "datasets" / it["file_path"]).exists():
            errors.append(f"{name}: file not found in datasets/")
        for key in ("dataset_id", "file_path"):
            if it.get(key) and seen.setdefault((key, it[key]), name) != name:
                errors.append(f"{name}: duplicate {key}")
    return errors, len(items)


def main(argv=None):
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        print("usage: python check_manifest.py <run folder>")
        return 2
    errors, count = check(args[0])
    print("\n".join(errors) or f"OK: {count} datasets")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
