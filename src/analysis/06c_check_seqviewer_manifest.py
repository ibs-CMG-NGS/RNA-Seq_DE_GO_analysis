# 파일 경로: src/analysis/06c_check_seqviewer_manifest.py
# SeqViewer 납품 manifest 점검 — 요청서(docs/requests/seqviewer-manifest-metadata_request.md)에
# 동봉된 check_manifest.py를 그대로 옮긴 것. 받는 쪽과 같은 기준으로 점검하도록 아래 본문은 고치지 않는다.
# 2026-12-13: 요청자 회신(passbox 20261212T181218Z-...-2034e3a4)이 준 metadata.json 점검 2줄 추가.
# Usage: python 06c_check_seqviewer_manifest.py <seqviewer_dir>   (OK면 종료 코드 0)
import json, sys
from pathlib import Path

TYPES = {"differential_expression", "go_analysis", "atac_seq", "multi_group",
         "differential_accessibility", "time_series", "coexpression_module"}
CONTRAST = {"differential_expression", "go_analysis", "atac_seq", "differential_accessibility"}
REQUIRED = ["dataset_type", "file_path", "organism", "project_name", "experiment_id"]

run = Path(sys.argv[1])
items = json.loads((run / "seqviewer_manifest.json").read_text(encoding="utf-8"))["datasets"]
errors, seen = [], {}
if (run / "metadata.json").exists():
    errors.append("metadata.json exists: the app reads it instead of seqviewer_manifest.json")
for i, it in enumerate(items, 1):
    name = it.get("file_path") or f"item {i}"
    for key in REQUIRED:
        if not it.get(key):
            errors.append(f"{name}: {key} is empty")
    if it.get("dataset_type") and it["dataset_type"] not in TYPES:
        errors.append(f"{name}: unknown dataset_type {it['dataset_type']!r}")
    if it.get("dataset_type") in CONTRAST and not (it.get("contrast_case") and it.get("contrast_control")):
        errors.append(f"{name}: contrast_case / contrast_control is empty")
    if it.get("file_path") and not (run / "datasets" / it["file_path"]).exists():
        errors.append(f"{name}: file not found in datasets/")
    for key in ("dataset_id", "file_path"):
        if it.get(key) and seen.setdefault((key, it[key]), name) != name:
            errors.append(f"{name}: duplicate {key}")
print("\n".join(errors) or f"OK: {len(items)} datasets")
sys.exit(1 if errors else 0)
