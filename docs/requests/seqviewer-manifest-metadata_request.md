---
request: "seqviewer-manifest-metadata"
status: partial  # open | partial | delivered | resolved | superseded
date: "2026-12-12"
version: "r1.3"
from: "Yong Gyu Kim (laptop, cmg-passbox 20261212T032831Z-laptop-seqviewer-manifest-request-f751425e)"
attachments: "check_manifest.py → src/analysis/06c_check_seqviewer_manifest.py (verbatim, 2026-12-13 새 사본으로 교체. 기준 사본은 cmg-seqviewer scripts/check_manifest.py); experiment_id_rule.png → seqviewer-manifest-metadata_experiment_id_rule.png; seqviewer_manifest.example.json은 passbox 원본에만 있음"
followups:
  - "2026-12-13 요청자 답변 (cmg-passbox 20261212T181218Z-laptop-seqviewer-manifest-answer-2034e3a4) → seqviewer-manifest-metadata_answer-2026-12-13.md: experiment_id 개체 기준, metadata.json 점검, 표본·개체 ID 필드, 보완 대상 39개 CSV"
  - "2026-12-13 요청자 두 번째 답변 (cmg-passbox 20261212T193327Z-laptop-seqviewer-manifest-answer2-be878827) → seqviewer-manifest-metadata_answer2-2026-12-13.md: 점검 스크립트 새 사본(앱의 모든 유형), 하위 실험에 걸친 결과는 project_name, 컬렉션 동기화 설계 + 확인 2건"
  - "2026-12-13 요청자 보충 (cmg-passbox 20261213T031820Z-laptop-seqviewer-collection-distribution-0461864e) → seqviewer-manifest-metadata_answer3-2026-12-13.md: 연구자는 웹에서 zip으로 받기, 확인 4건(전체 목록, 릴리스 순서, 공유 설정, 릴리스 알림)"
  - "2026-12-14 요청자 진행 회신 (cmg-passbox 20261213T215407Z-laptop-seqviewer-collection-sync-progress-d8d5e7f3) → seqviewer-manifest-metadata_answer4-2026-12-14.md: 동기화·기존 항목 ID 전환 CLI 구현, 미리보기 43/46 짝, 부탁 2건(컬렉션 이름 유지, §9.10 형식 확인)"
  - "2026-12-14 요청자 회신 (cmg-passbox 20261213T221652Z-laptop-seqviewer-collection-sync-reply2-f286726c) → seqviewer-manifest-metadata_answer5-2026-12-14.md: §9.10에 없는 키는 무시, tf_variability.csv motif 목록 질문, 동기화 화면(P3) 구현, 첫 알림은 Sync Collection이 든 앱 버전 뒤"
  - "2026-12-14 요청자 회신 (cmg-passbox 20261214T023435Z-laptop-seqviewer-collection-realzip-test-01ec4c83) → seqviewer-manifest-metadata_answer6-2026-12-14.md: 웹 zip 실제 시험 통과, Sync Collection은 v1.7.0부터, 부탁(컬렉션 이름 영어로 한 번 변경, Drive 공유 설정 바꾸지 않기), 확인 부탁 3건(hiy-mouse-rna 조건, analysis_date, 빈 ATAC GO/KEGG 6개), retired note 영어"
delivered:
  - "phase 1: 파이프라인이 seqviewer_manifest.json 생성 + 06c 점검 (2026-12-12)"
  - "메타정보 기입을 cmg-data-catalog stamp로 일원화, 랩 데이터셋 컬렉션 첫 릴리스 2026-12-13 (Google Drive CMG_folder/02_Data/04_cmg-collection)"
  - "개체 기준 experiment_id, metadata.json 점검(06c), samples_*/subjects_* 필드, 공개 데이터 8개 재export (2026-12-13)"
  - "보완 매핑표 38/39 + collection_dataset_id 회신 (2026-12-13)"
  - "점검 스크립트 새 사본 적용(RNA 06c, 카탈로그, ATAC 06b), chromVAR contrast, collection.json retired, sha256이 다른 18개 내용 확인 회신 (2026-12-13)"
  - "배포 방식 회신: collection.json 전체 목록 유지, 릴리스 순서(날짜, 번호), 링크 공유(보기), cmg-seqviewer-users 메일 알림 (2026-12-13)"
  - "컬렉션 이름 고정(빌드가 막음), 바이트가 바뀐 파일 목록 출력, §9.10 대조 결과 회신 (2026-12-14)"
  - "chromVAR motif 목록 확인(7개 프로젝트 모두 JASPAR2020 CORE vertebrates 746개 동일), 빌드에 목록 차이 경고 (2026-12-14)"
pending:
  - "요청자: SeqViewer v1.7.0(Sync Collection) 공개 후 알려 주기로 함"
  - "요청자: 릴리스 2026-12-14(공개·알림 완료, 컬렉션 이름 Justin Lab Dataset Collection, 프로젝트 ID 15개 변경)로 프로젝트를 건너는 renamed/replaced_by 시험"
  - "NGS core: 공유 폴더의 앞 ID 프로젝트 폴더 15개와 빈 GO/KEGG 파일 5개를 Drive에서 직접 정리; 첫 알림 메일은 v1.7.0 뒤 (필요한 앱 버전 표기); Drive 공유 설정은 바꾸지 않음"
  - "NGS core: 2025-12-hiy-mouse-rna 처리 농도 확인되면 조건 표시 이름에 덧붙이기"
  - "랩 표본 시트의 개체 ID(subject_id) 수집"
---
# 파이프라인 납품 데이터셋 메타정보 사전 기입 요청서

2026-12-12 · Yong Gyu Kim

> 동봉 파일: `REQUEST.md`(이 문서), `experiment_id_rule.png`(그림), `check_manifest.py`(납품 전 점검 스크립트), `seqviewer_manifest.example.json`(manifest 예시)

## 배경

납품 결과에 프로젝트·실험 정보가 빠져 있어, SeqViewer의 Meta-analysis가 어떤 결과들이 같은 표본에서 나왔는지 알 수 없습니다. 앱은 `experiment_id`가 같은 결과를 하나의 실험(독립 증거 1개)으로 보고, 서로 다른 실험끼리만 결합합니다.

이 값이 없으면 앱이 파일 이름과 가져온 날짜로 묶음을 추정하고, 사람이 하나씩 확인해야 합니다. 추정이 틀리면 같은 Control을 공유한 비교들이 독립 증거로 계산되어 유의성이 부풀려집니다.

현재 DB(2026-12-12 기준)의 DE·GO/KEGG·ATAC·Multi-Group 결과 40개 중 비어 있는 칸은 다음과 같습니다.

| 필드 | 비어 있는 결과 (40개 중) |
| --- | --- |
| `contrast_case` / `contrast_control` | 40 |
| `genome_build` | 30 |
| `project_name` | 19 |
| `experiment_id` | 19 |
| `researcher` | 19 |

contrast는 DE 13개 모두 저장되어 있지 않아 이름에서 추정해 씁니다. organism은 40개 모두 있지만 `mouse` 29개, `human` 9개, `Mus musculus` 2개로 표기가 섞여 있습니다.

이 값들은 파이프라인이 실행할 때 이미 아는 값(실행 폴더명, 비교 설정)입니다. 그래서 납품할 때 채우는 것이 가장 정확하고, 사후 보완도 필요 없습니다.

## 요청 사항

모든 납품 폴더에 필수 필드를 채운 `seqviewer_manifest.json`을 함께 넣어 주세요. 앱은 이 파일을 읽어 결과마다 메타정보를 그대로 등록합니다.

1. 실행 폴더 이름은 `YYYY-이니셜-organism-type` 규칙을 지킵니다(예: `2026-abc-mouse-rna`).
2. 폴더 최상위에 `seqviewer_manifest.json`을, 결과 parquet은 `datasets/` 아래에 둡니다.
3. manifest의 `datasets[]`에 결과 파일마다 항목 하나를 쓰고, 다음 절의 필수 필드를 채웁니다.
4. 같은 표본에서 나온 DE, 그 DE의 GO/KEGG, time-series·module 결과에는 같은 `experiment_id`를 씁니다.
5. 이미 납품한 실행은 manifest 대신 매핑표 하나로 보완합니다("적용 범위와 기존 납품분 보완" 절).

```
2026-abc-mouse-rna/
├── seqviewer_manifest.json
└── datasets/
    ├── 2026-abc-mouse-rna_6H_vs_Ctrl_DE.parquet
    ├── 2026-abc-mouse-rna_6H_vs_Ctrl_GO.parquet
    └── 2026-abc-mouse-rna_timecourse_LRT.parquet
```

## 필드 정의와 작성 규칙

필수 필드는 7개이고, 모두 파이프라인 설정값이나 실행 폴더명에서 바로 나옵니다. 권장 필드는 검색과 구별에 쓰이며, 값이 없으면 빼도 됩니다.

| 필드 | 구분 | 값 | 예시 |
| --- | --- | --- | --- |
| `dataset_type` | 필수 | 아래 허용 값 중 하나 | `differential_expression` |
| `file_path` | 필수 | `datasets/` 안의 parquet 파일명 | `2026-abc-mouse-rna_6H_vs_Ctrl_DE.parquet` |
| `organism` | 필수 | `mouse` 또는 `human`(소문자 일반명으로 통일) | `mouse` |
| `project_name` | 필수 | 실행 폴더명 | `2026-abc-mouse-rna` |
| `experiment_id` | 필수 | 표본을 공유하는 결과 묶음의 ID(아래 규칙) | `2026-abc-mouse-rna` |
| `contrast_case` | 필수(DE, GO/KEGG, ATAC) | 비교의 case 라벨, 비교 설정값 그대로 | `6H` |
| `contrast_control` | 필수(DE, GO/KEGG, ATAC) | 비교의 control 라벨 | `Ctrl` |
| `alias` | 권장 | 앱에 보이는 이름. 없으면 파일명 | `6H vs Ctrl DE` |
| `dataset_id` | 권장 | 결과마다 고유한 UUID | `3f2a9c1e-…` |
| `experiment_condition` | 권장 | 비교 조건 문구 | `6H vs Ctrl` |
| `researcher` | 권장 | 분석 담당자 이니셜 목록 | `["abc"]` |
| `analysis_date` | 권장 | 실행일 `YYYY-MM-DD` | `2026-11-20` |
| `genome_build` | 권장 | 참조 게놈 | `mm10` |
| `timepoint`, `cell_type`, `tissue` | 있으면 | 샘플 메타데이터 값 | `6h`, `hepatocyte`, `liver` |

**`dataset_type` 허용 값.** `differential_expression`, `go_analysis`, `atac_seq`, `multi_group`. 별칭 `differential_accessibility`(→ ATAC), `time_series`·`coexpression_module`(→ Multi-Group)도 받습니다. `DE`, `go_kegg_enrichment` 같은 다른 문자열은 유형을 알 수 없는 결과(unknown)로 들어가 Meta-analysis 같은 DE·GO용 분석에 쓸 수 없습니다.

**`experiment_id` 규칙**

- 기본값은 `project_name`입니다.
- DE에서 만든 GO/KEGG 결과는 그 DE와 같은 `experiment_id`, 같은 contrast를 씁니다.
- 같은 표본으로 만든 time-series·co-expression module(Multi-Group) 결과도 같은 `experiment_id`를 씁니다. contrast는 비워 둡니다.
- 한 실행에 RNA와 ATAC 결과가 함께 있으면 assay별로 나눕니다: `2026-abc-mouse-multi/rna`, `2026-abc-mouse-multi/atac`.
- 표본이 겹치지 않는 하위 실험(각자 다른 Control과 case)이 한 실행에 둘 이상이면 Control 라벨로 나눕니다. case 표본을 공유하는 비교(예: 6H vs Ctrl과 6H vs Sham)는 나누지 않습니다. 예: `2026-abc-mouse-rna/Ctrl`, `2026-abc-mouse-rna/Sham`.
- 같은 표본을 다른 설정으로 다시 분석한 실행은 처음 실행의 `experiment_id`를 그대로 씁니다. 표본이 같으면 실행 폴더가 달라도 같은 실험입니다.

![experiment_id 묶음 규칙 · 한 프로젝트, 실험 2개](seqviewer-manifest-metadata_experiment_id_rule.png)

화살표는 DE에서 만든 GO/KEGG이며, 출발한 DE와 같은 experiment_id와 contrast를 씁니다. Sham 쪽은 case 표본이 겹치지 않아 따로 나눈 하위 실험입니다.

**`dataset_id`와 파일명.** `dataset_id`를 비우면 앱이 파일명으로 ID를 만듭니다. 그래서 다른 실행에 같은 파일명(`6H_vs_Ctrl_DE.parquet`)이 있으면 나중에 들어온 결과가 중복으로 처리되어 건너뛰어집니다. `dataset_id`에 UUID를 넣거나, 파일명 앞에 `project_name`을 붙여 주세요.

## manifest 예시

한 RNA-seq 실행에서 DE 1개, 그 DE의 GO 1개, 같은 표본의 time-series 1개를 납품하는 경우입니다. 세 항목 모두 같은 `experiment_id`를 쓰고, time-series에는 contrast가 없습니다. 이 예시를 앱 코드로 읽혔을 때 누락 필드는 0개였습니다. 같은 내용이 `seqviewer_manifest.example.json`으로 동봉되어 있습니다.

```json
{
  "version": "1.0",
  "datasets": [
    {
      "dataset_id": "6f1c2a40-8d3e-4b7a-9a51-2c0e7b9d4f11",
      "alias": "6H vs Ctrl DE",
      "dataset_type": "differential_expression",
      "file_path": "2026-abc-mouse-rna_6H_vs_Ctrl_DE.parquet",
      "organism": "mouse",
      "project_name": "2026-abc-mouse-rna",
      "experiment_id": "2026-abc-mouse-rna",
      "contrast_case": "6H",
      "contrast_control": "Ctrl",
      "experiment_condition": "6H vs Ctrl",
      "timepoint": "6h",
      "researcher": [
        "abc"
      ],
      "analysis_date": "2026-11-20",
      "genome_build": "mm10"
    },
    {
      "dataset_id": "0b7d9e52-1f4c-4e8b-8c23-5a6f1d0e3b22",
      "alias": "6H vs Ctrl GO",
      "dataset_type": "go_analysis",
      "file_path": "2026-abc-mouse-rna_6H_vs_Ctrl_GO.parquet",
      "organism": "mouse",
      "project_name": "2026-abc-mouse-rna",
      "experiment_id": "2026-abc-mouse-rna",
      "contrast_case": "6H",
      "contrast_control": "Ctrl",
      "experiment_condition": "6H vs Ctrl",
      "researcher": [
        "abc"
      ],
      "analysis_date": "2026-11-20",
      "genome_build": "mm10"
    },
    {
      "dataset_id": "9e4a6c13-7b2d-4f0e-b6a4-8d1c3e5f7a33",
      "alias": "Time course LRT",
      "dataset_type": "time_series",
      "file_path": "2026-abc-mouse-rna_timecourse_LRT.parquet",
      "organism": "mouse",
      "project_name": "2026-abc-mouse-rna",
      "experiment_id": "2026-abc-mouse-rna",
      "researcher": [
        "abc"
      ],
      "analysis_date": "2026-11-20",
      "genome_build": "mm10"
    }
  ]
}
```

ATAC-seq를 별도 실행 폴더(`2026-abc-mouse-atac`)로 납품하면 `project_name`과 `experiment_id`도 그 폴더명을 씁니다. `dataset_type`은 `atac_seq`이고, contrast는 DE와 같은 방식으로 채웁니다.

## 적용 범위와 기존 납품분 보완

우리 내부 파이프라인(RNA-seq, ATAC-seq)으로 분석해 DB에 넣는 모든 실행이 대상입니다. 공개 데이터나 외부에서 받은 결과는 이 요청에 포함하지 않으며, 요청자가 직접 채웁니다.

**새 실행.** 다음 납품부터 manifest에 필수 필드를 채워 주세요.

**이미 납품한 실행.** manifest를 새로 만들어 다시 반입하는 방법은 쓰지 않습니다. 이미 DB에 있는 결과는 다시 반입해도 메타정보가 바뀌지 않습니다. ID가 같으면 건너뛰고, ID가 다르면 같은 결과가 하나 더 생깁니다.

대신 실행마다 아래 형식의 매핑표(CSV) 하나를 보내 주세요. 한 행이 결과 파일 하나이고, 요청자가 Database Browser의 Suggest Experiments와 Bulk Edit로 DB에 반영합니다.

```csv
file_name,project_name,experiment_id,contrast_case,contrast_control
6H_vs_Ctrl_DE.parquet,2026-abc-mouse-rna,2026-abc-mouse-rna,6H,Ctrl
6H_vs_Ctrl_GO.parquet,2026-abc-mouse-rna,2026-abc-mouse-rna,6H,Ctrl
timecourse_LRT.parquet,2026-abc-mouse-rna,2026-abc-mouse-rna,,
```

보완이 필요한 결과는 `project_name`이 빈 19개와 contrast가 빈 DE 13개 및 그 GO/KEGG 결과입니다. 결과별 대상 목록은 요청자가 DB에서 뽑아 함께 전달합니다.

## 납품 전 확인 방법

납품 전에 아래 스크립트로 manifest를 점검하고, `OK`가 나온 폴더만 납품해 주세요. 스크립트는 Python 표준 라이브러리만 쓰며, 앱을 설치하지 않아도 돌아갑니다. 동봉된 `check_manifest.py`와 같은 내용입니다.

1. 실행 폴더를 인자로 스크립트를 돌립니다: `python check_manifest.py 2026-abc-mouse-rna`
2. `OK: N datasets`가 나오면 통과(종료 코드 0)입니다. 빈 필수 필드, 허용되지 않는 `dataset_type`, 없는 파일, 중복 ID가 있으면 한 줄씩 출력하고 종료 코드 1을 냅니다.
3. DE에서 만든 GO/KEGG가 그 DE와 같은 `experiment_id`, 같은 contrast인지는 스크립트가 보지 않으므로 눈으로 확인합니다.
4. 받는 쪽에서는 Database Browser의 Import Folder로 반입합니다. 결과 창에 organism·contrast·Experiment ID 누락 안내가 없으면 통과입니다.

```python
import json, sys
from pathlib import Path

TYPES = {"differential_expression", "go_analysis", "atac_seq", "multi_group",
         "differential_accessibility", "time_series", "coexpression_module"}
CONTRAST = {"differential_expression", "go_analysis", "atac_seq", "differential_accessibility"}
REQUIRED = ["dataset_type", "file_path", "organism", "project_name", "experiment_id"]

run = Path(sys.argv[1])
items = json.loads((run / "seqviewer_manifest.json").read_text(encoding="utf-8"))["datasets"]
errors, seen = [], {}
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
```

## 일정과 문의

다음 납품 실행부터 적용해 주시고, 아래 두 가지를 회신해 주세요.

- 적용을 시작할 실행 또는 날짜
- 기존 납품분 매핑표를 보낼 수 있는 시점

문의: Yong Gyu Kim

참고: 앱 도움말 [3.8 Import Folder](https://ibs-cmg-ngs.github.io/cmg-seqviewer/03-dataset-database/#38-import-folder-merging-pipeline-output), [3.13 Projects and Experiments](https://ibs-cmg-ngs.github.io/cmg-seqviewer/03-dataset-database/#313-projects-and-experiments-for-meta-analysis)
