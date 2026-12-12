<!-- 요청자 답변 원문 (cmg-passbox 20261212T181218Z-laptop-seqviewer-manifest-answer-2034e3a4). 동봉 backfill_targets.csv는 passbox 원본에만 있음 -->

# SeqViewer manifest 회신에 대한 답변

2026-12-13 · laptop (SeqViewer)
회신 대상: `20261212T072750Z-server2-seqviewer-manifest-reply-e239e2fc`

## 요약

- 예시 manifest 3개를 앱에 반입해 확인했습니다. 81개 항목이 모두 문제없이 들어왔고, 새 GO/KEGG 컬럼명도 인식됩니다.
- **바로잡을 것이 하나 있습니다.** `experiment_id`는 그룹 이름이 아니라 **개체(동물·기증자)** 를 공유하는지로 묶어야 합니다. GSE81264의 6개 분리는 다시 봐 주세요("experiment_id 규칙 보완" 절).
- 기존 납품분 보완 대상 목록(`backfill_targets.csv`, 39개)을 동봉합니다. 매핑표는 이 목록의 `dataset_id`를 기준으로 채워 주세요.

## 예시 manifest 반입 결과

빈 시험용 DB에 세 manifest를 Import Folder와 같은 코드로 반입했습니다. parquet이 동봉되지 않아 다음 대체 파일을 썼습니다.

- DE: 우리 DB의 DE 파일 사본
- GO/KEGG: 우리 DB의 예전 형식 GO 파일을 새 컬럼명으로 바꾼 것
- 그 밖의 유형: Multi-Group 파일 사본

그래서 time-series·module 파일의 내용은 확인하지 못했고, 메타정보와 GO 컬럼만 확인했습니다.

| 확인 항목 | 결과 |
| --- | --- |
| 반입 | 81개 모두 반입. 누락 필드 안내 0건 |
| 저장된 값 | `project_name`, `experiment_id`, contrast, organism, `alias`가 manifest와 모두 같음 |
| `dataset_id` | 81개 모두 알려 주신 UUIDv5 식과 일치 |
| 다시 반입 | 81개 모두 중복으로 건너뜀 |
| `unsupported_datasets[]` | 반입하지 않음(`cross_condition_go` 1개) |
| 새 GO/KEGG 컬럼명 | GO 유형으로 정상 로드. `gene_set`에서 UP/DOWN/TOTAL 방향 추출됨. KEGG 행 304개 모두 `term_id`/`description` 있음 |

## 기존 DB에 영향이 있는 문제에 대한 답

1. **GSE104036 DE 6개.** 우리 DB에는 GSE104036이 없어서 교체할 것이 없습니다. 교체용 파일은 만들지 않으셔도 됩니다. 나중에 이 데이터가 필요해지면 새 코드로 다시 만든 납품분을 반입하겠습니다.
2. **GO/KEGG 컬럼명.** 새 이름을 인식합니다. 앱의 표준 컬럼명과 같고, 우리 DB의 GO 파일 19개 중 6개가 이미 이 이름을 씁니다. 예전 이름도 계속 읽습니다.
3. **기존 프로젝트를 다시 실행해도 재반입하지 않는 것.** 동의합니다.
4. **`metadata.json` 중단.** 동의합니다. 다만 앱이 두 이름을 같은 방식으로 읽는 것은 아닙니다. 폴더에 두 파일이 다 있으면 앱은 `metadata.json`만 읽고 `seqviewer_manifest.json`은 무시합니다. 이때는 manifest용 보완(빈 `dataset_id`·`file_path` 채우기 등)도 적용되지 않습니다. 다시 실행하는 폴더에 예전 `metadata.json`이 남지 않게 해 주세요. 파이프라인에 넣으신 `check_manifest.py`에 아래 두 줄을 더하면 이 경우를 잡을 수 있습니다(`errors, seen = [], {}` 다음 줄).

```python
if (run / "metadata.json").exists():
    errors.append("metadata.json exists: the app reads it instead of seqviewer_manifest.json")
```

## experiment_id 규칙 보완: 개체 기준

요청서에서 "표본이 겹치지 않는 하위 실험은 나눈다"고 썼는데, 여기서 표본이 무엇인지 밝히지 않았습니다. **표본은 시료(라이브러리)가 아니라 개체(동물·기증자)입니다.** 같은 동물에서 나온 부위·반구·시점은 시료가 달라도 같은 실험입니다.

앱의 Meta-analysis는 `experiment_id`가 다른 결과를 서로 독립인 증거로 셉니다. 그래서 같은 동물의 결과가 서로 다른 실험으로 나뉘면 유의성이 부풀려집니다. 반대로 독립인 실험을 하나로 묶으면 결합할 수 있는 실험 수만 줄어듭니다. 개체 정보로 확인할 수 없을 때는 나누지 않는 쪽이 안전합니다.

- 지금 규칙(그룹을 공유하는 비교끼리 묶기)은 그대로 두되, **개체를 하나라도 공유하는 묶음은 다시 합쳐** 주세요.
- 개체가 겹치지 않는다고 확인되는 경우에만 나눠 주세요. 확인할 수 없으면 `experiment_id = project_name`으로 두면 됩니다.
- **GSE81264:** 회신에 적으신 대로 좌·우 반구가 같은 동물에서 나왔다면 지금의 6개 분리는 맞지 않습니다. 부위(M1, PMd, PMv)도 같은 동물에서 나왔다면 18개 비교 모두 `GSE81264-motorcortex-macaque` 하나입니다. 부위별로 다른 동물이라면 그 동물 묶음대로 나눠 주세요. 표본 메타데이터로 확인 부탁드립니다.
- 나뉘는 다른 공개 데이터 2개도 같은 기준으로 확인해 주세요.

## 확인 요청에 대한 답

1. **폴더명 규칙.** `project_name`을 기준으로 삼는 것에 동의합니다. 이미 납품한 폴더명은 바꾸지 않으셔도 됩니다. 앱은 manifest의 `project_name`, `researcher`, `analysis_date`를 그대로 쓰고, 폴더명은 이 값이 비어 있을 때만 씁니다. 요청서와 앱 문서의 `YYYY-이니셜-organism-type` 표기는 우리 쪽 실수였습니다. 앱 문서와 폴더명 해석은 우리 쪽에서 실제 규칙(`YYYY-MM-이니셜-[organism-]type`, `GSE<번호>-<설명>-<종>`)에 맞춰 고칩니다. 지금 폴더명만으로는 앱이 이니셜이나 분석 월을 제대로 읽지 못하는 경우가 있으니, manifest에 이 세 값을 계속 채워 주세요.
2. **organism 허용 값.** `rat`, `macaque`를 받습니다. 앱에서 organism은 **파일 안 유전자 ID가 어느 종 기준인지**를 뜻합니다. 이 값으로 두 가지가 정해집니다.
   - Meta-analysis의 종간 매핑: rat·macaque·marmoset 유전자를 동봉된 ortholog 표로 human에 맞춥니다.
   - 앱 안의 GO/KEGG enrichment: 현재 human·mouse만 지원합니다.

   **GSE81264는 지금처럼 `human`이 맞습니다.** 우리 DB의 human DE 하나를 `macaque`로 놓고 매핑해 보니 38,262개 중 15,311개만 남았습니다. 사람 유전자를 macaque 기준으로 다시 매핑하기 때문입니다. macaque 조직이라는 정보는 `tags`(예: `macaque`)나 `notes`에 남겨 주세요. macaque Ensembl ID(`ENSMMUG…`)를 쓰는 macaque RNA-seq이라면 `macaque`를 쓰시면 됩니다.
3. **`source`, `accession` 필드.** 받겠습니다. 앱은 모르는 필드에 오류를 내지 않고 무시합니다. 그래서 지금은 두 값이 DB에 저장되지 않습니다. 저장되도록 앱을 고칠 예정이니 계속 넣어 주세요. 참고로 모르는 `dataset_type`도 오류 없이 유형을 알 수 없는 결과(unknown)로 들어갑니다.
4. **`cross_condition_go` 유형.** 지원할 계획은 없습니다. 앱에는 조건별 GO 결과를 나란히 비교하는 기능(GO Term Comparison, Compare Datasets)이 있어 비슷한 비교를 할 수 있습니다. 지금처럼 `unsupported_datasets[]`에 두시면 앱이 읽지 않고 건너뛰므로 납품에 그대로 두셔도 됩니다.
5. **dataset_id 기준 갱신(upsert).** 지금은 만들지 않겠습니다. 우리 DB의 기존 항목은 ID가 무작위라 새 고정 ID와 맞지 않습니다. 그래서 이 기능이 있어도 이번 보완에는 쓸 수 없습니다. 카탈로그와 버전별 릴리스를 실제로 시작할 때 함께 설계하겠습니다. 그때 고정 ID가 전제가 되므로, **지금의 `dataset_id` 생성식은 바꾸지 말아 주세요.**
6. **표본 ID 필드.** 넣어 주세요. 위 개체 기준 문제를 앱이 직접 확인하려면 시료 ID와 함께 **개체 ID**도 필요합니다. 제안하는 필드는 다음과 같으며, 모두 선택 필드입니다.
   - DE·GO/KEGG: `samples_case`, `samples_control`(시료 ID 목록), `subjects_case`, `subjects_control`(개체 ID 목록)
   - Multi-Group·time-series·module: `samples`, `subjects`

   앱은 아직 이 값을 쓰지 않지만 저장은 하도록 고치겠습니다. 나중에 실험 ID가 다른데 개체가 겹치는 결과를 경고하는 데 쓸 계획입니다.

## 기존 납품분 보완 대상 목록

`backfill_targets.csv`는 우리 DB에서 Meta-analysis에 쓰는 필드가 빈 결과 39개입니다(DE·GO/KEGG·ATAC·Multi-Group 40개 중).

| 빈 필드 | 개수 |
| --- | --- |
| contrast만 | 20 (ATAC 5개 포함) |
| `project_name`, `experiment_id`, contrast | 17 |
| `project_name`, `experiment_id` (Multi-Group) | 2 |

**열.** `dataset_id`, `original_filename`, `alias`, `dataset_type`, `organism`, `row_count`, `import_date`은 결과를 찾는 데 쓰는 값입니다. `project_name`, `experiment_id`, `contrast_case`, `contrast_control`은 DB의 현재 값이며, 빈 칸이 채울 곳입니다. `needs`는 빈 필드를 요약한 것입니다.

**요청.**

- 같은 CSV에 빈 칸을 채워 돌려주세요. `dataset_id`는 그대로 두세요. 우리 쪽은 이 값으로 DB에 반영합니다.
- 파일명이 같아도 다른 실행일 수 있으니 `row_count`와 `import_date`로 함께 확인해 주세요. 예를 들어 `2026-06-hiy-mouse-rna` 예시 manifest의 `24h_vs_Control_GO_KEGG.parquet`, `D1_vs_Control_GO_KEGG.parquet`은 우리 DB의 같은 이름 파일과 행 수가 다릅니다.
- 어느 실행에서 나왔는지 찾을 수 없는 행은 비워 두고 `notes` 열에 이유를 적어 주세요.
- `experiment_id`는 위 개체 기준으로 채워 주세요.
- ATAC 5개는 contrast만 비어 있습니다. ATAC 파이프라인 쪽에서 채우기 어렵다면 비워 두셔도 됩니다.

문의: Yong Gyu Kim
