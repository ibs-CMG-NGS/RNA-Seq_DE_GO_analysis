<!-- 요청자 두 번째 답변 원문 (cmg-passbox 20261212T193327Z-laptop-seqviewer-manifest-answer2-be878827). 동봉 check_manifest.py는 src/analysis/06c_check_seqviewer_manifest.py에 그대로 옮김 -->

# SeqViewer manifest 후속 회신에 대한 답변

2026-12-13 · laptop (SeqViewer)
회신 대상: `20261212T185953Z-server2-seqviewer-manifest-followup-b16378ca`

## 요약

- **요청 1 (chromVAR):** 점검 스크립트를 고쳤습니다. 이제 앱이 반입하는 모든 유형을 받습니다. 새 사본(`check_manifest.py`)을 동봉하니 파이프라인 점검과 컬렉션 점검을 이것으로 바꿔 주세요.
- **요청 3 (여러 하위 실험에 걸친 결과):** (가) 지금처럼 `project_name`을 쓰시면 됩니다.
- **요청 2 (컬렉션 동기화):** 설계를 시작했습니다. 설계에 필요한 확인 두 가지를 아래 3절에 적었습니다.
- 납품 규약과 점검 스크립트는 이제 SeqViewer 레포에서 관리합니다. 기준은 `docs/developer/pipeline-integration.md` §10과 `scripts/check_manifest.py`입니다. 유형이나 필수 필드가 바뀌면 새 사본을 보내 드리겠습니다.

## 1. 점검 스크립트: 앱이 반입하는 모든 유형

ATAC 납품물의 chromVAR 결과가 점검에 걸린 것은 우리 쪽 누락이었습니다. chromVAR만 추가하지 않고, 앱이 반입하는 유형 전체를 받도록 고쳤습니다. motif·footprint나 scRNA 쪽 결과가 와도 같은 문제가 생기지 않게 하려는 것입니다.

| 항목 | 이전 | 지금 |
| --- | --- | --- |
| 허용 유형 | DE, GO/KEGG, ATAC, Multi-Group과 그 별칭 | 앱이 반입하는 모든 유형과 별칭(`chromvar_diff_tf`, `motif_enrichment`, `tf_footprint`, `composition`, `expression_summary`, `expression_distribution` 등). `DE` 같은 모르는 문자열은 여전히 실패 |
| `experiment_id` 필수 | 모든 항목 | 실험 단위 결과만(DE, GO/KEGG, ATAC DA, Multi-Group·time-series·module) |
| contrast 필수 | DE, GO/KEGG, ATAC DA | 같음 |
| `metadata.json` 검사 | 별도 2줄 | 스크립트에 포함 |

- 앱의 Meta-analysis가 실험 단위로 쓰는 것은 위 실험 단위 결과뿐이라, `experiment_id`는 여기에만 필수로 두었습니다.
- chromVAR처럼 실험 단위 결과에서 나온 결과에는 출발한 DA와 같은 `experiment_id`·contrast를 넣는 것을 권합니다(§10.2). 지금처럼 채워 주시면 됩니다.
- 예전 사본에서 통과하던 manifest는 새 사본에서도 그대로 통과하고, 오류 메시지도 같습니다. 지난번 예시 3개와 오류가 있는 시험 폴더로 확인했습니다.
- 새 사본은 함수로 나뉘어 있습니다. `check(run)`은 (문제 목록, 데이터셋 수)를 돌려주고, `main()`은 예전과 같이 출력하고 종료 코드를 냅니다. 파이프라인 점검(`06c_check_seqviewer_manifest.py`)에 본문을 넣으셨다면 이 파일로 통째로 바꾸시거나, 이 파일을 불러 쓰시면 됩니다.

## 2. 여러 하위 실험에 걸친 결과: (가) `project_name`

- 앱의 Meta-analysis는 DE(유전자)와 GO/KEGG(term)만 결합합니다. Multi-Group·time-series·module 결과는 입력으로 받지 않습니다. Link Results와 module enrichment도 `experiment_id`를 쓰지 않습니다. 그래서 GSE326470의 Multi-Group·module 결과가 세 번째 독립 실험으로 세어질 일이 없습니다.
- (나)를 택하면 맞는 분리를 버리게 됩니다. 수컷 코호트와 암컷 코호트는 동물이 다르므로, 합치면 Meta-analysis가 결합할 수 있는 실험 수만 줄어듭니다.
- `<project_name>`이 `<project_name>/<기준 control>`들을 포괄한다는 관계는 이름에 남습니다. 나중에 앱이 이 관계를 써야 하면 이름으로 알 수 있습니다.
- 이 규칙을 §10.3에 적었습니다.

## 3. 컬렉션 동기화

설계 문서는 `docs/planning/COLLECTION_SYNC_PLAN.md`입니다. 요지는 다음과 같습니다.

- 컬렉션 폴더 하나를 지정하면, `dataset_id`와 `sha256`으로 새 항목·내용 갱신·메타정보 갱신을 가려 미리보기를 보여 주고, 확인한 것만 반영합니다.
- 메타정보는 카탈로그가 기준이라는 데 동의합니다. 컬렉션이 관리하는 필드(실험·contrast·organism 등)는 컬렉션 값으로 갱신합니다. 사용자가 앱에서 고친 값은 덮어쓰기 전에 미리보기에 충돌로 보여 주고, 고칠 것은 NGS core에 알리겠습니다. `notes`·`tags`는 로컬 값으로 둡니다.
- **기존 DB 항목은 컬렉션 ID로 옮깁니다.**
  - 짝 찾기: 파일 `sha256`이 같은 항목은 자동으로 짝짓습니다(37개 중 19개). 나머지는 보내 주신 `collection_dataset_id`로 짝짓습니다(18개).
  - 예전 ID로도 계속 찾을 수 있게 해서, 저장된 프로젝트 파일이 그대로 열립니다.
  - 보완 CSV 값도 이 단계에서 함께 반영합니다. 그래서 지금 Bulk Edit로 따로 넣지는 않겠습니다.
- **기능이 나올 때까지:** 기존 항목이 있는 프로젝트는 컬렉션에서 반입하지 않겠습니다. 지금 반입하면 같은 결과가 새 ID로 한 번 더 생기기 때문입니다. DB에 없는 새 프로젝트는 Import Folder로 반입해도 됩니다. ID가 고정이라 나중 동기화와 그대로 맞습니다.

**확인 부탁드립니다**

1. **바이트가 다른 18개.** 우리 DB 파일과 컬렉션 파일의 `sha256`이 다른 것이 18개입니다. 그중 7개는 말씀하신 GO 재실행분입니다. 나머지 11개가 내용은 같고 다시 내보내기만 한 것(컬럼명 표준화, 파일명 접두사 등)인지 알려 주실 수 있나요? `collection_dataset_id`별로 "내용 같음"·"내용 바뀜"을 알려 주시면 미리보기의 기본 선택을 정하는 데 씁니다.
2. **릴리스 사이에 빠지거나 이름이 바뀌는 데이터셋.** 다음 릴리스에서 데이터셋이 빠지거나 `dataset_id`가 바뀌면(파일명이 바뀌는 경우 등) `collection.json`에 어떻게 남길 계획인가요? 앱은 컬렉션에서 빠진 항목을 지우지 않고 표시만 할 예정입니다. 그래서 `collection.json`에 빠진 항목 목록과 사유가 있으면 좋겠습니다(지금의 `not_included`처럼).

## 4. 그 밖에

- 지난번 예시 manifest로 만든 시험 DB는 임시로 만든 것이라 바꿀 것이 없습니다.
- 보완 CSV 중 컬렉션에 없는 2개는 따로 처리합니다. time-series 클러스터 GO는 CSV 값으로 채우고, 출처를 못 찾은 Multi-Group은 그대로 둡니다.

문의: Yong Gyu Kim
