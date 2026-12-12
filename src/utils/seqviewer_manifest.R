# 파일 경로: src/utils/seqviewer_manifest.R
# CMG-SeqViewer 산출물의 프로젝트 ID. 06_export_seqviewer.R이 parquet 파일명 접두사로 쓴다.
# 메타정보(experiment_id, dataset_id, organism 등)는 카탈로그(cmg-data-catalog)의
# `catalog stamp`가 채운다 — 규칙을 한 곳에만 두기 위해 여기서는 계산하지 않는다.

`%||%` <- function(x, y) if (is.null(x)) y else x

# 프로젝트 ID = 카탈로그 ID = SeqViewer project_name.
# config의 collection.project_id, 없으면 output_dir 폴더명 (catalog/bootstrap.py의 project_id_for와 같은 규칙).
sv_project_name <- function(config) {
  name <- config$collection$project_id %||% config$project_name %||% basename(sub("/+$", "", config$output_dir))
  if (!nzchar(name)) stop("project_id를 정할 수 없습니다 (collection.project_id 또는 output_dir 확인)")
  name
}
