# 파일 경로: src/utils/seqviewer_manifest.R
# CMG-SeqViewer 납품 manifest(seqviewer_manifest.json)용 공용 헬퍼.
# 06_export_seqviewer.R(파일명 접두사), 06b_aggregate_seqviewer.R(메타정보 기입)에서 source한다.
#
# 규격: docs/requests/seqviewer-manifest-metadata_request.md (2026-12-12 요청서)
#   필수: dataset_type, file_path, organism, project_name, experiment_id,
#         contrast_case/contrast_control (DE, GO/KEGG, ATAC)
#   권장: alias, dataset_id, experiment_condition, researcher, analysis_date, genome_build, ...

suppressPackageStartupMessages({
  library(uuid)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

# 앱이 받는 dataset_type. 이 밖의 값(예: cross_condition_go)은 앱에서 unknown이 되므로
# manifest의 datasets[]에 넣지 않고 unsupported_datasets[]로 분리한다.
SV_SUPPORTED_TYPES <- c("differential_expression", "go_analysis", "atac_seq", "multi_group",
                        "differential_accessibility", "time_series", "coexpression_module")
SV_CONTRAST_TYPES  <- c("differential_expression", "go_analysis", "atac_seq",
                        "differential_accessibility")

# dataset_id = UUIDv5(SV_UUID_NAMESPACE, "<project_name>/<file_path>").
# 같은 실행을 다시 돌려도 ID가 바뀌지 않아 앱 재반입 시 중복이 생기지 않는다.
# 네임스페이스 = uuid5(NAMESPACE_URL, "cmg-seqviewer") — Python에서도 그대로 재현된다:
#   uuid.uuid5(uuid.uuid5(uuid.NAMESPACE_URL, "cmg-seqviewer"), f"{project}/{file}")
SV_UUID_NAMESPACE <- "d0fed4f6-2882-58e0-8f29-485a71b4c351"

sv_dataset_uuid <- function(project_name, file_path) {
  uuid::UUIDfromName(SV_UUID_NAMESPACE, paste0(project_name, "/", file_path), type = "sha1")
}

# project_name: config의 project_metadata.project_name, 없으면 output_dir 폴더명.
sv_project_name <- function(config) {
  pm <- config$project_metadata %||% list()
  name <- pm$project_name %||% basename(sub("/+$", "", config$output_dir))
  if (!nzchar(name)) stop("project_name을 정할 수 없습니다 (output_dir 확인)")
  name
}

# organism은 소문자 일반명으로 통일한다(요청서: mouse | human).
sv_normalize_organism <- function(x) {
  if (is.null(x) || !nzchar(x)) return("")
  key <- tolower(trimws(x))
  map <- c("mus musculus" = "mouse", "homo sapiens" = "human",
           "rattus norvegicus" = "rat", "macaca mulatta" = "macaque",
           "macaca fascicularis" = "macaque")
  if (key %in% names(map)) unname(map[key]) else key
}

# 프로젝트 단위 메타정보. config의 project_metadata 블록이 있으면 우선하고,
# 없으면 config/폴더명에서 유도한다.
sv_project_meta <- function(config) {
  pm   <- config$project_metadata %||% list()
  name <- sv_project_name(config)

  # 연구자 이니셜: 실행 폴더 규칙 YYYY-MM-<initials>-... 또는 YYYY-<initials>-...에서 유도
  researcher <- pm$researcher
  if (is.null(researcher)) {
    m <- regmatches(name, regexec("^[0-9]{4}(?:-[0-9]{2})?-([a-z]+)-", name, perl = TRUE))[[1]]
    researcher <- if (length(m) == 2) m[2] else character(0)
  }

  accession <- pm$accession %||% {
    m <- regmatches(name, regexpr("^GSE[0-9]+", name))
    if (length(m) == 1) m else ""
  }
  source <- pm$source %||% (if (nzchar(accession)) "public" else "lab")

  list(
    project_name  = name,
    experiment_id = pm$experiment_id %||% name,
    organism      = sv_normalize_organism(pm$organism %||% config$species %||% ""),
    researcher    = as.character(unlist(researcher)),
    genome_build  = pm$genome_build %||% "",
    source        = source,
    accession     = accession,
    cell_type     = pm$cell_type %||% "",
    tissue        = pm$tissue %||% "",
    overrides     = pm$experiment_id_overrides %||% list()
  )
}

# pairwise 비교 → experiment_id 매핑.
# 비교들을 "그룹을 공유하면 연결"되는 그래프로 보고 연결 성분 하나를 실험 하나로 본다.
#   - 성분이 1개면 모든 비교가 base_id (요청서: Control이 하나뿐인 실행은 experiment_id = project_name)
#   - 성분이 여럿이면 base_id/<그 성분의 기준 control 라벨>
#     기준 control = 성분 안에서 case로 한 번도 쓰이지 않은 control(예: 2weeks vs naive,
#     3months vs naive, 3months vs 2weeks → naive). 여럿이면 '+'로 연결, 없으면(순환) 전체 control.
#     (요청서: 표본이 겹치지 않는 하위 실험은 Control 라벨로 나눈다.
#      case를 공유하는 6H vs Ctrl, 6H vs Sham은 한 성분이 되어 나뉘지 않는다.)
# 반환: list(by_pair = c("<case>_vs_<control>" = experiment_id, ...), n = 성분 수)
sv_pair_experiment_map <- function(config, base_id) {
  pairs <- config$de_analysis$pairwise_comparisons %||% list()
  pairs <- lapply(pairs, function(p) as.character(unlist(p)))
  if (length(pairs) == 0) return(list(by_pair = character(0), n = 0L))

  parent <- list()
  find <- function(x) {
    if (is.null(parent[[x]])) parent[[x]] <<- x
    while (parent[[x]] != x) x <- parent[[x]]
    x
  }
  for (p in pairs) {
    ra <- find(p[1]); rb <- find(p[2])
    if (ra != rb) parent[[ra]] <- rb
  }

  roots    <- vapply(pairs, function(p) find(p[1]), character(1))
  keys     <- vapply(pairs, function(p) paste0(p[1], "_vs_", p[2]), character(1))
  cases    <- vapply(pairs, function(p) p[1], character(1))
  controls <- vapply(pairs, function(p) p[2], character(1))
  n_comp   <- length(unique(roots))

  ids <- if (n_comp == 1) {
    rep(base_id, length(pairs))
  } else {
    labels <- vapply(split(seq_along(pairs), roots), function(i) {
      ref <- setdiff(controls[i], cases[i])
      if (length(ref) == 0) ref <- controls[i]
      paste(sort(unique(ref)), collapse = "+")
    }, character(1))
    paste0(base_id, "/", labels[roots])
  }
  list(by_pair = setNames(ids, keys), n = n_comp)
}
