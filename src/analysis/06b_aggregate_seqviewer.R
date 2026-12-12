# 파일 경로: src/analysis/06b_aggregate_seqviewer.R
# 모든 producer(06/09/01c/10/12)의 staging JSON을 병합하고 프로젝트·실험 메타정보를 채워
# seqviewer_manifest.json 생성 (규격: docs/requests/seqviewer-manifest-metadata_request.md)
# Usage: Rscript 06b_aggregate_seqviewer.R [seqviewer_dir] [config_path]

suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
  library(here)
})

source(here("src", "utils", "seqviewer_manifest.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 06b_aggregate_seqviewer.R [seqviewer_dir] [config_path]")
}
seqviewer_dir <- args[1]
config        <- yaml.load_file(args[2])
staging_dir   <- file.path(seqviewer_dir, "staging")
datasets_dir  <- file.path(seqviewer_dir, "datasets")
manifest_path <- file.path(seqviewer_dir, "seqviewer_manifest.json")
legacy_path   <- file.path(seqviewer_dir, "metadata.json")   # 예전 출력 파일명

# staging/*.json 전체 수집
staging_files <- list.files(staging_dir, pattern = "_entries\\.json$", full.names = TRUE)
if (length(staging_files) == 0) {
  stop(paste("No staging files found in", staging_dir))
}

new_entries <- list()
for (f in staging_files) {
  entries <- fromJSON(f, simplifyVector = FALSE)
  new_entries <- c(new_entries, entries)
}
cat(paste("Collected", length(new_entries), "entries from", length(staging_files), "staging files\n"))

# 기존 manifest(없으면 예전 metadata.json)가 있으면 병합 후 alias 기준으로 최신 import_date만 남긴다.
# 예전 producer는 실행할 때마다 새 UUID를 만들어서 dataset_id로는 같은 항목을 알아볼 수 없었고,
# 재실행마다 stale 항목이 쌓였다. alias는 재실행해도 그대로인 식별자라 이 기준으로 병합하면
# 예전에 쌓인 중복도 다음 실행 때 정리된다(self-healing).
existing_datasets <- list()
for (p in c(manifest_path, legacy_path)) {
  if (file.exists(p)) {
    existing <- fromJSON(p, simplifyVector = FALSE)
    existing_datasets <- c(existing$datasets, existing$unsupported_datasets)
    cat(paste("Existing", basename(p), "found:", length(existing_datasets), "datasets\n"))
    break
  }
}

# import_date가 같으면 뒤쪽(staging = producer 원본)이 이긴다
combined <- c(existing_datasets, new_entries)
by_alias <- list()
for (e in combined) {
  a <- e$alias
  if (is.null(by_alias[[a]]) || e$import_date >= by_alias[[a]]$import_date) {
    by_alias[[a]] <- e
  }
}
all_entries <- unname(by_alias)
cat(paste("After alias-based dedup:", length(all_entries), "datasets (",
          length(combined) - length(all_entries), "stale duplicates removed )\n"))

# ─────────────────────────────────────────────────────────────
# 메타정보 기입
# ─────────────────────────────────────────────────────────────
pm      <- sv_project_meta(config)
exp_map <- sv_pair_experiment_map(config, pm$experiment_id)
cat(sprintf("project_name=%s  experiment_id(base)=%s  sub-experiments=%d  organism=%s  source=%s\n",
            pm$project_name, pm$experiment_id, exp_map$n, pm$organism, pm$source))

# DE/GO 항목의 contrast. 06이 직접 쓴 값을 우선하고, 예전 staging 항목은
# experiment_condition("<case> vs <control>")에서 복원한다.
entry_contrast <- function(e) {
  if (!is.null(e$contrast_case) && !is.null(e$contrast_control)) {
    return(c(e$contrast_case, e$contrast_control))
  }
  parts <- strsplit(e$experiment_condition %||% "", " vs ", fixed = TRUE)[[1]]
  if (length(parts) == 2) parts else NULL
}

entry_experiment_id <- function(e, contrast) {
  ov <- pm$overrides[[e$alias]]
  if (!is.null(ov)) return(ov)
  if (exp_map$n <= 1) return(pm$experiment_id)
  if (!is.null(contrast)) {
    id <- exp_map$by_pair[paste0(contrast[1], "_vs_", contrast[2])]
    if (!is.na(id)) return(unname(id))
  }
  warning(sprintf("'%s': 하위 실험 %d개 중 어디에 속하는지 정할 수 없어 experiment_id=%s로 둡니다. ",
                  e$alias, exp_map$n, pm$experiment_id),
          "필요하면 config project_metadata.experiment_id_overrides에 alias로 지정하세요.",
          call. = FALSE)
  pm$experiment_id
}

# 06b가 채우는 필드. 이전 manifest에서 넘어온 값은 지우고 현재 config로 다시 채운다
# (config에서 값을 지웠는데 예전 값이 남는 일을 막는다).
SV_MANAGED_FIELDS <- c("project_name", "experiment_id", "researcher", "genome_build",
                       "analysis_date", "source", "accession", "cell_type", "tissue")

enrich <- function(e) {
  e[intersect(names(e), SV_MANAGED_FIELDS)] <- NULL
  type     <- e$dataset_type
  contrast <- if (type %in% SV_CONTRAST_TYPES) entry_contrast(e) else NULL

  e$dataset_id    <- sv_dataset_uuid(pm$project_name, e$file_path)
  e$project_name  <- pm$project_name
  e$experiment_id <- entry_experiment_id(e, contrast)
  if (!is.null(contrast)) {
    e$contrast_case    <- contrast[1]
    e$contrast_control <- contrast[2]
  }
  e$organism <- if (nzchar(pm$organism)) pm$organism else sv_normalize_organism(e$organism)
  if (!nzchar(e$cell_type %||% "")) e$cell_type <- pm$cell_type
  if (!nzchar(e$tissue %||% ""))    e$tissue    <- pm$tissue
  # 권장 필드는 값이 있을 때만 쓴다(요청서: 값이 없으면 빼도 됨)
  if (length(pm$researcher) > 0) e$researcher   <- as.list(pm$researcher)
  if (nzchar(pm$genome_build))    e$genome_build <- pm$genome_build
  if (!is.null(e$import_date))    e$analysis_date <- substr(e$import_date, 1, 10)
  e$source <- pm$source
  if (nzchar(pm$accession)) e$accession <- pm$accession
  e
}

all_entries <- lapply(all_entries, enrich)

# parquet이 없는 항목(삭제된 비교 등)은 manifest에서 뺀다
present <- vapply(all_entries, function(e) file.exists(file.path(datasets_dir, e$file_path)), logical(1))
if (any(!present)) {
  cat("WARNING: parquet 파일이 없어 제외한 항목:\n")
  for (e in all_entries[!present]) cat("  -", e$alias, "(", e$file_path, ")\n")
}
all_entries <- all_entries[present]

# 앱이 모르는 dataset_type은 datasets[]가 아니라 unsupported_datasets[]로 분리
supported   <- vapply(all_entries, function(e) e$dataset_type %in% SV_SUPPORTED_TYPES, logical(1))
datasets    <- all_entries[supported]
unsupported <- all_entries[!supported]
if (length(unsupported) > 0) {
  cat("NOTE: 앱 미지원 dataset_type이라 unsupported_datasets[]로 분리:",
      paste(vapply(unsupported, function(e) paste0(e$alias, " [", e$dataset_type, "]"), ""),
            collapse = ", "), "\n")
}

# datasets/에 있지만 manifest 어디에도 없는 parquet(예전 이름 규칙의 잔여 파일 등) 안내
listed  <- vapply(all_entries, function(e) e$file_path, "")
orphans <- setdiff(list.files(datasets_dir, pattern = "\\.parquet$"), listed)
if (length(orphans) > 0) {
  cat("WARNING: manifest에 없는 parquet", length(orphans), "개 (Import Folder 시 열 이름으로 추측 반입될 수 있음):\n")
  for (o in orphans) cat("  -", o, "\n")
}

manifest <- list(
  version      = "1.0",
  last_updated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  datasets     = datasets
)
if (length(unsupported) > 0) manifest$unsupported_datasets <- unsupported

write_json(manifest, manifest_path, pretty = TRUE, auto_unbox = TRUE)
cat(paste("seqviewer_manifest.json saved:", manifest_path,
          "(", length(datasets), "datasets,", length(unsupported), "unsupported )\n"))

# 예전 metadata.json은 위에서 병합했으므로 제거한다. 앱은 두 이름을 모두 manifest로 읽으므로
# 남겨 두면 옛 UUID의 항목이 함께 반입될 수 있다.
if (file.exists(legacy_path)) {
  invisible(file.remove(legacy_path))
  cat("Removed legacy metadata.json (merged into seqviewer_manifest.json)\n")
}

# 완료 플래그
flag_path <- file.path(seqviewer_dir, ".seqviewer_done.flag")
invisible(file.create(flag_path))
cat("seqviewer aggregation done.\n")
