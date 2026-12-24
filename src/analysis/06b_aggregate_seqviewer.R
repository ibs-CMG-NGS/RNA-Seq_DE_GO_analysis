# 파일 경로: src/analysis/06b_aggregate_seqviewer.R
# 모든 producer(06/09/01c/10/12)의 staging JSON을 병합해 seqviewer_manifest.json 생성.
# 프로젝트·실험 메타정보는 여기서 채우지 않는다: 이어서 Snakemake가 카탈로그의
# `catalog stamp`를 실행해 카탈로그(cmg-data-catalog) 값으로 채운다 (RNA·ATAC 공통 규칙).
# Usage: Rscript 06b_aggregate_seqviewer.R [seqviewer_dir]

suppressPackageStartupMessages({
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
  stop("Usage: Rscript 06b_aggregate_seqviewer.R [seqviewer_dir]")
}
seqviewer_dir <- args[1]
staging_dir   <- file.path(seqviewer_dir, "staging")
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

`%||%` <- function(x, y) if (is.null(x)) y else x

# 기존 manifest(없으면 예전 metadata.json)와 병합한다. 이번 staging에 같은 파일이나 같은 alias가 있으면
# 기존 항목을 버린다. alias만으로는 부족하다: 카탈로그에 condition_labels가 있으면 stamp가 기존 항목의
# alias를 표시 이름으로 바꿔 두어(D1 → Acute_D1), 재실행 때 같은 파일이 두 번 들어간다.
existing_datasets <- list()
for (p in c(manifest_path, legacy_path)) {
  if (file.exists(p)) {
    existing <- fromJSON(p, simplifyVector = FALSE)
    existing_datasets <- c(existing$datasets, existing$unsupported_datasets)
    cat(paste("Existing", basename(p), "found:", length(existing_datasets), "datasets\n"))
    break
  }
}

field   <- function(entries, k) vapply(entries, function(e) as.character(e[[k]] %||% ""), character(1))
is_old  <- field(existing_datasets, "file_path") %in% field(new_entries, "file_path") |
           field(existing_datasets, "alias") %in% field(new_entries, "alias")
all_entries <- c(existing_datasets[!is_old], new_entries)
cat(paste("After merge:", length(all_entries), "datasets (", sum(is_old), "replaced by this run )\n"))

manifest <- list(
  version      = "1.0",
  last_updated = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  datasets     = all_entries
)
write_json(manifest, manifest_path, pretty = TRUE, auto_unbox = TRUE)
cat(paste("seqviewer_manifest.json saved (before catalog stamp):", manifest_path,
          "(", length(all_entries), "datasets )\n"))

# 예전 metadata.json은 위에서 병합했으므로 제거한다. 앱은 두 이름을 모두 manifest로 읽으므로
# 남겨 두면 옛 UUID의 항목이 함께 반입될 수 있다.
if (file.exists(legacy_path)) {
  invisible(file.remove(legacy_path))
  cat("Removed legacy metadata.json (merged into seqviewer_manifest.json)\n")
}
cat("seqviewer aggregation done.\n")
