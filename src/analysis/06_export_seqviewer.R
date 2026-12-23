# 파일 경로: src/analysis/06_export_seqviewer.R
# cmg-seqviewer용 parquet + staging metadata JSON 생성 (per pair)
# Usage: Rscript 06_export_seqviewer.R [config_path] [compare_group] [base_group] [pair_output_dir]

suppressPackageStartupMessages({
  library(yaml)
  library(arrow)
  library(jsonlite)
  library(dplyr)
  library(openxlsx)
  library(here)
})

source(here("src", "utils", "seqviewer_manifest.R"))   # sv_project_name, %||%

# --- 1. 인자 파싱 ---
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript 06_export_seqviewer.R [config_path] [compare_group] [base_group] [pair_output_dir]")
}
config_path    <- args[1]
compare_group  <- args[2]
base_group     <- args[3]
pair_output_dir <- args[4]   # e.g. output/mouse-monSTIM-2026/pairwise/transgenic_vs_wildtype

config <- yaml.load_file(config_path)

pair_label   <- paste0(compare_group, "_vs_", base_group)
project_name <- sv_project_name(config)
output_dir   <- config$output_dir                                # e.g. output/mouse-monSTIM-2026
seqviewer_dir <- file.path(output_dir, "seqviewer")
datasets_dir  <- file.path(seqviewer_dir, "datasets")
staging_dir   <- file.path(seqviewer_dir, "staging")

dir.create(datasets_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(staging_dir,  recursive = TRUE, showWarnings = FALSE)

# ─────────────────────────────────────────────────────────────
# 헬퍼 함수 (pipeline-integration.md 규격)
# ─────────────────────────────────────────────────────────────

# max_len은 01c/09/10/12와 같은 80. 예전 40자 제한에서는 긴 비교명(GSE104036의
# "24hr_MCAO_contralateral_vs_3hr_MCAO_contralateral")의 DE/GO+KEGG slug가 같은 값으로
# 잘려 GO parquet이 DE parquet을 덮어썼다.
make_alias_slug <- function(alias, max_len = 80) {
  slug <- gsub("[^\\w\uac00-\ud7a3]+", "_", alias, perl = TRUE)
  slug <- gsub("^_|_$", "", slug)
  substr(slug, 1, max_len)
}

new_uuid <- function() {
  hex <- paste0(sample(c(0:9, letters[1:6]), 32, replace = TRUE), collapse = "")
  paste(
    substr(hex,  1,  8),
    substr(hex,  9, 12),
    paste0("4", substr(hex, 14, 16)),
    paste0(sample(c("8", "9", "a", "b"), 1), substr(hex, 18, 20)),
    substr(hex, 21, 32),
    sep = "-"
  )
}

# 파일명 = <project_name>_<alias slug>.parquet. 프로젝트가 달라도 "KO_vs_WT_DE.parquet"처럼
# 같은 이름이 생기지 않게 project_name을 붙인다(요청서 "dataset_id와 파일명" 절).
# dataset_id는 여기서 임시값을 넣고, 06b가 <project_name>/<file_path> 기반 UUIDv5로 확정한다.
write_parquet_dataset <- function(df, alias, datasets_dir) {
  uid      <- new_uuid()
  slug     <- make_alias_slug(alias)
  filename <- paste0(project_name, "_", slug, ".parquet")
  # 재실행 시 이전 파일 제거: 같은 이름 + 접두사 없던 예전 이름(<slug>.parquet, 40자로 잘린 이름)
  legacy <- file.path(datasets_dir, unique(c(filename, paste0(slug, ".parquet"),
                                             paste0(substr(slug, 1, 40), ".parquet"))))
  file.remove(legacy[file.exists(legacy)])
  write_parquet(df, file.path(datasets_dir, filename))
  list(uid = uid, filename = filename)
}

# ─────────────────────────────────────────────────────────────
# 2. DE 결과 → parquet  (final_de_results.xlsx DE_Results 시트)
# ─────────────────────────────────────────────────────────────
de_xlsx <- file.path(pair_output_dir, "final_de_results.xlsx")
if (!file.exists(de_xlsx)) {
  stop(paste("DE results not found:", de_xlsx))
}

# DE_Results 시트: gene_id, symbol, DESeq2 통계량, 샘플별 normalized counts 전체 포함
de_raw <- read.xlsx(de_xlsx, sheet = "DE_Results", check.names = FALSE)

de_std <- de_raw %>%
  rename(
    any_of(c(
      base_mean  = "baseMean",
      log2fc     = "log2FoldChange",
      lfcse      = "lfcSE",
      adj_pvalue = "padj"
    ))
  )

if (!"symbol" %in% colnames(de_std)) {
  de_std$symbol <- de_std$gene_id
}

# baseMean = 0인 유전자 제거 (전체 샘플 미발현 → 통계값 전부 NA)
if ("base_mean" %in% colnames(de_std)) {
  n_before <- nrow(de_std)
  de_std   <- de_std %>% filter(!is.na(base_mean) & base_mean > 0)
  cat(paste("Filtered", n_before - nrow(de_std), "zero-expression genes;",
            nrow(de_std), "genes retained\n"))
}

organism  <- config$species %||% ""
condition <- paste(compare_group, "vs", base_group)
de_alias  <- paste(condition, "DE")

de_info   <- write_parquet_dataset(de_std, de_alias, datasets_dir)

padj_cut <- config$de_analysis$padj_cutoff  %||% 0.05
lfc_cut  <- config$de_analysis$log2fc_cutoff %||% 1.0

sig_count <- sum(!is.na(de_std$adj_pvalue) & !is.na(de_std$log2fc) &
                   de_std$adj_pvalue < padj_cut &
                   abs(de_std$log2fc) >= lfc_cut,
                 na.rm = TRUE)

de_entry <- list(
  dataset_id           = de_info$uid,
  alias                = de_alias,
  original_filename    = de_info$filename,
  dataset_type         = "differential_expression",
  contrast_case        = compare_group,
  contrast_control     = base_group,
  experiment_condition = condition,
  organism             = organism,
  cell_type            = "",
  tissue               = "",
  timepoint            = "",
  row_count            = nrow(de_std),
  gene_count           = nrow(de_std),
  significant_genes    = sig_count,
  import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  file_path            = de_info$filename,
  notes                = paste0(config$de_analysis$method %||% "DESeq2"),
  tags                 = as.list(c("DE", compare_group, base_group))
)
cat(paste("DE parquet saved:", de_info$filename, "\n"))

# ─────────────────────────────────────────────────────────────
# 3. GO/KEGG 결과 → parquet (final_go_results.xlsx 전체를 단일 parquet)
# ─────────────────────────────────────────────────────────────
go_entries <- list()

go_xlsx <- file.path(pair_output_dir, "final_go_results.xlsx")
if (file.exists(go_xlsx)) {
  sheets <- getSheetNames(go_xlsx)
  # "No Results"는 05가 Snakemake output을 맞추려고 만드는 안내 문구 시트다. xlsx는 그대로 두고 데이터셋으로는 내보내지 않는다
  data_sheets <- sheets[!sheets %in% c("Analysis_Info", "No Results")]

  all_go <- lapply(data_sheets, function(sh) {
    # sep.names = " ": openxlsx는 check.names와 별개로 헤더의 공백을 기본값 "."으로 바꾼다.
    # 이 인자가 없으면 "GO ID"가 "GO.ID"로 읽혀 아래 rename이 전부 무시되고, parquet에
    # GO.ID/GO.Term/Adjusted.P-value 같은 컬럼명이 그대로 들어간다.
    df <- read.xlsx(go_xlsx, sheet = sh, check.names = FALSE, sep.names = " ")
    if (nrow(df) == 0) return(NULL)

    # GO 시트: "GO ID" / "GO Term"  |  KEGG 시트: "KEGG ID" / "KEGG Pathway"  (공백 포함)
    df <- df %>%
      rename(any_of(c(
        term_id      = "GO ID",
        term_id      = "KEGG ID",
        description  = "GO Term",
        description  = "KEGG Pathway",
        gene_set     = "Gene Set",
        gene_ratio   = "Gene Ratio",
        bg_ratio     = "Background Ratio",
        pvalue       = "P-value",
        fdr          = "Adjusted P-value",
        qvalue       = "Q-value",
        gene_count   = "Gene Count",
        gene_symbols = "Gene Symbols"
      )))

    # KEGG 시트는 Ontology 컬럼이 없으므로 추가
    if (!"Ontology" %in% colnames(df)) df$Ontology <- "KEGG"
    df <- rename(df, any_of(c(ontology = "Ontology")))
    df
  })

  all_go <- Filter(Negate(is.null), all_go)

  if (length(all_go) > 0) {
    go_combined <- bind_rows(all_go)
    go_alias <- paste(condition, "GO+KEGG")
    go_info  <- write_parquet_dataset(go_combined, go_alias, datasets_dir)

    go_entries[[1]] <- list(
      dataset_id           = go_info$uid,
      alias                = go_alias,
      original_filename    = go_info$filename,
      dataset_type         = "go_analysis",
      contrast_case        = compare_group,
      contrast_control     = base_group,
      experiment_condition = condition,
      organism             = organism,
      cell_type            = "",
      tissue               = "",
      timepoint            = "",
      row_count            = nrow(go_combined),
      gene_count           = 0L,
      significant_genes    = 0L,
      import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
      file_path            = go_info$filename,
      notes                = "clusterProfiler enrichGO + enrichKEGG (all gene sets)",
      tags                 = as.list(c("GO", "KEGG", compare_group, base_group))
    )
    cat(paste("GO+KEGG parquet saved:", go_info$filename,
              "(", nrow(go_combined), "terms )\n"))
  } else {
    cat("No GO/KEGG terms: GO+KEGG dataset not exported.\n")
    # 이전 실행의 파일이 남아 있으면 manifest에 계속 들어간다 (06b가 기존 manifest와 병합)
    invisible(file.remove(Sys.glob(file.path(
      datasets_dir, paste0(project_name, "_", make_alias_slug(paste(condition, "GO+KEGG")), ".parquet")))))
  }
}

# ─────────────────────────────────────────────────────────────
# 4. staging JSON 저장 (병렬 실행 안전)
# ─────────────────────────────────────────────────────────────
all_entries <- c(list(de_entry), go_entries)
staging_path <- file.path(staging_dir, paste0(pair_label, "_entries.json"))
write_json(all_entries, staging_path, pretty = TRUE, auto_unbox = TRUE)
cat(paste("Staging JSON saved:", staging_path,
          "(", length(all_entries), "entries )\n"))

# 완료 플래그
flag_path <- file.path(pair_output_dir, ".seqviewer_export_done.flag")
file.create(flag_path)
cat("seqviewer export done.\n")
