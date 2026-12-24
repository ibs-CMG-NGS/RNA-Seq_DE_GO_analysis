# 파일 경로: src/analysis/09b_export_vst.R
# 전체 시료 VST 행렬(log2 척도)을 SeqViewer multi_group 데이터셋으로 내보낸다: <project_name>_vst.parquet
# (형식: SeqViewer 회신 2026-12-23. 통계 열 없음, 열 순서 = manifest의 samples)
# 시료 MIN_SAMPLES개 미만이거나 count가 아닌 입력(limma)이면 데이터셋 없이 빈 staging만 쓴다.
#
# 사용법: Rscript 09b_export_vst.R <config_path>

suppressPackageStartupMessages({
  library(here)
  library(yaml)
  library(DESeq2)
  library(arrow)
  library(jsonlite)
})
source(here("src", "utils", "seqviewer_manifest.R"))   # sv_project_name, %||%

MIN_SAMPLES <- 12

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 09b_export_vst.R <config_path>")
config <- yaml.load_file(args[1])
sv_dir <- file.path(config$output_dir, "seqviewer")
for (d in c("datasets", "staging")) dir.create(file.path(sv_dir, d), recursive = TRUE, showWarnings = FALSE)
staging_path <- file.path(sv_dir, "staging", "vst_entries.json")

meta <- read.csv(here(config$metadata_path), row.names = 1)
if (nrow(meta) < MIN_SAMPLES || identical(config$de_analysis$method, "limma")) {
  cat(sprintf("[09b_export_vst] %d samples, method %s: VST matrix not exported.\n",
              nrow(meta), config$de_analysis$method %||% "DESeq2"))
  write_json(list(), staging_path)
  quit(save = "no", status = 0)
}

counts <- read.csv(here(config$count_data_path), row.names = 1, check.names = FALSE)
group  <- as.character(meta[[config$de_analysis$group_variable]])
# 기준 그룹(가장 많이 쓰인 control)을 맨 앞에, 나머지는 이름순 (09_export_multi_group.R과 같은 순서)
bases   <- vapply(config$de_analysis$pairwise_comparisons, function(p) as.character(p[[2]]), character(1))
ref     <- names(sort(table(bases), decreasing = TRUE))[1]
groups  <- c(ref, setdiff(sort(unique(group)), ref))
samples <- unlist(lapply(groups, function(g) sort(rownames(meta)[group == g])))

counts <- as.matrix(counts[, samples, drop = FALSE])
counts <- counts[rowSums(counts) > 0, , drop = FALSE]
dds    <- DESeqDataSetFromMatrix(counts, data.frame(row.names = samples), design = ~ 1)
mat    <- assay(vst(dds, blind = TRUE))

org_db <- config$databases[[config$species]]$organism_db
symbol <- suppressMessages(AnnotationDbi::mapIds(getExportedValue(org_db, org_db), keys = rownames(mat),
                                                 column = "SYMBOL", keytype = config$gene_id_type %||% "ENSEMBL",
                                                 multiVals = "first"))
symbol <- unname(ifelse(is.na(symbol), rownames(mat), symbol))

project  <- sv_project_name(config)
filename <- paste0(project, "_vst.parquet")
write_parquet(data.frame(gene_id = rownames(mat), gene_symbol = symbol, mat, check.names = FALSE, row.names = NULL),
              file.path(sv_dir, "datasets", filename))

write_json(list(list(
  alias                = paste(project, "VST"),
  original_filename    = filename,
  dataset_type         = "multi_group",
  normalization        = "vst",
  experiment_condition = paste(groups, collapse = " / "),
  samples              = as.list(samples),
  row_count            = nrow(mat),
  gene_count           = nrow(mat),
  significant_genes    = 0L,
  import_date          = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  file_path            = filename,
  notes                = "DESeq2 vst, all samples, log2 scale",
  tags                 = as.list(c("multi_group", "VST", groups))
)), staging_path, pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("[09b_export_vst] %s: %d genes x %d samples\n", filename, nrow(mat), ncol(mat)))
