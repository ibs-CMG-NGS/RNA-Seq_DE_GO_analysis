# 파일 경로: src/microarray/prepare_agilent_intensity_matrix.R
# Agilent Feature Extraction 단일색 마이크로어레이 processed 파일들을
# 표준 파이프라인이 기대하는 {project}_counts.csv / {project}_metadata.csv
# 형태로 변환한다. Snakemake DAG에는 엮이지 않는 1회성 데이터 준비 스크립트
# (nf_fetchgeo의 bridge 스크립트가 FASTQ 전용이라 이 데이터 형식은 처리 못함).
#
# 사용법:
#   Rscript src/microarray/prepare_agilent_intensity_matrix.R \
#     [samples_csv] [processed_dir] [project_id] [output_dir] [refseq_org_db]
#
# refseq_org_db: probe의 SystematicName(RefSeq accession)을 매핑할 때 쓸
# AnnotationDbi 패키지. 샘플의 생물종(예: macaque)과 다를 수 있다 — Agilent
# 플랫폼이 다른 종의 transcriptome으로 프로브를 설계하고 교차 혼성화하는
# 경우가 있기 때문(GPL14569 실측: SystematicName이 org.Mmu.eg.db에는 거의
# 매핑 안 되고 org.Hs.eg.db에 매핑됨 — 사람 프로브 디자인을 마카크에 적용한
# 플랫폼으로 확인됨). 실제 사용할 DB는 소량 샘플로 미리 확인 권장.
#
# 예시 (GSE81264 — 프로브가 사람 RefSeq ID라 org.Hs.eg.db 사용):
#   Rscript src/microarray/prepare_agilent_intensity_matrix.R \
#     /media/.../metadata/GSE81264/GSE81264_samples/GSE81264_samples.csv \
#     /media/.../processed/GSE81264 \
#     GSE81264-motorcortex-macaque \
#     data/raw \
#     org.Hs.eg.db

suppressPackageStartupMessages({
  library(limma)
  library(AnnotationDbi)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
  stop("Usage: Rscript prepare_agilent_intensity_matrix.R [samples_csv] [processed_dir] [project_id] [output_dir] [refseq_org_db]")
}
samples_csv   <- args[1]
processed_dir <- args[2]
project_id    <- args[3]
output_dir    <- args[4]
org_db_name   <- args[5]

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

suppressPackageStartupMessages(library(org_db_name, character.only = TRUE))
org_db <- get(org_db_name)

# --- 1. 샘플 메타데이터 로드 ---
samples <- read.csv(samples_csv, stringsAsFactors = FALSE, check.names = FALSE)
cat(paste("샘플 수:", nrow(samples), "\n"))

# --- 2. Agilent FEATURES 섹션 파서 ---
read_agilent_features <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con))
  lines <- readLines(con)

  header_idx <- which(startsWith(lines, "FEATURES\t"))
  if (length(header_idx) != 1) stop(paste("FEATURES 헤더를 정확히 1개 찾지 못함:", path))
  header <- strsplit(lines[header_idx], "\t")[[1]]

  data_lines <- lines[(header_idx + 1):length(lines)]
  data_lines <- data_lines[startsWith(data_lines, "DATA\t")]

  tc <- textConnection(data_lines)
  df <- read.delim(tc, header = FALSE, sep = "\t", stringsAsFactors = FALSE,
                    col.names = header, quote = "")
  close(tc)

  df <- df[df$ControlType == 0, c("ProbeName", "SystematicName", "gProcessedSignal")]
  df
}

# --- 3. 전체 샘플 파싱, ProbeName 기준으로 강도 행렬 조립 ---
sample_ids <- samples$sample_geo_accession
file_names <- samples$file

probe_ref <- NULL
sig_list <- vector("list", nrow(samples))

for (i in seq_len(nrow(samples))) {
  fpath <- file.path(processed_dir, file_names[i])
  cat(paste0("[", i, "/", nrow(samples), "] ", sample_ids[i], " 파싱 중: ", basename(fpath), "\n"))
  d <- read_agilent_features(fpath)

  if (is.null(probe_ref)) {
    probe_ref <- d[, c("ProbeName", "SystematicName")]
  }
  sig_list[[i]] <- setNames(d$gProcessedSignal, d$ProbeName)[probe_ref$ProbeName]
}

raw_mat <- do.call(cbind, sig_list)
colnames(raw_mat) <- sample_ids
rownames(raw_mat) <- probe_ref$ProbeName
cat(paste("Probe x Sample 원본 행렬:", nrow(raw_mat), "x", ncol(raw_mat), "\n"))

# --- 4. log2 변환 + 배열 간 quantile 정규화 ---
# 음수/0 신호(배경 차감 후 발생 가능) 방어
log2_mat <- log2(pmax(raw_mat, 0.5))
norm_mat <- normalizeBetweenArrays(log2_mat, method = "quantile")
cat("log2 변환 + quantile 정규화 완료\n")

# --- 5. Probe(SystematicName=RefSeq) -> Gene Symbol 매핑, 중복 유전자는 median 집계 ---
systematic_names <- probe_ref$SystematicName
is_refseq <- grepl("^[NX][MR]_", systematic_names)
cat(paste("RefSeq 형식 SystematicName:", sum(is_refseq), "/", length(systematic_names), "\n"))

symbols <- rep(NA_character_, length(systematic_names))
if (any(is_refseq)) {
  mapped <- suppressWarnings(mapIds(org_db,
                                     keys = systematic_names[is_refseq],
                                     column = "SYMBOL",
                                     keytype = "REFSEQ",
                                     multiVals = "first"))
  symbols[is_refseq] <- mapped
  cat(paste("Gene Symbol로 매핑된 RefSeq probe:", sum(!is.na(mapped)), "/", length(mapped), "\n"))
}
# 매핑 실패(NA)한 probe는 SystematicName/ProbeName 자체를 유전자 식별자로 fallback
unmapped <- is.na(symbols)
symbols[unmapped] <- ifelse(is_refseq[unmapped],
                             systematic_names[unmapped],
                             as.character(probe_ref$ProbeName[unmapped]))

gene_mat <- rowsum(norm_mat, group = symbols, reorder = FALSE)
gene_n   <- as.numeric(table(symbols)[rownames(gene_mat)])
gene_mat <- gene_mat / gene_n  # rowsum 평균화(동일 유전자로 모인 probe들의 평균 log2 강도)
cat(paste("Gene-level 행렬(중복 probe 평균 집계):", nrow(gene_mat), "genes x", ncol(gene_mat), "samples\n"))

# --- 6. condition 변수 생성 ---
extract_region_code <- function(x) sub(".*\\(([A-Za-z0-9]+)\\).*", "\\1", x)
norm_time <- function(x) {
  x <- iconv(x, from = "UTF-8", to = "ASCII//TRANSLIT")  # naïve -> naive (악센트 -> 일반 문자)
  x <- gsub("[^A-Za-z0-9 ]", "", x)
  x <- trimws(x)
  gsub("\\s+", "", x)  # "2 weeks" -> "2weeks"
}

region_code <- extract_region_code(samples$tissue_region)
side        <- samples$side
time_code   <- norm_time(samples$time_after_lesioning)
condition   <- paste(region_code, side, time_code, sep = "_")

metadata <- data.frame(
  row.names = sample_ids,
  condition = condition,
  tissue_region = samples$tissue_region,
  side = side,
  time_after_lesioning = samples$time_after_lesioning,
  sample_title = samples$sample_title,
  check.names = FALSE
)

cat("condition 분포:\n")
print(table(metadata$condition))

# --- 7. 저장 ---
counts_path   <- file.path(output_dir, paste0(project_id, "_counts.csv"))
metadata_path <- file.path(output_dir, paste0(project_id, "_metadata.csv"))

write.csv(gene_mat, counts_path, row.names = TRUE)
write.csv(metadata, metadata_path, row.names = TRUE)

cat(paste("저장 완료:\n  ", counts_path, "\n  ", metadata_path, "\n"))
