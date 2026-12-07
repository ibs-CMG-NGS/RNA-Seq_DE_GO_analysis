# 파일 경로: src/analysis/01a_run_omnibus_test.R
# Omnibus (ANOVA-like) test
# 사용법: Rscript 01a_run_omnibus_test.R [config_path] [output_csv_path]

# --- 1. Setup: Load config and libraries ---
suppressPackageStartupMessages({
  library(here)
  library(yaml)
  library(DESeq2)
  library(edgeR)
  library(limma)
})

# --- 2. Get Arguments ---
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 01a_run_omnibus_test.R [config_path] [output_csv_path]")
}
config_path <- args[1]
output_csv_path <- args[2]

# --- 3. Load Config and Data ---
config <- yaml.load_file(config_path)
counts <- read.csv(here(config$count_data_path), row.names = 1, check.names = FALSE)
meta <- read.csv(here(config$metadata_path), row.names = 1)

# Ensure sample names match between count data and metadata
# counts may contain more samples than metadata (shared counts file across subgroups)
count_samples <- colnames(counts)
meta_samples <- rownames(meta)

missing_in_counts <- meta_samples[!meta_samples %in% count_samples]
if (length(missing_in_counts) > 0) {
  stop(paste("Metadata samples not found in count data:", paste(missing_in_counts, collapse=", ")))
}

# Subset counts to only the samples present in metadata
counts <- counts[, meta_samples, drop = FALSE]
meta <- meta[meta_samples, , drop = FALSE]

cat(paste("Loaded", nrow(counts), "genes and", ncol(counts), "samples\n"))

# 그룹 변수 factor로 변환
group_var <- config$de_analysis$group_variable
meta[[group_var]] <- as.factor(meta[[group_var]])

# 디자인 공식
design_formula <- as.formula(config$de_analysis$design_formula)

# --- 4. Run Omnibus Test based on method ---
dge_method <- config$de_analysis$method
cat(paste("Running Omnibus test using method:", dge_method, "\n"))

if (dge_method == "DESeq2") {
  # DESeq2: Likelihood Ratio Test (LRT)
  # 'reduced' 모델은 그룹 변수만 제거한 모델입니다.
  # Convert design formula to string, remove group variable, then convert back to formula
  design_str <- paste(as.character(design_formula)[2])  # Get right side of formula
  reduced_str <- gsub(paste0("\\+?\\s*", group_var, "\\s*\\+?"), "", design_str)
  reduced_str <- gsub("^\\s*\\+\\s*|\\s*\\+\\s*$", "", reduced_str)  # Clean up leading/trailing +
  
  # If reduced formula is empty, use intercept-only model
  if (reduced_str == "" || grepl("^\\s*$", reduced_str)) {
    reduced_formula <- as.formula("~ 1")
  } else {
    reduced_formula <- as.formula(paste("~", reduced_str))
  }
  
  cat(paste("Full formula:", deparse(design_formula), "\n"))
  cat(paste("Reduced formula:", deparse(reduced_formula), "\n"))
  
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = design_formula)
  dds <- DESeq(dds, test = "LRT", reduced = reduced_formula)
  res <- results(dds)
  res_df <- as.data.frame(res[order(res$padj), ])

} else if (dge_method == "edgeR") {
  # edgeR: Quasi-Likelihood F-test
  design_matrix <- model.matrix(design_formula, data = meta)
  dge <- DGEList(counts = counts)
  keep <- filterByExpr(dge, design_matrix)
  dge <- dge[keep, , keep.lib.sizes=FALSE]
  dge <- calcNormFactors(dge)
  dge <- estimateDisp(dge, design_matrix)
  fit <- glmQLFit(dge, design_matrix)
  
  # 모든 그룹 계수(coefficients)에 대해 F-test 수행
  coef_indices <- (ncol(fit$design) - nlevels(meta[[group_var]]) + 2):ncol(fit$design)
  qlf <- glmQLFTest(fit, coef = coef_indices)
  res <- topTags(qlf, n = Inf)$table
  res_df <- as.data.frame(res)
  
} else if (dge_method == "limma-voom") {
  # limma: F-test
  design_matrix <- model.matrix(design_formula, data = meta)
  dge <- DGEList(counts = counts)
  keep <- filterByExpr(dge, design_matrix)
  dge <- dge[keep, , keep.lib.sizes=FALSE]
  dge <- calcNormFactors(dge)
  v <- voom(dge, design_matrix, plot = FALSE)
  fit <- lmFit(v, design_matrix)
  fit <- eBayes(fit)

  # 모든 그룹 계수에 대해 F-test 수행
  coef_indices <- (ncol(fit$design) - nlevels(meta[[group_var]]) + 2):ncol(fit$design)
  res <- topTable(fit, coef = coef_indices, number = Inf, sort.by = "F")
  res_df <- as.data.frame(res)

} else if (dge_method == "limma") {
  # plain limma: 마이크로어레이 등 이미 정규화된 log2 강도 데이터 전용.
  # count 기반(DESeq2/edgeR/limma-voom)과 달리 DGEList/voom(라이브러리 크기
  # 정규화)이 필요 없음 — 정규화는 prep 단계(예: normalizeBetweenArrays)에서
  # 이미 끝난 상태라고 가정하고 입력 행렬을 그대로 사용.
  design_matrix <- model.matrix(design_formula, data = meta)
  fit <- lmFit(as.matrix(counts), design_matrix)
  fit <- eBayes(fit)

  # 모든 그룹 계수에 대해 F-test 수행
  coef_indices <- (ncol(fit$design) - nlevels(meta[[group_var]]) + 2):ncol(fit$design)
  res <- topTable(fit, coef = coef_indices, number = Inf, sort.by = "F")
  res_df <- as.data.frame(res)

} else {
  stop("Invalid DGE method.")
}

# --- 5. Standardize stat/pvalue/padj column & Save Results ---
# DESeq2 LRT: already has 'stat'/'pvalue'/'padj'. edgeR/limma: 'F'/'PValue' 또는
# 'P.Value'/'FDR' 또는 'adj.P.Val' 컬럼명을 downstream(10_run_coexpression_modules.R
# 등)이 공통으로 기대하는 이름으로 통일 — 01b_run_pairwise_de.R과 동일한 표준화.
if (!"stat" %in% colnames(res_df) && "F" %in% colnames(res_df)) {
  colnames(res_df)[colnames(res_df) == "F"] <- "stat"
}
if (!"pvalue" %in% colnames(res_df)) {
  pcol <- intersect(c("PValue", "P.Value"), colnames(res_df))
  if (length(pcol) > 0) colnames(res_df)[colnames(res_df) == pcol[1]] <- "pvalue"
}
if (!"padj" %in% colnames(res_df)) {
  qcol <- intersect(c("FDR", "adj.P.Val"), colnames(res_df))
  if (length(qcol) > 0) colnames(res_df)[colnames(res_df) == qcol[1]] <- "padj"
}
write.csv(res_df, output_csv_path, row.names = TRUE)
cat(paste("Omnibus test results saved to:", output_csv_path, "\n"))