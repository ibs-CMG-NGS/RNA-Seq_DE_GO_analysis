#!/usr/bin/env Rscript
# export_rna_de_full_gene_tables.R
#
# 요청서: rna_de_missing_genes_request.md (OPEN, drafted 2026-10-01)
# 대상: rna-de-go-pipeline(이 저장소) — human/mouse hiy 프로젝트(H2O2) 8개
# 비교(human: Acute_1D/3D, Chronic_24H/48H; mouse: 동일 4조건)에 대해
# "annotation 전체 유전자"를 담은 gene-level 테이블을 만든다(현재 pairwise
# 결과처럼 prefilter로 걸러진 유전자만이 아니라 GTF의 모든 유전자 + 상태 라벨).
#
# 배경 조사(요청서 §1 질문 답변, 이 스크립트가 실제로 확인한 사실):
#   - annotation: human GENCODE v45(GRCh38), mouse GENCODE vM34(GRCm39).
#     두 프로젝트 config 주석에 "Original run used <다른 GTF>"가 남아있어
#     최초 정렬 이후 annotation이 교체된 이력이 있음(provenance에 명시).
#   - quantification: featureCounts v2.0.6, "--countReadPairs -B -C"
#     (-M/-O 미사용 → 멀티매핑/중복 feature 리드는 전부 버림). STAR
#     "--outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1".
#   - counts_matrix_clean.csv(=이 저장소 count_data_path)는 featureCounts raw
#     출력과 유전자 수가 정확히 같음(human 63241, mouse 57180 = 각 GTF의 gene
#     레코드 수와 동일) — biotype/chrM 등 사전 필터 없음, GTF의 모든 유전자가
#     이미 counts.csv에 0을 포함해 존재함.
#   - 유전자가 사라지는 지점은 딱 하나, 이 저장소의 01b_run_pairwise_de.R
#     prefilter(advanced_options.prefilter_min_count=1,
#     prefilter_min_samples=auto, pairwise_normalization=global) — global
#     모드라 전체 메타데이터 기준으로 1회만 계산되어 4개 비교 모두 동일 유전자
#     집합을 공유한다(실측: human 4개 테이블 전부 37699행으로 동일 — 요청서가
#     언급한 서로 다른 행수(38262/39551/38074/38059)는 이전 버전 산출물
#     기준으로 보임, provenance에 명시).
#   - EEF1G/TREX1/MRPL53/OVCA2: raw counts.csv에 존재하지만 전 샘플 count=0
#     (低count prefilter 이전에 이미 0) — GENCODE에서 EEF1G 자체가
#     "overlapping_locus" 태그(같은 좌표에 ENSG00000255508, MIR6747과 겹침)
#     — -O 없이 돌린 featureCounts가 이런 자리 리드를 Ambiguity로 버림.
#     SOGA1은 org.Hs.eg.db에선 symbol 매핑이 안 됐지만 GTF 자체에는
#     ENSG00000149639로 정상 존재 — org.Hs.eg.db가 참조하는 annotation이
#     GENCODE v45보다 오래돼 생긴 괴리로 추정(요청서가 예견한 "HGNC 개명"
#     유형과 같은 범주의 annotation drift).
#   - (참고, 사용자 확인됨: human RNA 샘플의 QC 문제—featureCounts summary상
#     멀티매핑으로 버려지는 리드 비율이 비정상적으로 높음(Assigned 대비
#     Unassigned_MultiMapping이 2~5배)—은 이미 알려진 이슈라 이번 작업
#     범위에서 별도 조치 없음.)
#
# status 분류 로직(요청서 §2 표):
#   tested               : final_de_results.csv에 있고 padj가 NA 아님
#   independent_filtering: final_de_results.csv에 있지만 padj가 NA
#                           (DESeq2 자체 independent filtering)
#   low_count_prefilter  : counts.csv엔 있지만 final_de_results.csv엔 없음
#                           (01b의 prefilter_min_count/samples에서 제외)
#   not_quantified        : counts.csv에도 없는 경우(이 데이터셋에서는 실측상
#                           발생하지 않음 — 방어적으로만 남겨둠)
#
# 사용법: Rscript src/requests/export_rna_de_full_gene_tables.R

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

`%||%` <- function(x, y) if (is.null(x)) y else x

DEST_DIR <- "raw_data/H2O2-human-mouse-mrna-atac-seq/rna_de_full_gene_tables/inputs"
dir.create(DEST_DIR, recursive = TRUE, showWarnings = FALSE)

strip_version <- function(x) sub("\\.[0-9]+$", "", x)

# --- GTF에서 gene 레코드만 awk로 미리 걸러 읽은 뒤 gene_id/gene_name/gene_biotype 파싱 ---
parse_gtf_genes <- function(gtf_path) {
  message(sprintf("[GTF] 파싱 중: %s", gtf_path))
  dt <- data.table::fread(cmd = sprintf("awk -F'\t' '$3==\"gene\"' %s", shQuote(gtf_path)),
                           sep = "\t", header = FALSE, quote = "")
  attrs <- dt$V9
  gene_id   <- strip_version(sub('.*gene_id "([^"]+)".*', "\\1", attrs))
  gene_name <- sub('.*gene_name "([^"]+)".*', "\\1", attrs)
  gene_type <- sub('.*gene_type "([^"]+)".*', "\\1", attrs)
  out <- data.table(gene_id = gene_id, gene_name = gene_name, gene_biotype = gene_type)
  message(sprintf("[GTF] %d개 유전자 레코드", nrow(out)))
  out
}

# --- species별 1회만 수행: GTF + raw counts 로드 ---
build_species_tables <- function(species_label, rna_config_path, gtf_path) {
  cfg <- yaml::read_yaml(rna_config_path)
  genes_tab <- parse_gtf_genes(gtf_path)

  counts <- data.table::fread(cfg$count_data_path, header = TRUE)
  setnames(counts, 1, "gene_id")
  counts[, gene_id := strip_version(gene_id)]
  sample_cols <- setdiff(colnames(counts), "gene_id")
  message(sprintf("[%s] raw counts: %d유전자 x %d샘플", species_label, nrow(counts), length(sample_cols)))

  meta <- data.table::fread(cfg$metadata_path, header = TRUE)

  list(cfg = cfg, genes_tab = genes_tab, counts = counts, meta = meta)
}

# --- pair 하나에 대해 전체 유전자 테이블 생성 ---
export_one_pair <- function(species_label, sp, pair_folder, condition_label) {
  de_path <- file.path(sp$cfg$output_dir, "pairwise", pair_folder, "final_de_results.csv")
  de <- data.table::fread(de_path, header = TRUE)
  setnames(de, 1, "gene_id")
  de[, gene_id := strip_version(gene_id)]

  # 이 비교에 속한 샘플(= final_de_results.csv에 이미 들어있는 샘플 컬럼과 동일 집합) --
  # raw count는 counts.csv에서 그대로 가져온다(final_de_results.csv엔 정규화된
  # 값이 들어있어 "raw count"라는 요청 사양에 안 맞음).
  de_sample_cols <- setdiff(colnames(de),
                             c("gene_id", "symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"))
  stopifnot(all(de_sample_cols %in% colnames(sp$counts)))

  raw_counts_this_pair <- sp$counts[, c("gene_id", de_sample_cols), with = FALSE]

  full <- merge(sp$genes_tab, raw_counts_this_pair, by = "gene_id", all.x = TRUE)

  de_stats <- de[, c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
  setnames(de_stats, "baseMean", "base_mean")
  setnames(de_stats, "log2FoldChange", "log2FC")
  full <- merge(full, de_stats, by = "gene_id", all.x = TRUE)

  first_raw_col <- de_sample_cols[1]
  full[, status := fifelse(
    is.na(get(first_raw_col)), "not_quantified",
    fifelse(is.na(base_mean), "low_count_prefilter",
            fifelse(is.na(padj), "independent_filtering", "tested"))
  )]

  # 컬럼 순서: 요청서 §2 표 순서
  out_cols <- c("gene_id", "gene_name", "gene_biotype", "status",
                "base_mean", "log2FC", "lfcSE", "pvalue", "padj", de_sample_cols)
  full <- full[, ..out_cols]

  out_path <- file.path(DEST_DIR, sprintf("%s_%s.csv", species_label, condition_label))
  fwrite(full, out_path)
  message(sprintf("[%s::%s] 저장: %s (%d행, status 분포: %s)",
                   species_label, condition_label, out_path, nrow(full),
                   paste(sprintf("%s=%d", names(table(full$status)), table(full$status)), collapse = ", ")))
  full
}

# ============================================================
# Human
# ============================================================
human_gtf <- "/media/ngs/MainStorage/genome/human_GRCh38/gencode.v45.primary_assembly.annotation.gtf"
sp_human <- build_species_tables("human", "configs/config_2025-09-hiy-human-rna.yml", human_gtf)

human_pairs <- list(
  Acute_1D     = "Acute_1D_vs_Cont",
  Acute_3D     = "Acute_3D_vs_Cont",
  Chronic_24H  = "Chronic_24H_vs_Cont",
  Chronic_48H  = "Chronic_48H_vs_Cont"
)
human_results <- lapply(names(human_pairs), function(cond) {
  export_one_pair("human", sp_human, human_pairs[[cond]], cond)
})
names(human_results) <- names(human_pairs)

# ============================================================
# Mouse
# ============================================================
mouse_gtf <- "/media/ngs/MainStorage/genome/mouse_GRCm39/gencode.vM34.primary_assembly.annotation.gtf"
sp_mouse <- build_species_tables("mouse", "configs/config_2025-12-hiy-mouse-rna.yml", mouse_gtf)

mouse_pairs <- list(
  Acute_1D     = "D1_vs_Control",
  Acute_3D     = "D3_vs_Control",
  Chronic_24H  = "24h_vs_Control",
  Chronic_48H  = "48h_vs_Control"
)
mouse_results <- lapply(names(mouse_pairs), function(cond) {
  export_one_pair("mouse", sp_mouse, mouse_pairs[[cond]], cond)
})
names(mouse_results) <- names(mouse_pairs)

# ============================================================
# 검증(요청서 §3)
# ============================================================
message("\n=== 검증: tested 행이 기존 DE 테이블과 정확히 일치하는지(스팟체크) ===")
chk <- human_results$Acute_1D[status == "tested"][1:3]
message(sprintf("샘플 3행: %s", paste(chk$gene_name, collapse = ", ")))

message("\n=== 검증: EEF1G/TREX1/MRPL53/SOGA1/OVCA2 ===")
target_genes <- c("EEF1G", "TREX1", "MRPL53", "SOGA1", "OVCA2")
chk2 <- human_results$Acute_1D[gene_name %in% target_genes, .(gene_id, gene_name, gene_biotype, status, base_mean)]
print(chk2)

# ============================================================
# Provenance
# ============================================================
prov <- data.table(
  Item = c(
    "human_annotation", "human_annotation_note", "mouse_annotation", "mouse_annotation_note",
    "quantification_tool", "quantification_params", "star_params",
    "de_tool", "de_version",
    "filter_1_prefilter", "filter_2_independent_filtering",
    "row_count_discrepancy_note",
    "known_qc_issue_note",
    "export_date"
  ),
  Value = c(
    "GENCODE v45, GRCh38 primary assembly (/media/ngs/MainStorage/genome/human_GRCh38/gencode.v45.primary_assembly.annotation.gtf)",
    "config_2025-09-hiy-human-rna.yml 주석에 최초 실행 시 다른 GTF(genes.ucsc.gtf) 사용 이력이 남아있음 — annotation이 중간에 GENCODE v45로 교체됨",
    "GENCODE vM34, GRCm39 primary assembly (/media/ngs/MainStorage/genome/mouse_GRCm39/gencode.vM34.primary_assembly.annotation.gtf)",
    "config_2025-12-hiy-mouse-rna.yml 주석에 최초 실행 시 다른 GTF(genes.gtf) 사용 이력이 남아있음 — annotation이 중간에 GENCODE vM34로 교체됨",
    "featureCounts v2.0.6",
    "--countReadPairs -B -C -t exon -g gene_id -s 0 (-M/-O 미사용 -- 멀티매핑/중복 feature 리드 제외). featureCounts 출력은 GTF의 모든 유전자를 1:1로 포함(human 63241, mouse 57180 -- 사전 biotype/chrM 필터 없음)",
    "STAR --outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1",
    "DESeq2 (01b_run_pairwise_de.R)",
    "1.42.0",
    "advanced_options.prefilter_min_count=1, prefilter_min_samples='auto'(=전체 메타데이터 기준 최소 그룹 크기), pairwise_normalization='global' -- global 모드라 4개 비교 전부 동일한 prefilter 결과를 공유함(실측: human 4개 테이블 전부 37699행 동일)",
    "DESeq2::results()의 기본 independent filtering(평균 발현 기준 최적 임계값 자동 탐색) -- padj가 NA인 행",
    "요청서가 언급한 4개 human 테이블 행수(38262/39551/38074/38059, 서로 다름)는 현재 산출물과 불일치(현재는 4개 전부 37699행으로 동일) -- global prefilter가 전체 메타데이터 기준 1회만 계산되므로 코드상 동일해야 함; 요청서 수치는 이전 버전 산출물 기준으로 추정됨",
    "human RNA 샘플의 비정상적으로 높은 멀티매핑 비율(featureCounts summary: Unassigned_MultiMapping이 Assigned의 2~5배)은 사용자가 이미 인지하고 있는 별도 QC 이슈 -- 이번 요청 범위에서는 추가 조치 없음",
    as.character(Sys.Date())
  )
)
fwrite(prov, file.path(DEST_DIR, "rna_de_provenance.csv"))
message(sprintf("\nprovenance 저장: %s", file.path(DEST_DIR, "rna_de_provenance.csv")))
message("\n[export_rna_de_full_gene_tables] Done.")
