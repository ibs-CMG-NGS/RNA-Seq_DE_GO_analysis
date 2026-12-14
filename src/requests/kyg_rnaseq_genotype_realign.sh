#!/usr/bin/env bash
# kyg_rnaseq_genotype_realign.sh
#
# 요청서: kyg_mouse_tg_rnaseq_animal_genotype_request.md (r1.1), Files 1-4
# 원래 BAM은 건드리지 않는다(읽기 전용 원칙). 같은 trimmed FASTQ를 확장 참조
# (kyg_rnaseq_genotype_build_ref.sh)에 다시 정렬한다.
#
# 원래 정렬과의 차이
#   + 참조: GRCm39 + TG-6102 카세트/벡터/W2 발췌/cDNA 접합 contig (경쟁 정렬)
#   + --outSAMunmapped Within        : 비매핑 읽기 보존 (File 1 점검용)
#   + --waspOutputMode SAMtag        : W1 이형접합 SNV에 대한 WASP 태그 (File 2)
#   + --outSAMattributes ... vA vG vW : WASP 태그 출력
#   = --outFilterMultimapNmax 20, paired-end, 정렬 BAM: 원래와 같음
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
BIN=/home/ngs/program/miniforge3/envs/rna-seq-pipeline/bin
IDX=/media/ngs/MainStorage/genome/mouse_GRCm39_TG6102_construct/Star_Index
FQ=/media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-07-kmj-mouse-rna/intermediate/trimmed
OUT=/media/ngs/MainStorage/ygkim/2025/01_RESULTS/2025-09-kyg-mouse-rna-genotype
W1=$REPO/raw_data/2026-kyg-mouse-wgs/tg6102_chr8_het_nonb6_sites/inputs/sites.vcf.gz
SAMPLES=${SAMPLES:-"A-WT-01 A-WT-02 A-WT-03 A-TG-01 A-TG-02 A-TG-03"}
mkdir -p "$OUT"

VCF=$OUT/wasp_tg6102_chr8_het_sites.vcf
[ -s "$VCF" ] || zcat "$W1" > "$VCF"

for s in $SAMPLES; do
  d=$OUT/$s
  if [ -s "$d/Aligned.sortedByCoord.out.bam.bai" ]; then echo "skip $s"; continue; fi
  mkdir -p "$d"
  "$BIN/STAR" --runThreadN 16 --genomeDir "$IDX" \
    --readFilesIn "$FQ/${s}_1.fastq.gz" "$FQ/${s}_2.fastq.gz" --readFilesCommand zcat \
    --outFileNamePrefix "$d/" \
    --outSAMtype BAM SortedByCoordinate --limitBAMsortRAM 20000000000 \
    --outSAMunmapped Within \
    --outFilterMultimapNmax 20 \
    --outSAMattributes NH HI AS nM NM MD vA vG vW \
    --waspOutputMode SAMtag --varVCFfile "$VCF"
  "$BIN/samtools" index -@ 8 "$d/Aligned.sortedByCoord.out.bam"
  echo "done $s $(date)"
done
