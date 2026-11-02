#!/usr/bin/env bash
# kyg_rnaseq_genotype_build_ref.sh
#
# 요청서: kyg_mouse_tg_rnaseq_animal_genotype_request.md (r1.1), Files 1-4
# 입력:   raw_data/2026-kyg-mouse-wgs/tg6102_rna_join_references (W2, r1.0)
#
# 확장 참조 = GRCm39 primary assembly
#           + TG-6102_CreERT2_cassette_as_inserted   (2,563 bp)  -- File 1
#           + TG-6102_BAC_vector_as_integrated       (8,815 bp)  -- File 1
#           + J-a_Slc41a3_intron9_cut                (10,000 bp) -- File 3 (W2)
#           + J-b_Aldh1l1_CreERT2_knockin            (12,563 bp) -- File 4 (W2)
#           + J-b5_cDNA_Aldh1l1_ex1_ex2UTR_CreERT2   (이쪽에서 만든 서열)
#               = GRCm39 chr6:90,527,771-90,527,952 (Aldh1l1 엑손 1, vM34 canonical)
#               + chr6:90,534,184-90,534,206 (엑손 2의 ATG 앞 5'UTR 23 bp)
#               + cassette 1-2563
#             W2 J-b 발췌(왼쪽 끝 90,528,975)에는 엑손 1이 없어서, 성숙 mRNA의
#             엑손1->엑손2(23 bp)->Cre 읽기를 정렬하려고 넣는다. 엑손 1 서열은
#             GRCm39에서 가져왔다(hap2 서열이 아님).
# 인덱스: 원래 Star_Index와 같은 GTF(vM34), sjdbOverhang 149. STAR 2.7.10b.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/../.." && pwd)
W2=$REPO/raw_data/2026-kyg-mouse-wgs/tg6102_rna_join_references/inputs
G=/media/ngs/MainStorage/genome/mouse_GRCm39
OUT=/media/ngs/MainStorage/genome/mouse_GRCm39_TG6102_construct
BIN=/home/ngs/program/miniforge3/envs/rna-seq-pipeline/bin
mkdir -p "$OUT"
EXTRA=$OUT/TG6102_extra_contigs.fa

{
  # 헤더는 첫 단어만 남긴다 (STAR contig 이름)
  for f in TG-6102_CreERT2_cassette_as_inserted.fa TG-6102_BAC_vector_as_integrated.fa joins.fa; do
    sed -E 's/^>([^ ]+).*/>\1/' "$W2/$f"
  done
  echo ">J-b5_cDNA_Aldh1l1_ex1_ex2UTR_CreERT2"
  ( "$BIN/samtools" faidx "$G/GRCm39.primary_assembly.genome.fa" chr6:90527771-90527952 chr6:90534184-90534206 | grep -v '^>' | tr -d '\n'
    grep -v '^>' "$W2/TG-6102_CreERT2_cassette_as_inserted.fa" | tr -d '\n' ) | fold -w 60
  echo
} > "$EXTRA"
"$BIN/samtools" faidx "$EXTRA"
cut -f1,2 "$EXTRA.fai"

cat "$G/GRCm39.primary_assembly.genome.fa" "$EXTRA" > "$OUT/GRCm39_plus_TG6102.fa"
"$BIN/samtools" faidx "$OUT/GRCm39_plus_TG6102.fa"
md5sum "$EXTRA" > "$OUT/TG6102_extra_contigs.fa.md5"

mkdir -p "$OUT/Star_Index"
"$BIN/STAR" --runMode genomeGenerate --runThreadN 16 \
  --genomeDir "$OUT/Star_Index" \
  --genomeFastaFiles "$OUT/GRCm39_plus_TG6102.fa" \
  --sjdbGTFfile "$G/gencode.vM34.primary_assembly.annotation.gtf" \
  --sjdbOverhang 149 \
  --outFileNamePrefix "$OUT/"
echo "done: $OUT/Star_Index"
