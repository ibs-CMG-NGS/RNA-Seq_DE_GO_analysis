---
request: "kyg_mouse_tg_rnaseq_animal_genotype"
status: delivered  # open | partial | delivered | resolved | superseded
date: "2026-11-02"
version: "r1.1"       # r1.1: WGS-side inputs split out to kyg_mouse_tg_rnaseq_inputs_from_wgs_request.md
delivered:
  - "raw_data/kyg-mouse-tg-transcriptome/transgene_reads (File 1, 2026-11-02)"
  - "raw_data/kyg-mouse-tg-transcriptome/donor_allele_counts (File 2, 2026-11-02; + gene_summary.csv, cis_candidates.csv)"
  - "raw_data/kyg-mouse-tg-transcriptome/slc41a3_join_reads (File 3, 2026-11-02)"
  - "raw_data/kyg-mouse-tg-transcriptome/aldh1l1_cre_join_reads (File 4, 2026-11-02)"
  - "raw_data/kyg-mouse-tg-transcriptome/sample_sex (File 5, 2026-11-02)"
  - "raw_data/kyg-mouse-tg-transcriptome/DELIVERY_NOTES.md (2026-11-02 entries)"
derived: []
superseded_by: []
---

# Analysis Request: genotype and structure of the RNA-seq animals, read from their own RNA-seq data (Aldh1l1-CreERT2)

**Target**: RNA-seq pipeline -- the RNA-seq BAMs (`/media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-07-kmj-rna-raw/{sample}/rna-seq/final_outputs/bam/aligned.sorted.bam`) and FASTQs
**Depends on**: the WGS-pipeline request [`kyg_mouse_tg_rnaseq_inputs_from_wgs_request.md`](kyg_mouse_tg_rnaseq_inputs_from_wgs_request.md) -- W1 (site list) for File 2, W2 (join references) for Files 3-4. Files 1 and 5 can start now with the delivered construct FASTAs (`raw_data/2026-kyg-mouse-wgs/construct_features/inputs/`).
**Consumer**: the manuscript Discussion paragraph on the one-animal design (`docs/manuscripts/kyg-mouse-tg/outline_results.md`, D-lim) and Main Figures 7-8; possibly a supplementary panel
**Samples**: RNA-seq `A-WT-01`, `A-WT-02`, `A-WT-03` (WT) and `A-TG-01`, `A-TG-02`, `A-TG-03` (Aldh1l1-CreERT2)
**Reference**: GRCm39, GENCODE vM34 (as in `tg6102_bulk_rnaseq_validation_request.md`)
**Destination**: `raw_data/kyg-mouse-tg-transcriptome/<bundle>/` (one bundle per file: `inputs/data.csv`, `metadata/metadata.yaml`, a `DELIVERY_NOTES` entry)

---

## 0. 목적과 원칙

**왜 필요한가.** 각 계통의 구조(접합부, 어레이, 공여자 계통 분절)는 **한 마리**의 HiFi WGS에서 읽었다(풀링 없음). Main Figures 7-8의 RNA-seq과 Western blot은 **다른 동물**에서 얻었고, 그 동물들의 gDNA는 남아 있지 않다. 그래서 지금 원고는 "RNA-seq 동물도 시퀀싱한 동물과 같은 구조를 가진다"는 가정 위에서 구조(Fig 3, S1)와 발현(Fig 7-8)을 잇는다. 이 요청은 그 가정을 **RNA-seq 동물 자신의 RNA-seq 읽기로** 시험하려는 것이다.

**RNA로 볼 수 있는 것과 없는 것.**
- 볼 수 있다: 전사되는 서열 -- CreERT2 카세트, 공여자 분절 안 발현 유전자의 대립유전자, 전사가 지나가는 구조 접합(*Slc41a3* 인트론 9 절단, *Aldh1l1* 5′UTR-CreERT2).
- 볼 수 없다: 전사되지 않는 유전자 간 접합(chr8 J1, J2), 어레이 사본 수(발현량은 사본 수가 아니다). 이것들은 gDNA 분석(`kyg-mouse-tg-genotyping-assays`의 PCR·qPCR 설계)으로 남는다.

**원칙.**
1. BAM은 읽기 전용. 새 정렬이 필요하면 그 명령과 버전을 기록한다.
2. 판정(있음/없음)만이 아니라 **읽기 수**를 준다. 문턱으로 걸러 낸 행도 지우지 말고 표시한다.
3. WT 세 샘플을 같은 방식으로 함께 낸다. 각 항목의 음성 대조다.
4. 기대와 다른 결과(예: WT에서 Cre 읽기, TG 한 마리만 다른 패턴)는 그대로 내고 노트에 적는다. 이것이 이 요청이 찾는 정보다.
5. 매핑 품질, 염기 품질, 중복 처리, 다중 매핑 처리 기준을 각 파일 메타데이터에 적는다.

---

## 1. 우선순위

| 순위 | 파일 | 답하는 질문 |
|---|---|---|
| 1 | File 1 `transgene_reads` | 각 RNA-seq 동물의 유전형이 맞는가 (TG는 CreERT2 전사체, WT는 없음) |
| 1 | File 2 `donor_allele_counts` | RNA-seq 동물도 chr8 공여자(non-B6) 분절을 지니는가; *Npy1r* 감소가 공여자 대립유전자의 cis 효과일 수 있는가 |
| 2 | File 3 `slc41a3_join_reads` | Fig 8의 인트론 9 절단 구조가 RNA-seq 동물에도 있는가 (절단 지점을 넘는 키메라 전사체) |
| 2 | File 4 `aldh1l1_cre_join_reads` | *Aldh1l1* 프로모터에서 CreERT2로 이어지는 녹인 전사체가 있는가 |
| 3 | File 5 `sample_sex` | RNA-seq 동물(및 선택적으로 WGS 동물)의 성별 -- Methods에 지금 "unknown"인 항목 |

---

## 2. 납품 파일

### File 1: `transgene_reads` -- 샘플별 이식유전자 유래 읽기 수

- **방법**: CreERT2는 GRCm39에 없고(Cre는 파지 서열, ERT2는 사람 *ESR1*) 일부 읽기는 마우스 *Esr1*에 잘못 붙을 수 있다. GRCm39 + `TG-6102_CreERT2_cassette_as_inserted.fa` + `TG-6102_BAC_vector_as_integrated.fa`를 합친 참조에 경쟁 정렬하거나, 비매핑 읽기와 *Esr1* 매핑 읽기를 카세트·벡터에 다시 정렬한다. 쓴 방식을 적는다.
- **열**: `sample_id, group, target, target_start, target_end, reads, reads_per_million, mapq_min, method`
  - `target`: `Cre`, `ERT2`, `rabbit_beta_globin_pA`, `BAC_vector` (카세트 좌표는 `construct_features`의 `cassette` 행)
- **기대**: TG > 0, WT ≈ 0. ERT2 구간의 WT 읽기는 *Esr1* 교차 매핑일 수 있으니 따로 보인다.

### File 2: `donor_allele_counts` -- 공여자 분절 SNV의 샘플별 대립유전자 읽기 수

- **부위**: WGS 요청 W1(`tg6102_chr8_het_nonb6_sites`)의 위치 전부 -- TG-6102 chr8 47-110 Mb의 이형접합 non-B6 SNV, 위상 블록 표지 포함. *Naf1*, *Npy1r*, *Npy5r*(공여자 분절 안), *Nat1*(밖)은 빠짐없이.
- **방법**: 각 RNA-seq BAM에서 위치별 REF/ALT 읽기 수(GATK ASEReadCounter 또는 `samtools mpileup`; 품질 기준 명시). 참조 편향(ALT 읽기가 덜 매핑되는 현상)을 줄이려면 WASP 필터를 쓰고, 못 쓰면 그렇다고 적는다.
- **열 (위치 × 샘플)**: `chrom, pos, ref, alt, gene_name, feature, phase_set, nonb6_hp, nonb6_allele, in_donor_block, sample_id, group, ref_reads, alt_reads, depth`
  - `nonb6_allele`: non-B6가 REF인지 ALT인지 (MGP 기준)
- **유전자 요약 (선택)**: `gene_name, sample_id, group, n_sites, nonb6_reads, b6_reads, nonb6_fraction`
- **기대와 해석**:
  - TG 세 마리에서 non-B6 비율이 약 0.5 -> RNA-seq 동물도 공여자 분절을 이형접합으로 지닌다.
  - WT 세 마리에서 non-B6 ≈ 0 -> WT 콜로니에는 이 분절이 없다.
  - *Npy1r*처럼 TG에서 0.5에서 일관되게 벗어나는 유전자 -> 공여자 대립유전자의 cis 발현 차이 후보. Fig 7의 *Npy1r* 감소를 이식 효과와 계통 배경 효과로 나누는 근거가 된다.
- **주의**: 발현이 낮은 유전자는 깊이가 부족할 수 있다. 깊이 0인 행도 그대로 낸다.

### File 3: `slc41a3_join_reads` -- *Slc41a3* 인트론 9 절단 지점을 넘는 RNA 읽기

- **배경**: `locus_architecture`(hap2 contig `h2tg000021l`)에서 프로모터를 가진 *Slc41a3* 사본은 chr6:90,620,806(인트론 9)에서 끊기고 어레이의 이웃 요소로 이어진다. 이 사본에서 시작한 전사가 절단 지점을 지나면, 인트론 9 서열과 이웃 요소가 이어진 키메라 읽기가 생긴다.
- **방법**: WGS 요청 W2의 발췌 서열(J-a)에 RNA-seq 읽기를 splice-aware로 다시 정렬하거나, GRCm39 BAM에서 chr6:90,620,806 부근의 soft-clip·split 읽기를 모아 잘린 부분이 W2의 이웃 요소와 맞는지 확인한다. 접합 좌표는 W2의 `join_pos_in_excerpt`를 쓴다.
- **열**: `sample_id, group, join_id, contig, contig_join_pos, partner_element, spanning_reads, split_reads, softclip_reads, example_read_names`
- **기대**: TG > 0, WT = 0. TG에서 0이어도 구조가 없다는 뜻은 아니다(그 앞에서 전사가 끝나거나 분해될 수 있다). 그렇게 해석한다고 노트에 적는다.

### File 4: `aldh1l1_cre_join_reads` -- *Aldh1l1* 5′UTR에서 CreERT2로 이어지는 읽기

- **배경**: 카세트는 *Aldh1l1* ATG 자리의 chr6:90,534,207-90,534,279(73 bp)를 대신한다(`construct_features`). BAC 사본의 *Aldh1l1* 프로모터에서 시작한 전사체는 5′UTR에서 카세트 Kozak 링커·Cre로 이어진다.
- **방법**: File 3과 같은 방식으로 W2의 발췌 서열(J-b)에 정렬하고, 5′ 접합(UTR→카세트)과 3′ 접합(카세트 polyA→BAC)을 넘는 읽기를 센다.
- **열**: `sample_id, group, join_id (5prime|3prime), spanning_reads, split_reads, example_read_names`
- **기대**: TG > 0, WT = 0. File 1과 함께, 그 동물이 이 녹인 구조를 가진 TG임을 보인다.

### File 5: `sample_sex` -- 발현 기반 성별

- **RNA-seq 동물**: *Xist*와 chrY 유전자(*Ddx3y*, *Eif2s3y*, *Kdm5d*, *Uty*)의 샘플별 정규화 발현과 판정.
  - 열: `sample_id, group, xist_cpm, chrY_cpm_sum, inferred_sex`
- **WGS 동물**: WGS 요청 W3(`wgs_sample_sex`)에서 따로 낸다.
- **용도**: Methods에 "unknown"으로 둔 성별을 데이터 근거로 채운다. 나이와 세대는 여전히 unknown이다.

---

## 3. 이 요청이 답하지 않는 것

- chr8 J1·J2 접합, BAC 어레이의 사본 수와 순서, Gfap-CreERT2·Gfap-GFP의 구조. 이것들은 gDNA가 있는 동물에서 `kyg-mouse-tg-genotyping-assays`의 PCR·qPCR 설계로 시험한다. 시퀀싱한 동물의 gDNA가 양성 대조와 사본 수 보정 기준이다.
- Western blot 동물. 그 동물들의 꼬리·귀 genotyping DNA나 남은 조직이 있는지는 실험실에서 따로 확인한다.

## 4. 분석팀에 묻는 것

1. RNA-seq FASTQ가 남아 있는가 (경쟁 정렬이나 재정렬에 필요할 수 있다).
2. WASP나 그에 준하는 참조 편향 보정을 쓸 수 있는가.
3. File 2-4의 입력(W1, W2)은 WGS 요청에서 온다. 형식이 RNA 쪽 도구에 맞지 않으면 알려 달라.
