---
request: "kyg_mouse_tg_rnaseq_read_tracks"
status: delivered  # open | partial | delivered | resolved | superseded
date: "2026-11-02"
version: "r1.0"
follows: "kyg_mouse_tg_rnaseq_animal_genotype r1.2 (Files 1-5 delivered 2026-11-02, kyg-mouse-tg-transcriptome/DELIVERY_NOTES.md)"
delivered:
  - "raw_data/kyg-mouse-tg-transcriptome/construct_alignments (T1 + T5, 2026-11-02)"
  - "raw_data/kyg-mouse-tg-transcriptome/construct_contig_features (T4, 2026-11-02)"
  - "raw_data/kyg-mouse-tg-transcriptome/join_read_blocks (T3, 2026-11-02)"
  - "raw_data/kyg-mouse-tg-transcriptome/DELIVERY_NOTES.md (read tracks entry)"
  # where the delivery landed: raw_data/ files or folders (globs allowed)
derived: []
superseded_by: []
---

# Follow-up Request: read-level alignments on the construct and join contigs (to draw Supplementary Figure S5a as read tracks)

**Target**: RNA-seq pipeline -- the re-alignment of `kyg_mouse_tg_rnaseq_animal_genotype` r1.2 (`/media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-11-kyg-tg-rnaseq-genotype/<sample>/`, STAR 2.7.10b, GRCm39 + 5 TG-6102 contigs)
**Consumer**: Supplementary Figure S5 panel a (`kyg-paper-supp-fig5-rnaseq-animal-genotype`), now a count matrix; to be redrawn as coverage and read tracks
**Samples**: `A-WT-01`, `A-WT-02`, `A-WT-03` (WT), `A-TG-01`, `A-TG-02`, `A-TG-03` (Aldh1l1-CreERT2)
**Destination**: `raw_data/kyg-mouse-tg-transcriptome/<bundle>/` (`inputs/`, `metadata/metadata.yaml`, a `DELIVERY_NOTES` entry) -- the same layout as Files 1-5

---

## 0. 목적

Files 1-5를 받았고, 그 결과로 Supplementary Figure S5를 만들었다. 패널 a는 지금 동물 × 구간(Cre, ERT2, pA, BAC vector, 접합 4개)의 **계수 행렬**이다. 이것을 읽기가 실제로 어디에 놓이는지 보이는 **트랙**으로 바꾸려 한다.

- **a1, 구조체 coverage**: *Aldh1l1* exon 1 → exon 2 leader → Cre → ERT2 → pA → BAC 모식도 아래에 6마리의 coverage 트랙. Tg는 카세트 전체에 읽기가 깔리고 pA에서 끊기며, WT는 평평하다.
- **a2, 접합 읽기**: *Aldh1l1*→Cre 접합(Tg당 17-24개)과 *Slc41a3* J-a/J-a2(A-TG-01의 읽기)를 읽기 하나하나 그린다. split 읽기는 정렬 블록을 선으로 잇는다.

지금 번들에는 계수와 예시 read 이름만 있어 이 그림을 그릴 수 없다. **새 분석은 필요 없다**: 이미 만든 재정렬 BAM에서 해당 contig 부분만 잘라 주면 된다. 숫자(계수)는 Files 1, 3, 4가 계속 출처이고, 이 요청의 파일은 그 계수와 같은 읽기를 그리기 위한 것이다.

**원칙** (Files 1-5와 같다)
1. 원래 BAM과 재정렬 BAM은 읽기 전용. 자르는 명령과 버전을 기록한다.
2. WT 세 마리도 같은 방식으로 낸다. WT의 카세트 읽기(Cre 3-6개, index hopping 추정)도 지우지 않는다.
3. Files 1, 3, 4의 계수와 이 파일에서 다시 센 값이 다르면 노트에 적는다.

---

## 1. 요청 항목

| 순위 | 항목 | 그리는 것 | 비고 |
|---|---|---|---|
| 1 | T1 `construct_alignments` -- BAM slice | a1, a2 모두 | 받으면 T2, T3는 이쪽에서 만든다 |
| 1 | T4 `construct_contig_features` -- contig 위 요소 좌표 | 모식도 | T1, T2/T3 어느 쪽이든 필요 |
| 2 | T2 `construct_coverage` -- bigWig | a1 | T1을 줄 수 없을 때의 대안 |
| 2 | T3 `join_read_blocks` -- 읽기 블록 표 | a2 | T1을 줄 수 없을 때의 대안 |
| 3 | T5 내재 *Aldh1l1* 구간 slice | 대조 트랙 | 선택 |

**T1 + T4가 1안이다.** BAM을 옮기기 어렵다면 **T2 + T3 + T4**(2안)로 대신한다.

---

## 2. 납품 파일

### T1: `construct_alignments` -- 동물별 BAM slice (1안)

- **범위**: 재정렬 BAM에서 TG-6102 contig 5개에 정렬된 읽기 전부.
  - `TG-6102_CreERT2_cassette_as_inserted` (2,563 bp)
  - `TG-6102_BAC_vector_as_integrated` (8,815 bp)
  - `J-a_Slc41a3_intron9_cut` (10,000 bp)
  - `J-b_Aldh1l1_CreERT2_knockin` (12,563 bp)
  - `J-b5_cDNA_Aldh1l1_ex1_ex2UTR_CreERT2`
- **포함**: secondary 정렬 포함(File 1의 "construct-only" 판정에 NH가 필요하다). 짝(mate)이 다른 곳에 정렬된 경우 그 짝의 레코드도 포함(`samtools view -P` 또는 read 이름으로 다시 모으기; 쓴 방식을 적는다).
- **태그 유지**: `NH`, `HI`, `nM`, `vW`(있으면), `XS`, 그리고 duplicate flag. 라이브러리는 reverse-stranded라고 이해한다(`sample_sex` metadata). 다르면 알려 달라.
- **형식**: `inputs/<sample_id>.construct.bam` + `.bai`, 헤더는 원래 BAM 그대로(@PG 포함). 참조 FASTA 5개 contig와 `.fai`도 함께(`inputs/construct_contigs.fa`).
- **크기 예상**: Tg 한 마리당 수백 fragment라 파일은 MB 단위다.
- **metadata**: 자른 명령, samtools 버전, 각 파일의 md5와 레코드 수.

### T4: `construct_contig_features` -- contig 위 요소 좌표 (1안·2안 공통)

- 각 contig 위 요소의 1-based 좌표. 모식도와 트랙의 x축 라벨을 여기서 읽는다.
- **열**: `contig, feature, start, end, strand, source_coord, note`
  - `source_coord`: GRCm39 좌표(있으면), 예: `chr6:90,527,771-90,527,952`
- **최소한 넣을 요소**:
  - cDNA contig: *Aldh1l1* exon 1(1-182), exon 2 5′UTR(183-205), 카세트 시작(206), 그리고 그 안의 Cre, ERT2, pA
  - J-b: 왼쪽 chr6(1-5000), 카세트(5001-7563; 안의 Kozak/링커, Cre, ERT2, pA), 오른쪽 BAC *Aldh1l1*(7564-12563)
  - J-a: *Slc41a3* 인트론 9까지(…-5000), 45 bp 조각(5001-5045), BAC 조각(5046-…), 그 너머; 가까운 *Slc41a3* 엑손이 발췌 안에 있으면 그것도
  - 카세트, 벡터: `construct_features` r2.7과 같은 요소(카세트 좌표 1-2563)

### T2: `construct_coverage` -- 동물별·가닥별 coverage (2안)

- 5개 contig 위의 per-base coverage, 동물별, 가닥별(contig의 + = 센스).
- **두 가지 읽기 집합**:
  - `construct_only`: File 1의 판정과 같은 읽기(NH가 construct contig에만 있는 fragment). 그림의 주 트랙.
  - `all`: contig에 정렬된 모든 읽기(GRCm39와 함께 맞는 읽기 포함). 비교용.
- **형식**: `inputs/tracks/<sample_id>.<set>.<plus|minus>.bw`, 값은 raw depth. 정규화용으로 샘플별 입력 read pair 수를 metadata에 적는다(File 1의 `input_read_pairs`와 같으면 그렇다고).
- duplicate 처리(포함/제외)를 적는다.

### T3: `join_read_blocks` -- 접합 읽기의 정렬 블록 (2안)

- Files 3, 4에서 접합을 넘는 것으로 센 읽기 전부. 행 하나 = 정렬 블록 하나.
- **열**: `sample_id, group, join_id, read_name, mate, contig, block_index, block_start, block_end, strand, cigar, mapq, nh, is_duplicate, counted_as`
  - `join_id`: `5prime`, `3prime`, `J-a`, `J-a2`
  - `counted_as`: `spanning`, `split`, `softclip`, `exon1_to_cre` 중 해당하는 것(여러 개면 `;`로)
  - 짝이 접합을 넘지 않더라도 짝의 블록도 넣는다(`mate`로 구분).
- **확인**: 이 표에서 다시 센 수가 File 3·4의 계수와 같아야 한다. A-TG-01의 J-a/J-a2 split 읽기가 두 접합에 함께 세어진 것(노트 File 3)은 같은 `read_name`으로 드러나면 된다.

### T5 (선택): 내재 *Aldh1l1* 구간 slice

- 원래 GRCm39 BAM(또는 재정렬 BAM)에서 chr6:90,52x,xxx-90,54x,xxx, 내재 *Aldh1l1*의 exon 1-3을 덮는 구간. 1안이면 BAM slice, 2안이면 같은 규칙의 bigWig.
- **용도**: 6마리 모두에 있는 내재 *Aldh1l1* 발현을 대조 트랙으로 둔다. WT가 평평한 카세트 트랙이 "발현이 낮아서"가 아니라 "카세트가 없어서"임을 같은 그림에서 보인다.

---

## 3. 이 요청이 답하지 않는 것

- 새로운 유전형이나 구조. 이 파일은 Files 1, 3, 4가 이미 센 읽기를 그리기 위한 것이다. chr8 J1·J2 접합, 어레이 사본 수와 순서는 여전히 RNA로 볼 수 없다.
- 숫자의 출처를 바꾸지 않는다. 범례의 계수는 계속 Files 1, 3, 4에서 온다.

## 4. 분석팀에 묻는 것

1. 재정렬 BAM을 이 저장소로 옮길 수 있는가(T1). 어렵다면 2안(T2, T3)으로 간다.
2. 라이브러리 가닥 방향이 reverse-stranded가 맞는가. 이 contig 위의 안티센스 읽기가 있으면 노트에 적어 달라.
3. 접합 읽기 수가 적은 J-a/J-a2(A-TG-01만)와 3′ 접합(전원 0)에 대해, 접합 가까이 오지만 넘지 않는 읽기가 있으면 T3에 `counted_as = near`로 넣어도 좋다(접합 ±150 bp 안에서 끝나는 읽기). 그리지는 않을 수 있지만 0의 맥락이 된다.
