---
request: "kyg_mouse_tg_rnaseq_inputs_from_wgs_followup"
status: delivered  # open | partial | delivered | resolved | superseded
date: "2026-11-02"
version: "r1.0"
follows: "kyg_mouse_tg_rnaseq_inputs_from_wgs r1.0 (delivered 2026-11-02, DELIVERY_NOTES_rna_inputs_r1.0.md)"
delivered:
  - "2026-kyg-mouse-wgs_rna_inputs_followup_r1.0.tar.gz (R1-R4, 2026-11-02; DELIVERY_NOTES_rna_inputs_followup_r1.0.md)"
derived: []
superseded_by: []
---

# Follow-up Request: missing inputs for RNA Files 1, 2 and 4 (from the WGS side)

**Target**: WGS pipeline -- TG-6102 HiFi WGS results (`construct_features` r2.7, phased small variants, 2026-10-27 strain-origin scan, hap2 assembly)
**From**: RNA-seq pipeline, for `kyg_mouse_tg_rnaseq_animal_genotype_request.md` r1.1
**Destination**: `raw_data/2026-kyg-mouse-wgs/<bundle>/` on the RNA side (`inputs/data.csv`, `metadata/metadata.yaml`, a `DELIVERY_NOTES` entry) -- the same layout as `rna_inputs_r1.0`

---

## 0. 받은 것 확인 (rna_inputs r1.0)

세 번들(W1 `tg6102_chr8_het_nonb6_sites`, W2 `tg6102_rna_join_references`, W3 `wgs_sample_sex`)을 받았고, RNA 쪽에서 아래와 같이 확인했다. **문제 없음**, 수정 요청 없음.

- md5: 8개 파일 모두 `metadata.yaml`과 일치.
- W1: `sites.vcf.gz` 188,322개 레코드 = `data.csv` 188,322행 (1:1, GT 일치, 중복 없음). REF는 GRCm39 chr8과 188,322/188,322 일치. 핵심 유전자 위치 수가 노트와 일치(*Naf1* 130, *Npy1r* 1, *Npy5r* 2, *Nat1* 0; *Tktl2*/*Tma16*/*Marchf1* 엑손 17/17/10). PS 66472766에서 non-B6가 HP2인 위치 1,481/1,482, PS 67170889에서 642/642.
- W2: J-b 발췌 5001-7563이 카세트 FASTA와 같음(2,563/2,563). 모든 요소 경계가 GRCm39와 일치(J-a BAC 조각 633 bp 안에 내부 SNV 1개, 경계 ±20 bp는 정확). J-a 접합 바로 다음 염기가 원래 chr6와 다름(마이크로호몰로지 없음).
- W3: 확인함. 참고로 RNA-seq 동물 6마리는 발현 기반으로 모두 **수컷**이다(`kyg-mouse-tg-transcriptome/sample_sex`). WGS 동물(모두 암컷)과는 다른 동물이라는 전제와 맞는다.

W2는 그대로 RNA 정렬 참조에 넣었다. 우리는 GRCm39 + 카세트 + 벡터 + `joins.fa`에 아래 R4의 cDNA 접합 서열을 더한 참조로 STAR 2.7.10b 재정렬을 시작했다.

---

## 1. 요청 항목

| 순위 | 항목 | 막힌 RNA 파일 | 필요한 이유 |
|---|---|---|---|
| 1 | R1 `construct_features` r2.7 | File 1 | 카세트 안 구간 좌표 (`target_start/end`) |
| 1 | R2 `tg6102_chr8_donor_blocks` | File 2 | `in_donor_block` 열의 정의 |
| 2 | R3 `tg6102_nat1_mgp_sites` | File 2 (*Nat1*) | 요청서가 *Nat1* 포함을 요구함; W1에는 *Nat1* 위치 없음 |
| 3 | R4 hap2 서열 확인 (*Aldh1l1* 엑손 1) | File 4 | 이쪽에서 만든 cDNA 접합 서열의 근거 |

### R1: `construct_features` r2.7 -- 카세트 구간 좌표

- **무엇**: `2026-kyg-mouse-wgs_r2.7.tar.gz`의 `construct_features/` 전체(특히 `inputs/data.csv`와 ERRATUM의 loxP 행). rna_inputs r1.0 노트가 권한 대로 이 폴더를 RNA 쪽으로 가져오려 하는데, RNA 쪽에 r2.7 tarball이 없다.
- **필요한 행**: `cassette` 좌표계(1-2563)의 `Cre`, `ERT2`, `rabbit_beta_globin_pA`, Kozak/링커, loxP 등 카세트 안 모든 요소, 그리고 벡터(8,815 bp) 안 요소 구분이 있으면 그것도.
- **형식**: r2.7 그대로면 된다. 새로 만들 필요 없음.

### R2: `tg6102_chr8_donor_blocks` -- 공여자 분절의 블록 단위 정의

- **문제**: RNA File 2는 `in_donor_block` 열을 요구하는데, W1에는 그 정의가 없다. W1의 이형접합 non-B6 위치는 47-110 Mb 거의 전체에 퍼져 있다. 위치가 거의 없는 구간(1 Mb당 < 20개)은 64-65, 82-83, 94, 104-106 Mb, 그리고 노트의 67.60-68.45 Mb뿐이다. W1에는 위상 블록이 105개 있다. 그래서 "공여자 분절"이 다음 중 무엇인지 RNA 쪽에서 정할 수 없다.
  - (a) 이식 위치를 포함하는 블록(PS 67170889)과 이웃 블록(PS 66472766)만
  - (b) strain-origin 스캔에서 같은 공여자 계통(DBA/2J, C3H/HeJ, FVB/NJ 일치, 129S1 배제)으로 판정된 연속 구간 전체
  - (c) 다른 정의
- **요청**: 2026-10-27 strain-origin 스캔의 판정을 블록 단위 표로 달라.
- **열**: `phase_set, start, end, n_sites, nonb6_hp, block_class, matching_strains, excluded_strains, linked_to_transgene_block, evidence`
  - `block_class`: `donor` | `non_donor_het` (이형접합이지만 공여자 계통과 맞지 않음) | `homozygous_gap` | `unclassified`
  - `linked_to_transgene_block`: PS 67170889와 읽기로 이어지는지(`reads`), 계통 일치로만 추정했는지(`strain_match`), 아니면 `no`
  - 위상 블록이 아닌 동형접합 구간(예: 67.60-68.45 Mb)도 `phase_set = NA`, `block_class = homozygous_gap` 행으로 넣어 달라.
- **용도**: RNA 쪽은 이 표로 W1의 각 위치에 `in_donor_block`을 붙인다. `nonb6_hp`는 W1의 `hp_of_alt`와 `nonb6_allele`로 계산하고, R2의 `nonb6_hp`와 대조해 확인한다.

### R3: `tg6102_nat1_mgp_sites` -- *Nat1*에서 공여자 후보 계통이 B6와 다른 위치 (선택)

- **이유**: W1 노트에 따르면 TG-6102는 *Nat1*에서 동형접합이라 W1에 위치가 없다. 그래도 MGP에는 후보 공여자 계통이 B6NJ와 다른 위치가 7개 있다. RNA 동물이 *Nat1*까지 공여자 분절을 지니는지는 이 7개 위치로 볼 수 있다. 요청서 File 2는 *Nat1*을 음성 대조("밖")로 빠짐없이 내라고 한다.
- **요청**: `strain_origin_TG-6102_chr8_MGP_2026-10-27.csv`에서 *Nat1*(chr8:67,933,573-67,944,756) 행. 가능하면 같은 기준으로 67.60-68.45 Mb 전체를 달라.
- **열**: `chrom, pos, ref, alt, b6nj_allele, donor_candidate_alleles (DBA_2J;C3H_HeJ;FVB_NJ), tg6102_genotype, gene_name, feature`
- **형식**: CSV + 같은 위치의 sites-only VCF(bgzip+tbi)면 그대로 allele counting에 쓴다.

### R4: hap2에서 *Aldh1l1* 엑손 1 서열 확인 (선택)

- **문제**: *Aldh1l1* 정규 전사체(vM34 Ensembl_canonical)는 엑손 1(chr6:90,527,771-90,527,952)에서 시작해 엑손 2(90,534,184-)로 splice된다. ATG 앞 5′UTR은 엑손 2에서 23 bp뿐이다. W2의 J-b 발췌 왼쪽 끝은 chr6:90,528,975이라 엑손 1을 담지 않는다. 그래서 성숙 mRNA의 "엑손 1 → 23 bp → Cre" 읽기는 J-b 발췌에 제대로 정렬되지 않는다.
- **RNA 쪽 조치(이미 함)**: GRCm39 엑손 1(182 bp) + 엑손 2 5′UTR(23 bp) + 카세트(2,563 bp)를 이어 cDNA 접합 contig `J-b5_cDNA_Aldh1l1_ex1_ex2UTR_CreERT2`를 만들어 참조에 넣었다. 엑손 1 서열은 **GRCm39**에서 왔고 hap2에서 오지 않았다.
- **요청 (둘 중 하나)**:
  - (a) hap2 `h2tg000021l`(BAC 사본 쪽)에서 chr6:90,527,771-90,527,952에 해당하는 서열이 GRCm39와 같은지 확인. 다르면 차이(위치·염기) 목록을 달라.
  - (b) J-b 발췌를 왼쪽으로 늘린 판(엑손 1과 그 앞 ≥ 500 bp 포함, 즉 왼쪽 ≥ 7.3 kb)을 W2 r1.1로 달라. W2 노트가 말한 excerpt 1-272의 ~232 bp 결실도 그 판에서 위치를 적어 달라.
- (a)로 "같음"이면 RNA 쪽 cDNA contig를 그대로 쓴다.

---

## 2. 이 요청이 바꾸지 않는 것

- W1·W2·W3 r1.0은 그대로 쓴다. 수정 요청 없음.
- J-a 끝 좌표(chr6:90,620,797, 45 bp 조각, BAC 조각 633 bp)는 W2를 기준으로 쓴다. `locus_architecture` 다음 개정 때 반영되면 알려 달라.

## 3. 일정

- R1·R2가 오면 RNA File 1·2를 바로 낸다(재정렬은 진행 중).
- R3·R4는 없어도 File 2·4를 낼 수 있다. 그 경우 노트에 "*Nat1* 위치 없음", "엑손 1은 GRCm39 서열"이라고 적는다.
