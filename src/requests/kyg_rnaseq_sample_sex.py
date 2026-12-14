#!/usr/bin/env python3
# kyg_rnaseq_sample_sex.py
#
# 요청서: kyg_mouse_tg_rnaseq_animal_genotype_request.md (r1.1, 2026-11-02)
#         File 5 `sample_sex` -- 발현 기반 성별 (RNA-seq 동물)
# 대상:   2026-07-kmj-mouse-rna (Aldh1l1-CreERT2 TG vs WT, cortex bulk RNA-seq, n=3:3)
#
# 방법
#   1차 근거 (data.csv): 파이프라인의 featureCounts gene-level 행렬
#     (v2.0.6, -p --countReadPairs -B -C -s 2 -t exon -g gene_id, GENCODE vM34).
#     CPM = gene count / featureCounts Assigned 총합 * 1e6.
#     MAPQ 필터 없음(featureCounts 기본: 다중 매핑 읽기 제외 = -M 미사용),
#     중복 제거 없음.
#   교차 확인 (gene_level.csv): 납품 BAM(final_outputs)에서 samtools view -c
#     -q 255 -f 0x42 -F 0xF04 (고유 매핑, proper pair의 read1만 = fragment 단위,
#     secondary/supplementary/QC-fail/duplicate-flag 제외) 로 유전자 전 구간
#     (인트론 포함, 가닥 무시) fragment 수와 chrY 전체 fragment 수.
#   판정 규칙 (CPM 기준, featureCounts):
#     male   : xist_cpm < 2   and chrY_cpm_sum >= 10
#     female : xist_cpm >= 10 and chrY_cpm_sum < 1
#     그 외   : ambiguous (예: XXY, 샘플 혼입, 낮은 깊이)
#
# 출력
#   raw_data/kyg-mouse-tg-transcriptome/sample_sex/
#     inputs/data.csv, inputs/gene_level.csv, metadata/metadata.yaml
#
# 사용법
#   /home/ngs/program/miniforge3/envs/rna-seq-pipeline/bin/python \
#       src/requests/kyg_rnaseq_sample_sex.py

import datetime
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import yaml

ROOT = "/media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-07-kmj-mouse-rna"
COUNTS = os.path.join(ROOT, "project_summary", "counts", "counts_matrix.txt")
BAM = os.path.join(ROOT, "{s}", "rna-seq", "final_outputs", "bam", "aligned.sorted.bam")
GTF = "/media/ngs/MainStorage/genome/mouse_GRCm39/gencode.vM34.primary_assembly.annotation.gtf"
SAMTOOLS = "/home/ngs/program/miniforge3/envs/rna-seq-pipeline/bin/samtools"
SAMPLES = ["A-WT-01", "A-WT-02", "A-WT-03", "A-TG-01", "A-TG-02", "A-TG-03"]
GROUP = {s: ("TG" if "-TG-" in s else "WT") for s in SAMPLES}
XIST = "Xist"
CHRY_GENES = ["Ddx3y", "Eif2s3y", "Kdm5d", "Uty"]
SAM_FLAGS = ["-q", "255", "-f", "0x42", "-F", "0xF04"]
OUT = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..",
    "raw_data", "kyg-mouse-tg-transcriptome", "sample_sex",
)
THRESH = {"male": {"xist_cpm_lt": 2, "chrY_cpm_sum_ge": 10},
          "female": {"xist_cpm_ge": 10, "chrY_cpm_sum_lt": 1}}


def gene_coords():
    want = set([XIST] + CHRY_GENES)
    rows = {}
    with open(GTF) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "gene":
                continue
            attr = dict(
                (kv.strip().split(" ", 1)[0], kv.strip().split(" ", 1)[1].strip('"'))
                for kv in f[8].split(";") if kv.strip()
            )
            if attr["gene_name"] in want:
                rows[attr["gene_name"]] = dict(
                    gene_id=attr["gene_id"], chrom=f[0], start=int(f[3]), end=int(f[4]))
    missing = want - set(rows)
    if missing:
        raise SystemExit(f"GTF에 없는 유전자: {missing}")
    return rows


def read_featurecounts():
    fc = pd.read_csv(COUNTS, sep="\t", comment="#")
    rename = {}
    for c in fc.columns[6:]:
        rename[c] = next(s for s in SAMPLES if f"/{s}/" in c)
    fc = fc.rename(columns=rename).set_index("Geneid")[SAMPLES]
    summ = pd.read_csv(COUNTS + ".summary", sep="\t").set_index("Status")
    summ.columns = [next(s for s in SAMPLES if f"/{s}/" in c) for c in summ.columns]
    return fc, summ.loc["Assigned", SAMPLES]


def sam_count(bam, region=None):
    cmd = [SAMTOOLS, "view", "-c", *SAM_FLAGS, bam] + ([region] if region else [])
    return int(subprocess.check_output(cmd).strip())


def bam_counts(coords):
    jobs = {}
    with ThreadPoolExecutor(max_workers=12) as ex:
        for s in SAMPLES:
            b = BAM.format(s=s)
            jobs[(s, "__total__")] = ex.submit(sam_count, b)
            jobs[(s, "__chrY__")] = ex.submit(sam_count, b, "chrY")
            for g, c in coords.items():
                jobs[(s, g)] = ex.submit(sam_count, b, f"{c['chrom']}:{c['start']}-{c['end']}")
        return {k: v.result() for k, v in jobs.items()}


def call_sex(xist, ysum):
    if xist < THRESH["male"]["xist_cpm_lt"] and ysum >= THRESH["male"]["chrY_cpm_sum_ge"]:
        return "male"
    if xist >= THRESH["female"]["xist_cpm_ge"] and ysum < THRESH["female"]["chrY_cpm_sum_lt"]:
        return "female"
    return "ambiguous"


def main():
    coords = gene_coords()
    fc, assigned = read_featurecounts()
    bc = bam_counts(coords)

    long_rows, out_rows = [], []
    for s in SAMPLES:
        tot_uniq = bc[(s, "__total__")]
        for g in [XIST] + CHRY_GENES:
            c = coords[g]
            n = int(fc.loc[c["gene_id"], s])
            nb = bc[(s, g)]
            long_rows.append(dict(
                sample_id=s, group=GROUP[s], gene_name=g, gene_id=c["gene_id"],
                locus=f"{c['chrom']}:{c['start']}-{c['end']}",
                fc_read_pairs=n, fc_assigned_total=int(assigned[s]),
                fc_cpm=round(n / assigned[s] * 1e6, 4),
                bam_uniq_fragments=nb, bam_uniq_total=tot_uniq,
                bam_uniq_cpm=round(nb / tot_uniq * 1e6, 4)))
        sub = [r for r in long_rows if r["sample_id"] == s]
        xist = next(r["fc_cpm"] for r in sub if r["gene_name"] == XIST)
        ysum = round(sum(r["fc_cpm"] for r in sub if r["gene_name"] in CHRY_GENES), 4)
        long_rows.append(dict(
            sample_id=s, group=GROUP[s], gene_name="chrY_all", gene_id="",
            locus="chrY", fc_read_pairs="", fc_assigned_total="", fc_cpm="",
            bam_uniq_fragments=bc[(s, "__chrY__")], bam_uniq_total=tot_uniq,
            bam_uniq_cpm=round(bc[(s, "__chrY__")] / tot_uniq * 1e6, 4)))
        out_rows.append(dict(sample_id=s, group=GROUP[s], xist_cpm=xist,
                             chrY_cpm_sum=ysum, inferred_sex=call_sex(xist, ysum)))

    os.makedirs(os.path.join(OUT, "inputs"), exist_ok=True)
    os.makedirs(os.path.join(OUT, "metadata"), exist_ok=True)
    pd.DataFrame(out_rows).to_csv(os.path.join(OUT, "inputs", "data.csv"), index=False)
    pd.DataFrame(long_rows).to_csv(os.path.join(OUT, "inputs", "gene_level.csv"), index=False)

    sam_ver = subprocess.check_output([SAMTOOLS, "--version"]).decode().splitlines()[0]
    meta = {
        "request": "kyg_mouse_tg_rnaseq_animal_genotype_request.md#file-5-sample_sex",
        "request_version": "r1.1",
        "bundle": "sample_sex",
        "generated": datetime.date.today().isoformat(),
        "script": "src/requests/kyg_rnaseq_sample_sex.py",
        "project": "2026-07-kmj-mouse-rna",
        "samples": {s: GROUP[s] for s in SAMPLES},
        "genome": "GRCm39", "annotation": "GENCODE vM34", "gtf": GTF,
        "genes": {g: {**coords[g]} for g in [XIST] + CHRY_GENES},
        "primary_quantification": {
            "file": "inputs/data.csv",
            "source": COUNTS,
            "tool": "featureCounts v2.0.6 (pipeline output, not re-run)",
            "params": "-p --countReadPairs -B -C -s 2 -t exon -g gene_id",
            "unit": "read pairs (fragments) on exons, reverse-stranded",
            "normalization": "CPM = count / featureCounts Assigned total * 1e6",
            "mapq": "no explicit MAPQ filter; multi-mapping reads not counted (no -M)",
            "base_quality": "not filtered at counting step (reads were Cutadapt-trimmed)",
            "duplicates": "not removed",
            "multimapping": "STAR --outFilterMultimapNmax 20; featureCounts excludes multi-mappers",
            "chrY_cpm_sum": "sum of fc CPM over " + ", ".join(CHRY_GENES),
        },
        "crosscheck": {
            "file": "inputs/gene_level.csv (bam_* columns)",
            "bam": BAM.replace("{s}", "{sample}"),
            "tool": sam_ver,
            "command": "samtools view -c " + " ".join(SAM_FLAGS) + " <bam> <gene locus|chrY>",
            "unit": "fragments (read1 of proper pairs), MAPQ 255 = STAR unique, whole gene span incl. introns, strand-agnostic",
            "normalization": "per million unique fragments genome-wide (same flags)",
            "note": "Xist locus count here includes intronic and antisense (Tsix) reads, so bam_uniq_cpm for Xist is higher than fc_cpm",
        },
        "decision_rule": THRESH,
        "aligner": "STAR 2.7.10b, GRCm39 Star_Index (pipeline 1.0.0)",
    }
    with open(os.path.join(OUT, "metadata", "metadata.yaml"), "w") as fh:
        yaml.safe_dump(meta, fh, sort_keys=False, allow_unicode=True)
    print(pd.DataFrame(out_rows).to_string(index=False))


if __name__ == "__main__":
    main()
