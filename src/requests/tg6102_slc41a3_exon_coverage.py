#!/usr/bin/env python3
# tg6102_slc41a3_exon_coverage.py
#
# 요청서: docs/data_contracts/tg6102_bulk_rnaseq_validation_request.md
#         (File 3, OPEN/PENDING, 2026-10-23 r1.1)
# 대상: 2026-07-kmj-mouse-rna (TG-6102 vs WT, cortex bulk RNA-seq, n=3:3)
#
# 목적
#   Slc41a3 유전자좌(GRCm39)의 11개 coding exon에 대해 샘플별 평균 리드 깊이를
#   계산하고, TG/WT 깊이 비율을 exon 단위로 납품한다. 가설은 BAC 승객 유전자가
#   exon 1~9만 포함하는 절단형 전사체이므로 exon 1~9는 TG에서 상승(>1)하고
#   exon 10~11은 내재성 이배체 카피만 남아 WT와 동등(=1)하다는 것이다.
#
# 입력
#   - BAM: /media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-07-kmj-mouse-rna/
#          {sample}/rna-seq/final_outputs/bam/aligned.sorted.bam (+ .bai)
#     * intermediate/aligned/ 아래 STAR 원본 BAM과 동일 크기/동일 내용이며,
#       final_outputs 쪽에 BAM index(.bai)가 함께 있어 이쪽을 사용한다.
#   - GTF: /media/ngs/MainStorage/genome/mouse_GRCm39/
#          gencode.vM34.primary_assembly.annotation.gtf
#   - canonical transcript: ENSMUST00000044019.16 (Slc41a3-202, 11 exons)
#
# 방법
#   samtools depth -a -b <11-exon BED> 로 exon 내 모든 base(0 포함)의 depth를
#   얻고, exon 길이로 나눠 mean depth를 계산한다. 그룹 평균은 3개 샘플의 산술
#   평균이다. 라이브러리 크기 보정은 별도 provenance 파일에 per-million 값으로
#   함께 기록한다(data.csv의 mean_depth는 요청서 사양대로 raw depth).
#
# 출력
#   raw_data/kyg-mouse-tg-transcriptome/slc41a3_exon_coverage/inputs/
#     - data.csv          : 요청서 §2 File 3 컬럼 사양 (7 columns)
#     - exon_definitions.bed
#     - provenance.tsv    : library size, 샘플별 depth, CPM-normalized depth
#
# 사용법
#   python3 src/requests/tg6102_slc41a3_exon_coverage.py
#   (선택) --bigwig  : BigWig 트랙도 생성 (bamCoverage 필요)

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

GTF = (
    "/media/ngs/MainStorage/genome/mouse_GRCm39/"
    "gencode.vM34.primary_assembly.annotation.gtf"
)
TRANSCRIPT_ID = "ENSMUST00000044019.16"
BAM_ROOT = (
    "/media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-07-kmj-mouse-rna"
)
BAM_TEMPLATE = os.path.join(
    BAM_ROOT, "{sample}", "rna-seq", "final_outputs", "bam", "aligned.sorted.bam"
)
SAMPLES = [
    ("A-WT-01", "WT"),
    ("A-WT-02", "WT"),
    ("A-WT-03", "WT"),
    ("A-TG-01", "TG"),
    ("A-TG-02", "TG"),
    ("A-TG-03", "TG"),
]
DEST_DIR = "raw_data/kyg-mouse-tg-transcriptome/slc41a3_exon_coverage/inputs"
BIGWIG_REGION = "chr6:90581707:90623394"


def find_tool(name):
    path = shutil.which(name)
    if path:
        return path
    # 이 저장소의 다른 분석 스크립트들이 쓰는 conda env를 fallback으로 사용
    for env in ("rna-seq-pipeline", "atac-seq-pipeline"):
        cand = os.path.expanduser(
            f"~/program/miniforge3/envs/{env}/bin/{name}"
        )
        if os.path.exists(cand):
            return cand
    sys.exit(f"ERROR: {name} not found in PATH or known conda envs")


def parse_exons():
    exons = []
    with open(GTF) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] != "exon" or TRANSCRIPT_ID not in f[8]:
                continue
            m = re.search(r"exon_number (\d+)", f[8])
            if not m:
                continue
            exons.append(
                {
                    "exon_number": int(m.group(1)),
                    "chrom": f[0],
                    "start": int(f[3]),
                    "end": int(f[4]),
                    "strand": f[6],
                }
            )
    exons.sort(key=lambda x: x["exon_number"])
    if len(exons) != 11:
        sys.exit(f"ERROR: expected 11 exons, found {len(exons)}")
    if exons[0]["chrom"] != "chr6":
        sys.exit(f"ERROR: unexpected chrom {exons[0]['chrom']}")
    return exons


def write_bed(exons, path):
    with open(path, "w") as fh:
        for e in exons:
            fh.write(
                f"{e['chrom']}\t{e['start'] - 1}\t{e['end']}\t"
                f"Exon_{e['exon_number']:02d}\t0\t{e['strand']}\n"
            )


def library_sizes(samtools, bam):
    out = subprocess.run(
        [samtools, "idxstats", bam], check=True, capture_output=True, text=True
    ).stdout
    mapped = 0
    for line in out.rstrip("\n").split("\n"):
        f = line.split("\t")
        if f[0] != "*":
            mapped += int(f[2])
    return mapped


def mean_depth_by_exon(samtools, bam, bed):
    with tempfile.NamedTemporaryFile(suffix=".depth", delete=False) as tmp:
        tmp_path = tmp.name
    try:
        with open(tmp_path, "w") as fh:
            subprocess.run(
                [samtools, "depth", "-a", "-b", bed, bam],
                check=True,
                stdout=fh,
            )
        depths = {}
        with open(tmp_path) as fh:
            for line in fh:
                c, p, d = line.split()
                depths[(c, int(p))] = int(d)
    finally:
        os.unlink(tmp_path)
    return depths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bigwig", action="store_true", help="also emit BigWig tracks")
    args = ap.parse_args()

    samtools = find_tool("samtools")
    exons = parse_exons()
    os.makedirs(os.path.join(DEST_DIR, "tracks"), exist_ok=True)
    bed_path = os.path.join(DEST_DIR, "exon_definitions.bed")
    write_bed(exons, bed_path)

    per_sample = {}
    for sample, group in SAMPLES:
        bam = BAM_TEMPLATE.format(sample=sample)
        if not os.path.exists(bam):
            sys.exit(f"ERROR: BAM not found: {bam}")
        if not os.path.exists(bam + ".bai"):
            sys.exit(f"ERROR: BAM index not found: {bam}.bai")
        print(f"[depth] {sample} ({group})", flush=True)
        lib = library_sizes(samtools, bam)
        depths = mean_depth_by_exon(samtools, bam, bed_path)
        means = {}
        for e in exons:
            eid = f"Exon_{e['exon_number']:02d}"
            length = e["end"] - e["start"] + 1
            total = sum(
                depths.get((e["chrom"], p), 0)
                for p in range(e["start"], e["end"] + 1)
            )
            means[eid] = total / length
        per_sample[sample] = {"group": group, "lib": lib, "means": means}

    rows = []
    for e in exons:
        eid = f"Exon_{e['exon_number']:02d}"
        wt = [per_sample[s]["means"][eid] for s, g in SAMPLES if g == "WT"]
        tg = [per_sample[s]["means"][eid] for s, g in SAMPLES if g == "TG"]
        mean_wt = sum(wt) / len(wt)
        mean_tg = sum(tg) / len(tg)
        region_type = (
            "5_prime_truncated" if e["exon_number"] <= 9 else "3_prime_intact_loss"
        )
        rows.append(
            {
                "exon_id": eid,
                "chrom": e["chrom"],
                "start": e["start"],
                "end": e["end"],
                "region_type": region_type,
                "mean_depth_WT": round(mean_wt, 4),
                "mean_depth_TG": round(mean_tg, 4),
                "depth_ratio": round(mean_tg / mean_wt, 4) if mean_wt else "",
            }
        )

    cols = [
        "exon_id",
        "chrom",
        "start",
        "end",
        "region_type",
        "mean_depth_WT",
        "mean_depth_TG",
        "depth_ratio",
    ]
    data_path = os.path.join(DEST_DIR, "data.csv")
    with open(data_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"[write] {data_path}")

    prov_path = os.path.join(DEST_DIR, "provenance.tsv")
    with open(prov_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "sample_id",
                "condition",
                "library_mapped_reads",
                "exon_id",
                "exon_length",
                "mean_depth_raw",
                "mean_depth_cpm",
            ]
        )
        for sample, group in SAMPLES:
            lib = per_sample[sample]["lib"]
            for e in exons:
                eid = f"Exon_{e['exon_number']:02d}"
                length = e["end"] - e["start"] + 1
                raw = per_sample[sample]["means"][eid]
                w.writerow(
                    [
                        sample,
                        group,
                        lib,
                        eid,
                        length,
                        f"{raw:.6f}",
                        f"{raw * 1e6 / lib:.6f}",
                    ]
                )
    print(f"[write] {prov_path}")

    samtools_version = subprocess.run(
        [samtools, "--version"], check=True, capture_output=True, text=True
    ).stdout.splitlines()[0]
    meta = {
        "request": "docs/data_contracts/tg6102_bulk_rnaseq_validation_request.md#file-3",
        "project": "2026-07-kmj-mouse-rna",
        "comparison": "TG_vs_WT",
        "genome": "GRCm39",
        "annotation": "GENCODE vM34",
        "gtf": GTF,
        "gene": "Slc41a3",
        "gene_id": "ENSMUSG00000030089.16",
        "transcript_id": TRANSCRIPT_ID,
        "transcript_name": "Slc41a3-202 (Ensembl_canonical)",
        "locus": "chr6:90581707-90623394",
        "exon_count": len(exons),
        "method": (
            "samtools depth -a -b <exon BED>; mean over all exonic bases "
            "including zero-coverage bases"
        ),
        "group_mean": "arithmetic mean of 3 biological replicates",
        "depth_definition": (
            "raw read depth (not library-size normalized); "
            "CPM-normalized values in provenance.tsv"
        ),
        "samtools_version": samtools_version,
        "bam_source": BAM_TEMPLATE,
        "library_mapped_reads": {
            s: per_sample[s]["lib"] for s, _g in SAMPLES
        },
        "bigwig": {
            "files": [
                f"tracks/{s}.bw" for s, _g in SAMPLES
            ] if args.bigwig else [],
            "region": BIGWIG_REGION,
            "bin_size": 1,
            "normalization": "CPM",
            "tool": "deeptools bamCoverage",
        },
        "caveat": (
            "Request document listed locus end 90,620,806; GENCODE vM34 "
            "canonical transcript ends at 90,623,394. Exon coordinates were "
            "taken from GENCODE vM34 (authoritative annotation)."
        ),
        "figures": {
            "igv_like_tracks": "qc/slc41a3_igv_like_tracks.png",
            "igv_like_tracks_pdf": "qc/slc41a3_igv_like_tracks.pdf",
            "exon_depth_ratio": "qc/slc41a3_exon_depth_ratio.png",
            "plot_script": "src/requests/plot_tg6102_slc41a3_tracks.py",
        },
    }
    with open(os.path.join(DEST_DIR, "provenance.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
        fh.write("\n")
    print(f"[write] {os.path.join(DEST_DIR, 'provenance.json')}")

    if args.bigwig:
        bamcov = find_tool("bamCoverage")
        # bamCoverage의 shebang은 `/usr/bin/env python3.10`이라, 호출 시 PATH에
        # deeptools가 설치된 env가 먼저 오도록 보정해야 한다.
        env = dict(os.environ)
        env["PATH"] = os.path.dirname(bamcov) + os.pathsep + env.get("PATH", "")
        manifest_path = os.path.join(DEST_DIR, "tracks", "bigwig_manifest.tsv")
        with open(manifest_path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(
                [
                    "sample_id",
                    "condition",
                    "bigwig",
                    "region",
                    "bin_size",
                    "normalization",
                ]
            )
            for sample, group in SAMPLES:
                w.writerow(
                    [
                        sample,
                        group,
                        f"tracks/{sample}.bw",
                        BIGWIG_REGION,
                        1,
                        "CPM",
                    ]
                )
        for sample, _group in SAMPLES:
            out_bw = os.path.join(DEST_DIR, "tracks", f"{sample}.bw")
            print(f"[bigwig] {sample}", flush=True)
            subprocess.run(
                [
                    bamcov,
                    "-b",
                    BAM_TEMPLATE.format(sample=sample),
                    "-o",
                    out_bw,
                    "--region",
                    BIGWIG_REGION,
                    "--binSize",
                    "1",
                    "--normalizeUsing",
                    "CPM",
                    "--numberOfProcessors",
                    "4",
                ],
                check=True,
                env=env,
            )


if __name__ == "__main__":
    main()
