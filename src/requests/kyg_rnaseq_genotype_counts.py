#!/usr/bin/env python3
# kyg_rnaseq_genotype_counts.py
#
# 요청서: kyg_mouse_tg_rnaseq_animal_genotype_request.md (r1.1), Files 1-4
# 입력:
#   - 재정렬 BAM (kyg_rnaseq_genotype_realign.sh):
#       /media/ngs/MainStorage/ygkim/2025/01_RESULTS/2025-09-kyg-mouse-rna-genotype/{s}/
#       Aligned.sortedByCoord.out.bam  (GRCm39 + TG-6102 contig 5개, WASP SAMtag)
#   - 원래 GRCm39 BAM (File 3 soft-clip 교차 확인용, 읽기만 함)
#   - raw_data/2026-kyg-mouse-wgs/: W1 sites, W2 joins, R1 construct_features,
#     R2 donor_blocks, R3 nat1_mgp_sites
#
# 사용법
#   /home/ngs/program/miniforge3/envs/rna-seq-pipeline/bin/python \
#       src/requests/kyg_rnaseq_genotype_counts.py --files 1 2 3 4 [--samples A-WT-01 ...]
#       [--outdir DIR]   (기본: raw_data/kyg-mouse-tg-transcriptome)
#
# 읽기 단위: 모든 수는 fragment(read name) 단위로 중복 없이 센다. 중복 제거
# (PCR duplicate)는 하지 않는다. 세부 기준은 각 번들의 metadata.yaml.

import argparse
import csv
import datetime
import gzip
import os
import re
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
import pysam
import yaml

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
WGS = os.path.join(REPO, "raw_data", "2026-kyg-mouse-wgs")
DEFAULT_OUT = os.path.join(REPO, "raw_data", "kyg-mouse-tg-transcriptome")
NEW = "/media/ngs/MainStorage/ygkim/2025/01_RESULTS/2025-09-kyg-mouse-rna-genotype"
NEW_BAM = os.path.join(NEW, "{s}", "Aligned.sortedByCoord.out.bam")
ORIG_BAM = ("/media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-07-kmj-mouse-rna/"
            "{s}/rna-seq/final_outputs/bam/aligned.sorted.bam")
GENOME = "/media/ngs/MainStorage/genome/mouse_GRCm39/GRCm39.primary_assembly.genome.fa"
SAMTOOLS = "/home/ngs/program/miniforge3/envs/rna-seq-pipeline/bin/samtools"
SAMPLES = ["A-WT-01", "A-WT-02", "A-WT-03", "A-TG-01", "A-TG-02", "A-TG-03"]
GROUP = {s: ("TG" if "-TG-" in s else "WT") for s in SAMPLES}

CASSETTE = "TG-6102_CreERT2_cassette_as_inserted"
VECTOR = "TG-6102_BAC_vector_as_integrated"
JA = "J-a_Slc41a3_intron9_cut"
JB = "J-b_Aldh1l1_CreERT2_knockin"
JB5C = "J-b5_cDNA_Aldh1l1_ex1_ex2UTR_CreERT2"
CONSTRUCT_CONTIGS = {CASSETTE, VECTOR, JA, JB, JB5C}
# 카세트 사본의 위치: contig 좌표 = cassette 좌표 + offset
CASSETTE_COPIES = {CASSETTE: 0, JB: 5000, JB5C: 205}
CDNA_EXON1_END = 182   # cDNA contig: 1-182 엑손 1, 183-205 엑손 2 5'UTR, 206- 카세트
ANCHOR = 10            # 접합 양쪽에 최소 정렬 길이 (bp)
EXAMPLES = 3

DROP_FLAGS = 0x4 | 0x200 | 0x800   # unmapped, QC fail, supplementary


def tg_sex_note():
    return {s: GROUP[s] for s in SAMPLES}


def input_pairs(s):
    with open(os.path.join(NEW, s, "Log.final.out")) as fh:
        for line in fh:
            if "Number of input reads" in line:
                return int(line.split("|")[1])
    raise SystemExit(f"Log.final.out에 input reads 없음: {s}")


def star_version(s):
    with open(os.path.join(NEW, s, "Log.out")) as fh:
        for line in fh:
            m = re.search(r"STAR version=(\S+)", line) or re.search(r"STAR version:\s*(\S+)", line)
            if m:
                return m.group(1)
    return "NA"


# ---------------------------------------------------------------- 공통: 정렬 구간
def segments(aln):
    """N(splice gap)으로만 끊은 참조 구간 목록 [(start0, end0_excl)]. D는 이어진 것으로 본다."""
    segs, pos, start = [], aln.reference_start, aln.reference_start
    for op, ln in aln.cigartuples:
        if op in (0, 2, 7, 8):          # M D = X
            pos += ln
        elif op == 3:                   # N
            if pos > start:
                segs.append((start, pos))
            pos += ln
            start = pos
    if pos > start:
        segs.append((start, pos))
    return segs


def join_evidence(aln, jp):
    """jp = 왼쪽 요소의 마지막 염기(1-based). 반환: 'span' | 'split' | None, 그리고 split 구간."""
    left_last0 = jp - 1          # 0-based 왼쪽 마지막 염기
    segs = segments(aln)
    for a, b in segs:
        if a <= left_last0 - ANCHOR + 1 and b >= jp + ANCHOR:
            return "span", None
    for (a1, b1), (a2, b2) in zip(segs, segs[1:]):
        if b1 <= jp and a2 >= jp and (b1 - a1) >= ANCHOR and (b2 - a2) >= ANCHOR:
            return "split", (b1, a2 + 1)   # gap: 왼쪽 블록 마지막 염기(1-based) -> 오른쪽 첫 염기
    return None, None


# ---------------------------------------------------------------- File 1
def load_cassette_features():
    df = pd.read_csv(os.path.join(WGS, "construct_features", "inputs", "data.csv"))
    cas = df[(df.construct_id == "Aldh1l1-CreERT2_cassette") & (df.coordinate_system == "cassette")]
    pick = {
        "Cre": cas[cas.feature == "Cre"],
        "ERT2": cas[cas.feature.str.startswith("ERT2")],
        "rabbit_beta_globin_pA": cas[cas.feature.str.startswith("rabbit beta-globin pA")],
    }
    out = {}
    for k, v in pick.items():
        if len(v) != 1:
            raise SystemExit(f"construct_features에서 {k} 행을 하나로 못 찾음: {len(v)}")
        out[k] = (int(v.start.iloc[0]), int(v.end.iloc[0]))
    vec = df[(df.construct_id == "Aldh1l1-CreERT2_BAC_vector") & (df.feature_type.isin(["vector", "backbone"]) | df.feature.str.contains("backbone"))]
    vb = vec[vec.feature.str.contains("backbone")]
    out["BAC_vector"] = (int(vb.start.iloc[0]), int(vb.end.iloc[0])) if len(vb) == 1 else (1, 8815)
    return out


def file1_sample(s, targets):
    bam = pysam.AlignmentFile(NEW_BAM.format(s=s))
    # mate 단위: (qname, is_read1) -> NH, construct 위 정렬 HI 집합, 걸친 target
    nh = {}
    pos_key = {}
    hits = defaultdict(set)
    tg_hit = defaultdict(set)      # qname -> targets
    for contig in [CASSETTE, JB, JB5C, VECTOR]:
        for aln in bam.fetch(contig):
            if aln.flag & DROP_FLAGS:
                continue
            key = (aln.query_name, aln.is_read1)
            nh[key] = aln.get_tag("NH")
            hits[key].add((contig, aln.get_tag("HI")))
            # PCR 중복 판정용: 사본 좌표를 카세트(또는 벡터) 좌표로 맞춘 정렬 시작·가닥
            norm = (VECTOR if contig == VECTOR else CASSETTE,
                    aln.reference_start - (0 if contig == VECTOR else CASSETTE_COPIES[contig]),
                    aln.is_reverse)
            pos_key[key] = min(pos_key.get(key, norm), norm)
            if contig == VECTOR:
                lo, hi = targets["BAC_vector"]
                if aln.reference_end >= lo and aln.reference_start + 1 <= hi:
                    tg_hit[aln.query_name].add("BAC_vector")
                continue
            off = CASSETTE_COPIES[contig]
            for a, b in aln.get_blocks():
                ca, cb = a + 1 - off, b - off          # cassette 1-based 구간
                if cb < 1 or ca > 2563:
                    continue
                for t in ("Cre", "ERT2", "rabbit_beta_globin_pA"):
                    lo, hi = targets[t]
                    if cb >= lo and ca <= hi:
                        tg_hit[aln.query_name].add(t)
    bam.close()
    # fragment가 construct 전용인지: 매핑된 모든 mate에서 NH == construct 위 정렬 수
    mates = defaultdict(list)
    for (q, r1), n in nh.items():
        mates[q].append(n == len(hits[(q, r1)]))
    total = input_pairs(s)
    rows = []
    for t in ("Cre", "ERT2", "rabbit_beta_globin_pA", "BAC_vector"):
        qs = [q for q, ts in tg_hit.items() if t in ts]
        uniq = [q for q in qs if all(mates[q])]
        shared = len(qs) - len(uniq)
        distinct = {tuple(sorted(pos_key[(q, r1)] for r1 in (True, False) if (q, r1) in pos_key))
                    for q in uniq}
        lo, hi = targets[t]
        rows.append(dict(
            sample_id=s, group=GROUP[s], target=t,
            target_contig=VECTOR if t == "BAC_vector" else CASSETTE,
            target_start=lo, target_end=hi,
            reads=len(uniq),
            reads_per_million=round(len(uniq) / total * 1e6, 4),
            mapq_min=0,
            method="competitive STAR alignment to GRCm39+TG-6102 contigs; construct-only fragments (NH == alignments on construct contigs)",
            reads_shared_with_grcm39=shared,
            reads_any=len(qs),
            reads_distinct_positions=len(distinct),
            input_read_pairs=total,
            example_read_names=";".join(sorted(uniq)[:EXAMPLES]),
        ))
    return rows


# ---------------------------------------------------------------- Files 3, 4
def load_joins():
    df = pd.read_csv(os.path.join(WGS, "tg6102_rna_join_references", "inputs", "data.csv"))
    return {r.join_id: r for r in df.itertuples()}


def count_join(bam, contig, jp, need_qnames=None):
    """contig 위 jp 접합. fragment 단위 span/split/bridging 집합 반환."""
    span, split, bridge = set(), set(), set()
    split_gaps = Counter()
    sides = defaultdict(set)    # (qname, HI) -> {'L','R'}
    for aln in bam.fetch(contig, max(0, jp - 1000), jp + 1000):
        if aln.flag & DROP_FLAGS:
            continue
        ev, gap = join_evidence(aln, jp)
        if ev == "span":
            span.add(aln.query_name)
        elif ev == "split":
            split.add(aln.query_name)
            split_gaps[gap] += 1
        else:
            if aln.reference_end <= jp:
                sides[(aln.query_name, aln.get_tag("HI"))].add("L")
            elif aln.reference_start >= jp:
                sides[(aln.query_name, aln.get_tag("HI"))].add("R")
    for (q, _), sd in sides.items():
        if sd == {"L", "R"} and q not in span and q not in split:
            bridge.add(q)
    return span, split, bridge, split_gaps


def orig_softclip_ja(s, left_end, partner_seq):
    """원래 GRCm39 BAM: chr6 left_end에서 끝나며 그 뒤가 soft-clip(≥ANCHOR)이고 잘린
    서열이 W2 partner 서열과 맞는(불일치 ≤10%) 읽기, 그리고 left_end에서 partner의
    chr6 위치(90,623,566)로 splice된 읽기."""
    bam = pysam.AlignmentFile(ORIG_BAM.format(s=s))
    clip, spliced = set(), set()
    for aln in bam.fetch("chr6", left_end - 200, left_end + 200):
        if aln.flag & DROP_FLAGS:
            continue
        ct = aln.cigartuples
        if aln.reference_end == left_end and ct[-1][0] == 4 and ct[-1][1] >= ANCHOR:
            q = aln.query_sequence[-ct[-1][1]:]
            n = min(len(q), len(partner_seq))
            mm = sum(a != b for a, b in zip(q[:n], partner_seq[:n]))
            if mm <= max(1, n // 10):
                clip.add(aln.query_name)
        segs = segments(aln)
        for (a1, b1), (a2, b2) in zip(segs, segs[1:]):
            if b1 == left_end and a2 + 1 == 90623566:
                spliced.add(aln.query_name)
    bam.close()
    return clip, spliced


def file3_sample(s, joins, ja_seq):
    bam = pysam.AlignmentFile(NEW_BAM.format(s=s))
    rows = []
    for jid in ("J-a", "J-a2"):
        j = joins[jid]
        jp = int(j.join_pos_in_excerpt)
        span, split, bridge, gaps = count_join(bam, JA, jp)
        clip, spliced = (set(), set())
        if jid == "J-a":
            clip, spliced = orig_softclip_ja(s, 90620797, ja_seq[jp:jp + 60])
        ex = sorted(span | split)[:EXAMPLES]
        rows.append(dict(
            sample_id=s, group=GROUP[s], join_id=jid, contig=j.contig,
            contig_join_pos=int(j.contig_start) + jp - 1,
            partner_element=j.right_element,
            spanning_reads=len(span), split_reads=len(split),
            softclip_reads=len(clip) if jid == "J-a" else "NA",
            example_read_names=";".join(ex),
            excerpt_join_pos=jp,
            bridging_pairs=len(bridge),
            grcm39_spliced_to_partner=len(spliced) if jid == "J-a" else "NA",
            split_gaps_excerpt=";".join(f"{a}-{b}:{n}" for (a, b), n in gaps.most_common(5)),
        ))
    bam.close()
    return rows


def file4_sample(s, joins):
    bam = pysam.AlignmentFile(NEW_BAM.format(s=s))
    rows = []
    # 5prime: genomic excerpt J-b5 + cDNA contig (exon2 UTR | cassette, 205/206)
    jb5 = int(joins["J-b5"].join_pos_in_excerpt)
    g_span, g_split, g_bridge, g_gaps = count_join(bam, JB, jb5)
    c_span, c_split, c_bridge, _ = count_join(bam, JB5C, 205)
    # cDNA 위에서 엑손1|엑손2 경계(182/183)와 UTR|카세트 경계(205/206)를 모두 덮는 읽기
    ex1 = set()
    for aln in bam.fetch(JB5C, 0, 400):
        if aln.flag & DROP_FLAGS:
            continue
        a, b = aln.reference_start, aln.reference_end
        if a <= CDNA_EXON1_END - ANCHOR and b >= 205 + ANCHOR:
            ex1.add(aln.query_name)
    span5, split5 = g_span | c_span, g_split | c_split
    rows.append(dict(
        sample_id=s, group=GROUP[s], join_id="5prime",
        spanning_reads=len(span5), split_reads=len(split5 - span5),
        example_read_names=";".join(sorted(span5 | split5)[:EXAMPLES]),
        spanning_genomic_excerpt=len(g_span), spanning_cdna_contig=len(c_span),
        exon1_to_cre_reads=len(ex1),
        bridging_pairs=len((g_bridge | c_bridge) - span5 - split5),
        split_gaps_excerpt=";".join(f"{a}-{b}:{n}" for (a, b), n in g_gaps.most_common(5)),
    ))
    jb3 = int(joins["J-b3"].join_pos_in_excerpt)
    span3, split3, bridge3, gaps3 = count_join(bam, JB, jb3)
    rows.append(dict(
        sample_id=s, group=GROUP[s], join_id="3prime",
        spanning_reads=len(span3), split_reads=len(split3),
        example_read_names=";".join(sorted(span3 | split3)[:EXAMPLES]),
        spanning_genomic_excerpt=len(span3), spanning_cdna_contig="NA",
        exon1_to_cre_reads="NA",
        bridging_pairs=len(bridge3),
        split_gaps_excerpt=";".join(f"{a}-{b}:{n}" for (a, b), n in gaps3.most_common(5)),
    ))
    bam.close()
    return rows


# ---------------------------------------------------------------- File 2
NAF1_REPEAT = (67313158, 67313578)
EXONIC = {"CDS", "UTR5", "UTR3", "exon_noncoding"}


def load_sites():
    w1 = pd.read_csv(os.path.join(WGS, "tg6102_chr8_het_nonb6_sites", "inputs", "data.csv"),
                     dtype={"phase_set": str})
    r2 = pd.read_csv(os.path.join(WGS, "tg6102_chr8_donor_blocks", "inputs", "data.csv"),
                     dtype={"phase_set": str})
    rows_by_ps = defaultdict(list)
    for r in r2.itertuples():
        rows_by_ps[r.phase_set].append(r)
    allrows = list(r2.itertuples())

    def block_of(ps, pos):
        cand = rows_by_ps.get(ps, []) if ps != "NA" and isinstance(ps, str) else allrows
        for r in cand:
            if r.start <= pos <= r.end:
                return r.block_class
        return "unassigned"

    w1["phase_set"] = w1["phase_set"].fillna("NA")
    w1["block_class"] = [block_of(ps, p) for ps, p in zip(w1.phase_set, w1.pos)]
    flip = {"HP1": "HP2", "HP2": "HP1"}
    w1["nonb6_hp"] = [h if a == "alt" else flip.get(h, "NA")
                      for h, a in zip(w1.hp_of_alt.fillna("NA"), w1.nonb6_allele)]
    w1["source"] = "W1"
    r3 = pd.read_csv(os.path.join(WGS, "tg6102_nat1_mgp_sites", "inputs", "data.csv"))
    r3 = r3[~r3.pos.isin(w1.pos)].copy()
    r3["phase_set"] = "NA"
    r3["nonb6_hp"] = "NA"
    # R3: FVB가 B6와 다른 곳은 FVB 대립유전자, 아니면 (FVB=B6) 공여자 판정 불가
    def r3_nonb6(r):
        fvb = dict(x.split(":") for x in r.donor_candidate_alleles.split(";"))["FVB_NJ"]
        if fvb == r.b6nj_allele:
            return "NA"
        return "alt" if fvb == r.alt else ("ref" if fvb == r.ref else "NA")
    r3["nonb6_allele"] = [r3_nonb6(r) for r in r3.itertuples()]
    r3["block_class"] = [block_of("NA", p) for p in r3.pos]
    r3["source"] = "R3_nat1_region"
    cols = ["chrom", "pos", "ref", "alt", "gene_name", "feature", "phase_set", "nonb6_hp",
            "nonb6_allele", "block_class", "source"]
    sites = pd.concat([w1[cols], r3[cols]], ignore_index=True).sort_values("pos")
    sites["in_donor_block"] = sites.block_class.map(
        {"donor": "TRUE", "non_donor_het": "FALSE"}).fillna("NA")
    sites["naf1_tandem_repeat"] = sites.pos.between(*NAF1_REPEAT)
    return sites


_PILE_STRIP = re.compile(r"\^.|\$")


def parse_bases(s):
    s = _PILE_STRIP.sub("", s)
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c in "+-":
            m = re.match(r"[+-](\d+)", s[i:])
            i += len(m.group(0)) + int(m.group(1))
            continue
        out.append(c)
        i += 1
    return out


def pileup_counts(bam, bed, wasp):
    view = [SAMTOOLS, "view", "-u", "-q", "255", "-F", "0xF04"]
    if wasp:
        view += ["-d", "vW:1"]
    view += [bam, "chr8:47000000-110000000"]
    mp = [SAMTOOLS, "mpileup", "-f", GENOME, "-l", bed, "-B", "-Q", "20", "-q", "255",
          "-d", "0", "--ff", "UNMAP,SECONDARY,QCFAIL,DUP", "-"]
    p1 = subprocess.Popen(view, stdout=subprocess.PIPE)
    p2 = subprocess.Popen(mp, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    p1.stdout.close()
    res = {}
    for line in p2.stdout:
        f = line.rstrip("\n").split("\t")
        pos, ref = int(f[1]), f[2].upper()
        bases = parse_bases(f[4]) if len(f) > 4 else []
        c = Counter(b.upper() for b in bases)
        c[ref] += c.pop(".", 0) + c.pop(",", 0)
        for k in ("*", ">", "<"):   # 결실 표시와 ref-skip(splice) 표시는 염기가 아니다
            c.pop(k, None)
        res[pos] = c
    p2.wait(); p1.wait()
    if p1.returncode or p2.returncode:
        raise RuntimeError(f"pileup 실패: {bam}")
    return res


def file2_sample(args):
    s, bed, sites_records = args
    bam = NEW_BAM.format(s=s)
    w = pileup_counts(bam, bed, wasp=True)
    n = pileup_counts(bam, bed, wasp=False)
    rows = []
    for r in sites_records:
        cw = w.get(r["pos"], Counter())
        cn = n.get(r["pos"], Counter())
        use = cw if r["source"] == "W1" else cn     # R3 위치는 WASP VCF에 없다
        ref_r, alt_r = use.get(r["ref"], 0), use.get(r["alt"], 0)
        rows.append({
            **{k: r[k] for k in ("chrom", "pos", "ref", "alt", "gene_name", "feature",
                                 "phase_set", "nonb6_hp", "nonb6_allele", "in_donor_block")},
            "sample_id": s, "group": GROUP[s],
            "ref_reads": ref_r, "alt_reads": alt_r,
            "depth": sum(use.values()),
            "block_class": r["block_class"], "source": r["source"],
            "wasp_applied": r["source"] == "W1",
            "ref_reads_nowasp": cn.get(r["ref"], 0), "alt_reads_nowasp": cn.get(r["alt"], 0),
            "naf1_tandem_repeat": r["naf1_tandem_repeat"],
        })
    return rows


def gene_summary(df):
    d = df[df.feature.isin(EXONIC) & (df.source == "W1") & ~df.naf1_tandem_repeat
           & df.nonb6_allele.isin(["ref", "alt"])].copy()
    d["nonb6_reads"] = d.alt_reads.where(d.nonb6_allele == "alt", d.ref_reads)
    d["b6_reads"] = d.ref_reads.where(d.nonb6_allele == "alt", d.alt_reads)
    d = d.assign(gene_name=d.gene_name.str.split(";")).explode("gene_name")
    g = d.groupby(["gene_name", "sample_id", "group"]).agg(
        n_sites=("pos", "size"), n_sites_covered=("depth", lambda x: int((x > 0).sum())),
        nonb6_reads=("nonb6_reads", "sum"), b6_reads=("b6_reads", "sum"),
        in_donor_block=("in_donor_block", lambda x: ";".join(sorted(set(x)))),
    ).reset_index()
    tot = g.nonb6_reads + g.b6_reads
    g["nonb6_fraction"] = (g.nonb6_reads / tot).round(4).where(tot > 0)
    order = {s: i for i, s in enumerate(SAMPLES)}
    return g.sort_values(["gene_name", "sample_id"], key=lambda c: c.map(order) if c.name == "sample_id" else c)


# ---------------------------------------------------------------- 출력
def write_bundle(outdir, name, df, meta, extra=None):
    d = os.path.join(outdir, name)
    os.makedirs(os.path.join(d, "inputs"), exist_ok=True)
    os.makedirs(os.path.join(d, "metadata"), exist_ok=True)
    df.to_csv(os.path.join(d, "inputs", "data.csv"), index=False)
    for fn, edf in (extra or {}).items():
        edf.to_csv(os.path.join(d, "inputs", fn), index=False)
    with open(os.path.join(d, "metadata", "metadata.yaml"), "w") as fh:
        yaml.safe_dump(meta, fh, sort_keys=False, allow_unicode=True)
    print(f"wrote {d}")


def base_meta(name, file_no, samples):
    return {
        "request": f"kyg_mouse_tg_rnaseq_animal_genotype_request.md#file-{file_no}",
        "request_version": "r1.1",
        "bundle": name,
        "generated": datetime.date.today().isoformat(),
        "script": "src/requests/kyg_rnaseq_genotype_counts.py",
        "samples": {s: GROUP[s] for s in samples},
        "alignment": {
            "script": "src/requests/kyg_rnaseq_genotype_realign.sh",
            "reference_script": "src/requests/kyg_rnaseq_genotype_build_ref.sh",
            "aligner": f"STAR {star_version(samples[0])}",
            "reference": "GRCm39 primary assembly + TG-6102 contigs: " + ", ".join(sorted(CONSTRUCT_CONTIGS)),
            "annotation": "GENCODE vM34 (sjdbOverhang 149)",
            "fastq": "pipeline Cutadapt-trimmed paired-end FASTQ (2026-07-kmj-mouse-rna/intermediate/trimmed)",
            "params": "--outFilterMultimapNmax 20 --outSAMunmapped Within --waspOutputMode SAMtag --varVCFfile W1 sites",
            "bam": NEW_BAM.replace("{s}", "{sample}"),
        },
        "duplicates": "not removed (no duplicate marking)",
        "unit": "fragments (distinct read names)",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--files", nargs="+", type=int, default=[1, 2, 3, 4])
    ap.add_argument("--samples", nargs="+", default=SAMPLES)
    ap.add_argument("--outdir", default=DEFAULT_OUT)
    a = ap.parse_args()
    samples = a.samples

    if 1 in a.files:
        targets = load_cassette_features()
        rows = [r for s in samples for r in file1_sample(s, targets)]
        meta = base_meta("transgene_reads", 1, samples)
        meta.update({
            "targets": {k: {"contig": VECTOR if k == "BAC_vector" else CASSETTE, "start": v[0], "end": v[1]}
                        for k, v in targets.items()},
            "target_source": "raw_data/2026-kyg-mouse-wgs/construct_features (r2.7) inputs/data.csv",
            "method": ("Competitive alignment. The cassette occurs 3 times in the reference (cassette contig; "
                       "J-b excerpt 5001-7563; cDNA contig 206-2768); hits on any copy are mapped back to cassette "
                       "coordinates. A fragment counts in `reads` when, for every mapped mate, NH equals the number "
                       "of its alignments on construct contigs, i.e. it has no equally good GRCm39 placement. "
                       "Fragments that also align equally well to GRCm39 (e.g. ERT2 vs mouse Esr1) are in "
                       "`reads_shared_with_grcm39`."),
            "mapq": "no MAPQ threshold (mapq_min = 0): STAR MAPQ reflects the 3 built-in cassette copies (MAPQ 1), so uniqueness is judged by NH as above",
            "base_quality": "not filtered",
            "multimapping": "all STAR alignments (primary and secondary) read; fragment counted once per target",
            "flags_excluded": "unmapped, QC-fail, supplementary",
            "reads_per_million": "construct-only fragments per million input read pairs (Log.final.out)",
            "reads_distinct_positions": "construct-only fragments collapsed by (mate start in cassette/vector coordinates, strand): a duplicate-aware count; reads itself is not deduplicated",
        })
        write_bundle(a.outdir, "transgene_reads", pd.DataFrame(rows), meta)

    if 3 in a.files or 4 in a.files:
        joins = load_joins()
        ja_seq = str(pysam.FastaFile(os.path.join(
            WGS, "tg6102_rna_join_references", "inputs", "joins.fa")).fetch(JA)).upper()
        join_meta = {
            "join_rule": (f"spanning = one read with an ungapped (no N) aligned stretch covering >= {ANCHOR} bp on "
                          f"both sides of the join (small D allowed, soft-clip not counted as aligned); split = a read "
                          f"with an N gap across the join and >= {ANCHOR} bp aligned on each side; bridging_pairs = "
                          "mates of one alignment on opposite sides, neither crossing (extra column)."),
            "join_pos": "W2 join_pos_in_excerpt = last base of the left element",
            "mapq": "no MAPQ threshold: the excerpt flanks duplicate native chr6, so non-crossing reads are NH>=2; crossing reads are construct-specific by sequence",
            "base_quality": "not filtered",
            "flags_excluded": "unmapped, QC-fail, supplementary; secondary alignments included",
            "join_source": "raw_data/2026-kyg-mouse-wgs/tg6102_rna_join_references (W2 r1.0)",
        }
    if 3 in a.files:
        rows = [r for s in samples for r in file3_sample(s, joins, ja_seq)]
        meta = base_meta("slc41a3_join_reads", 3, samples)
        meta.update(join_meta)
        meta["softclip_reads"] = (
            "independent check on the ORIGINAL GRCm39 BAM (2026-07-kmj-mouse-rna final_outputs): reads whose "
            "alignment ends at chr6:90,620,797 followed by a soft-clip >= 10 bp whose sequence matches the W2 "
            "partner sequence (excerpt 5001-5060) with <= 10% mismatches. grcm39_spliced_to_partner = reads in "
            "the same BAM spliced from 90,620,797 to 90,623,566 (the 45 bp piece's native position).")
        meta["interpretation"] = ("TG > 0, WT = 0 expected. A zero in TG does not exclude the structure: "
                                  "transcription may stop or the RNA may be degraded before the cut, which lies "
                                  "1.47 kb into intron 9 (exon 9 ends at chr6:90,619,327).")
        write_bundle(a.outdir, "slc41a3_join_reads", pd.DataFrame(rows), meta)
    if 4 in a.files:
        rows = [r for s in samples for r in file4_sample(s, joins)]
        meta = base_meta("aldh1l1_cre_join_reads", 4, samples)
        meta.update(join_meta)
        meta["five_prime"] = (
            "union of the W2 genomic excerpt J-b (join after 5000) and the RNA-side cDNA contig "
            f"{JB5C} (GRCm39 Aldh1l1 exon 1 chr6:90,527,771-90,527,952 + exon 2 5'UTR "
            "chr6:90,534,184-90,534,206 + cassette; join after 205). The genomic excerpt lacks exon 1, so "
            "mature-mRNA reads align to the cDNA contig. Exon 1 sequence is GRCm39, confirmed identical in hap2 "
            "(followup R4). exon1_to_cre_reads = reads on the cDNA contig covering both the exon1|exon2 (182|183) "
            "and UTR|cassette (205|206) boundaries.")
        meta["three_prime"] = "J-b excerpt join after 7563 (cassette polyA -> BAC Aldh1l1 from chr6:90,534,280); crossing reads need read-through past the polyA, so low counts are expected"
        write_bundle(a.outdir, "aldh1l1_cre_join_reads", pd.DataFrame(rows), meta)

    if 2 in a.files:
        sites = load_sites()
        bed = os.path.join(NEW, "file2_sites.bed")
        with open(bed, "w") as fh:
            for p in sites.pos.unique():
                fh.write(f"chr8\t{p - 1}\t{p}\n")
        recs = sites.to_dict("records")
        with ProcessPoolExecutor(max_workers=min(6, len(samples))) as ex:
            parts = list(ex.map(file2_sample, [(s, bed, recs) for s in samples]))
        df = pd.DataFrame([r for p in parts for r in p])
        gs = gene_summary(df)
        meta = base_meta("donor_allele_counts", 2, samples)
        meta.update({
            "sites": {
                "W1": "raw_data/2026-kyg-mouse-wgs/tg6102_chr8_het_nonb6_sites (r1.0), all 188,322 sites",
                "R3": "raw_data/2026-kyg-mouse-wgs/tg6102_nat1_mgp_sites (followup r1.0), sites not already in W1; source = R3_nat1_region",
            },
            "in_donor_block": "from R2 tg6102_chr8_donor_blocks block_class: donor -> TRUE, non_donor_het -> FALSE, unclassified / homozygous_gap / unassigned -> NA. Phased sites are matched by phase_set and position, unphased sites by position (R2 rule). block_class is kept as a column.",
            "nonb6_hp": "W1 hp_of_alt if nonb6_allele = alt, else the other haplotype; NA when unphased. Comparable only within one phase_set.",
            "nonb6_allele_R3": "FVB/NJ allele where FVB differs from B6NJ; NA where FVB = B6NJ (donor not readable there)",
            "counting": "samtools mpileup -f GRCm39 -B -Q 20 -q 255 -d 0 (overlapping mates counted once), on chr8:47-110 Mb",
            "mapq": "255 (STAR unique)",
            "base_quality": ">= 20",
            "wasp": "ref_reads/alt_reads/depth: W1 sites use only reads with STAR WASP tag vW:i:1 (passed); R3-only sites are not in the WASP VCF and use all reads (wasp_applied = False). *_nowasp columns give the unfiltered counts for every site.",
            "depth": "all bases passing filters at the site (ref + alt + other)",
            "multimapping": "excluded (MAPQ 255 only)",
            "flags_excluded": "unmapped, secondary, QC-fail, duplicate-flag, supplementary",
            "naf1_tandem_repeat": f"TRUE for sites in chr8:{NAF1_REPEAT[0]}-{NAF1_REPEAT[1]} (42 bp coding repeat; WGS notes: do not use for allele balance)",
            "gene_summary": "gene_summary.csv: exonic W1 sites only (CDS/UTR5/UTR3/exon_noncoding), Naf1 repeat sites excluded, WASP counts; nonb6_fraction = nonb6/(nonb6+b6)",
            "nat1": "Nat1 lies inside the donor segment where FVB = B6 (followup notes): uninformative, not a negative control. Its one MGP site (67,942,114) only discriminates a DBA/C3H-type donor.",
            "negative_control": "WT samples (expected nonb6 fraction ~0 at donor sites)",
        })
        write_bundle(a.outdir, "donor_allele_counts", df, meta, {"gene_summary.csv": gs})


if __name__ == "__main__":
    main()
