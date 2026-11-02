#!/usr/bin/env python
"""kyg_rnaseq_read_tracks.py

요청서: kyg_mouse_tg_rnaseq_read_tracks_request.md (r1.0) -- Supp Fig S5a를 읽기 트랙으로 그리기 위한 파일.
새 분석은 없다. kyg_rnaseq_genotype_realign.sh의 재정렬 BAM(읽기 전용)에서 잘라 낸다.

번들 (raw_data/kyg-mouse-tg-transcriptome/)
  construct_alignments      T1 동물별 BAM slice (TG-6102 contig 5개 + 그 읽기의 모든 레코드)
                            + T5 내재 Aldh1l1 slice (원래 GRCm39 BAM)
  construct_contig_features T4 contig 위 요소 좌표 (1-based)
  join_read_blocks          T3 접합 읽기의 정렬 블록 (1안에서는 확인용; counted_as=near 포함)
그리고 slice BAM으로 Files 1, 3, 4의 계수를 다시 센 표(construct_alignments/inputs/recount_check.csv).
"""
import argparse
import hashlib
import importlib.util
import os
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
import pysam
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("gc", os.path.join(HERE, "kyg_rnaseq_genotype_counts.py"))
gc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gc)

SAMTOOLS = gc.SAMTOOLS
SAMPLES, GROUP = gc.SAMPLES, gc.GROUP
CONTIGS = [gc.CASSETTE, gc.VECTOR, gc.JA, gc.JB, gc.JB5C]
EXTRA_FA = "/media/ngs/MainStorage/genome/mouse_GRCm39_TG6102_construct/TG6102_extra_contigs.fa"
GTF = "/media/ngs/MainStorage/genome/mouse_GRCm39/gencode.vM34.primary_assembly.annotation.gtf"
T5_REGION = ("chr6", 90525001, 90540000)   # Aldh1l1 exon 1-4 (canonical ENSMUST00000130418)
NEAR = 150
OUT = gc.DEFAULT_OUT
WORK = os.path.join(gc.NEW, "read_tracks_work")


def sh(cmd):
    subprocess.run(cmd, check=True)


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def n_records(bam):
    return int(subprocess.run([SAMTOOLS, "view", "-c", bam], capture_output=True, text=True, check=True).stdout)


def samtools_version():
    return subprocess.run([SAMTOOLS, "--version"], capture_output=True, text=True).stdout.splitlines()[0]


# ---------------------------------------------------------------- T1 / T5
def slice_sample(s):
    src = gc.NEW_BAM.format(s=s)
    d = os.path.join(OUT, "construct_alignments", "inputs")
    os.makedirs(WORK, exist_ok=True)
    names = os.path.join(WORK, f"{s}.qnames.txt")
    # 1) contig 5개에 놓인 모든 레코드(secondary, 짝 옆에 놓인 unmapped 포함)의 read 이름
    out = subprocess.run([SAMTOOLS, "view", src, *CONTIGS], capture_output=True, text=True, check=True).stdout
    q = sorted({l.split("\t", 1)[0] for l in out.splitlines() if l})
    with open(names, "w") as f:
        f.write("\n".join(q) + "\n")
    # 2) 그 이름의 레코드를 BAM 전체에서 모은다 (짝이 GRCm39에 있어도 포함)
    tmp = os.path.join(WORK, f"{s}.byname.bam")
    sh([SAMTOOLS, "view", "-@", "4", "-b", "-N", names, "-o", tmp, src])
    bam = os.path.join(d, f"{s}.construct.bam")
    sh([SAMTOOLS, "sort", "-@", "4", "-o", bam, tmp])
    sh([SAMTOOLS, "index", bam])
    os.remove(tmp)
    # T5: 원래 GRCm39 BAM의 내재 Aldh1l1 구간 (경쟁 정렬 없음)
    t5 = os.path.join(d, f"{s}.Aldh1l1_endogenous.grcm39.bam")
    c, a, b = T5_REGION
    sh([SAMTOOLS, "view", "-b", "-o", t5, gc.ORIG_BAM.format(s=s), f"{c}:{a}-{b}"])
    sh([SAMTOOLS, "index", t5])
    return s, len(q)


def write_contigs_fa():
    d = os.path.join(OUT, "construct_alignments", "inputs")
    fa = os.path.join(d, "construct_contigs.fa")
    sh([SAMTOOLS, "faidx", EXTRA_FA, *CONTIGS, "-o", fa])
    sh([SAMTOOLS, "faidx", fa])
    return fa


# ---------------------------------------------------------------- T4
def canonical_exons():
    rows = []
    with open(GTF) as f:
        for l in f:
            if l.startswith("#"):
                continue
            x = l.rstrip("\n").split("\t")
            if x[2] != "exon" or x[0] != "chr6" or "Ensembl_canonical" not in x[8]:
                continue
            a = dict(kv.strip().split(" ", 1) for kv in x[8].strip().rstrip(";").split(";") if kv.strip())
            rows.append((int(x[3]), int(x[4]), x[6], a["gene_name"].strip('"'), int(a["exon_number"]),
                         a["transcript_id"].strip('"')))
    return rows


def project_exons(contig, ex_start, chr_start, chr_end, exons, label):
    """excerpt 구간 [ex_start..] = chr6:chr_start-chr_end (+)에 걸치는 정규 엑손."""
    out = []
    for a, b, st, g, n, t in exons:
        lo, hi = max(a, chr_start), min(b, chr_end)
        if lo > hi:
            continue
        part = "" if (lo == a and hi == b) else " (part)"
        out.append(dict(contig=contig, feature=f"{g} exon {n}{part}", start=ex_start + lo - chr_start,
                        end=ex_start + hi - chr_start, strand=st,
                        source_coord=f"chr6:{lo:,}-{hi:,}",
                        note=f"GENCODE vM34 Ensembl_canonical {t}; inside {label}"))
    return out


def build_features():
    cf = pd.read_csv(os.path.join(gc.WGS, "construct_features", "inputs", "data.csv"))
    cas = cf[cf.construct_id == "Aldh1l1-CreERT2_cassette"]
    vec = cf[cf.construct_id == "Aldh1l1-CreERT2_BAC_vector"]
    ex = canonical_exons()
    R = []

    def cassette_rows(contig, off, note):
        for r in cas.itertuples():
            R.append(dict(contig=contig, feature=r.feature, start=r.start + off, end=r.end + off, strand=r.strand,
                          source_coord=f"cassette {r.start}-{r.end}", note=note))

    # cassette, vector: construct_features r2.7 그대로
    cassette_rows(gc.CASSETTE, 0, "construct_features r2.7")
    for r in vec.itertuples():
        R.append(dict(contig=gc.VECTOR, feature=r.feature, start=r.start, end=r.end, strand=r.strand,
                      source_coord=f"vector {r.start}-{r.end}", note="construct_features r2.7"))
    # cDNA contig
    C = gc.JB5C
    R += [dict(contig=C, feature="Aldh1l1 exon 1", start=1, end=182, strand="+",
               source_coord="chr6:90,527,771-90,527,952", note="GRCm39; identical in hap2 (WGS R4)"),
          dict(contig=C, feature="Aldh1l1 exon 2 5'UTR (before ATG)", start=183, end=205, strand="+",
               source_coord="chr6:90,534,184-90,534,206", note="GRCm39"),
          dict(contig=C, feature="exon1|exon2 junction (last base of exon 1)", start=182, end=182, strand="+",
               source_coord="chr6:90,527,952", note="splice junction, not a structural join"),
          dict(contig=C, feature="5prime join (UTR|cassette; last UTR base)", start=205, end=205, strand="+",
               source_coord="chr6:90,534,206", note="File 4 5prime, cDNA contig join position")]
    cassette_rows(C, 205, "cassette 1-2563 at contig 206-2768")
    # J-b (W2; left source corrected in WGS follow-up R4)
    J = gc.JB
    R += [dict(contig=J, feature="chr6 left arm, piece 1", start=1, end=272, strand="+",
               source_coord="chr6:90,528,973-90,529,244", note="WGS followup r1.0 R4 correction"),
          dict(contig=J, feature="234 bp deletion vs GRCm39 (between 272 and 273)", start=272, end=273, strand="+",
               source_coord="chr6:90,529,245-90,529,478 absent", note="tandem-repeat length difference, array copies (R4)"),
          dict(contig=J, feature="chr6 left arm, piece 2 (Aldh1l1 intron 1 to exon 2 5'UTR)", start=273, end=5000,
               strand="+", source_coord="chr6:90,529,479-90,534,206", note="W2 / R4")]
    R += project_exons(J, 273, 90529479, 90534206, ex, "J-b left arm")
    R.append(dict(contig=J, feature="5prime join (J-b5; last UTR base)", start=5000, end=5000, strand="+",
                  source_coord="chr6:90,534,206", note="W2 join_pos_in_excerpt"))
    cassette_rows(J, 5000, "W2: excerpt 5001-7563 = cassette 1-2563")
    R.append(dict(contig=J, feature="3prime join (J-b3; last cassette base)", start=7563, end=7563, strand="+",
                  source_coord="cassette 2563", note="W2 join_pos_in_excerpt"))
    R.append(dict(contig=J, feature="BAC Aldh1l1 right arm", start=7564, end=12563, strand="+",
                  source_coord="chr6:90,534,280-90,539,279", note="W2"))
    R += project_exons(J, 7564, 90534280, 90539279, ex, "J-b right arm")
    # J-a (W2)
    A = gc.JA
    R += [dict(contig=A, feature="Slc41a3 BAC copy to the intron 9 cut", start=1, end=5000, strand="+",
               source_coord="chr6:90,615,798-90,620,797", note="W2; excerpt 3531-5000 = intron 9")]
    R += project_exons(A, 1, 90615798, 90620797, ex, "J-a left")
    R += [dict(contig=A, feature="J-a join (last base of the Slc41a3 copy)", start=5000, end=5000, strand="+",
               source_coord="chr6:90,620,797", note="W2 join_pos_in_excerpt"),
          dict(contig=A, feature="chr6 45 bp fragment", start=5001, end=5045, strand="+",
               source_coord="chr6:90,623,566-90,623,610", note="W2; 172 bp past the Slc41a3 3' end"),
          dict(contig=A, feature="J-a2 join (last base of the 45 bp fragment)", start=5045, end=5045, strand="+",
               source_coord="chr6:90,623,610", note="W2 join_pos_in_excerpt"),
          dict(contig=A, feature="BAC fragment", start=5046, end=5678, strand="+",
               source_coord="chr6:90,518,787-90,519,419", note="W2 (633 bp; 660 bp in locus_architecture r2.6)"),
          dict(contig=A, feature="A4 chr8 piece (approximate ends)", start=5679, end=5858, strand="-",
               source_coord="chr8:67,514,834-67,514,652", note="W2 strand_note gives ~5679-5858"),
          dict(contig=A, feature="chr8 beyond A4 (approximate start)", start=5859, end=10000, strand="-",
               source_coord="chr8:67,514,526 downward", note="W2 strand_note; reverse orientation")]
    R += project_exons(A, 5046, 90518787, 90519419, ex, "J-a BAC fragment")
    df = pd.DataFrame(R, columns=["contig", "feature", "start", "end", "strand", "source_coord", "note"])
    order = {c: i for i, c in enumerate(CONTIGS)}
    return df.sort_values(["contig", "start", "end"], key=lambda c: c.map(order) if c.name == "contig" else c)


# ---------------------------------------------------------------- T3 + recount
JOINS = [("5prime", gc.JB, 5000), ("5prime", gc.JB5C, 205), ("3prime", gc.JB, 7563),
         ("J-a", gc.JA, 5000), ("J-a2", gc.JA, 5045)]


def join_blocks(s, bam_path):
    bam = pysam.AlignmentFile(bam_path)
    tags = defaultdict(set)            # (join_id, qname) -> counted_as
    for jid, contig, jp in JOINS:
        span, split, bridge, _ = gc.count_join(bam, contig, jp)
        for q in span: tags[(jid, q)].add("spanning")
        for q in split: tags[(jid, q)].add("split")
        for q in bridge: tags[(jid, q)].add("bridging_pair")
        for aln in bam.fetch(contig, max(0, jp - NEAR - 1), jp + NEAR):
            if aln.flag & gc.DROP_FLAGS or aln.query_name in span | split:
                continue
            e, st = aln.reference_end, aln.reference_start + 1
            if (jp - NEAR <= e < jp) or (jp < st <= jp + NEAR):
                tags[(jid, aln.query_name)].add("near")
        if contig == gc.JB5C:
            for aln in bam.fetch(contig, 0, 400):
                if not aln.flag & gc.DROP_FLAGS and aln.reference_start <= gc.CDNA_EXON1_END - gc.ANCHOR \
                        and aln.reference_end >= 205 + gc.ANCHOR:
                    tags[(jid, aln.query_name)].add("exon1_to_cre")
    idx = pysam.IndexedReads(bam)
    idx.build()
    rows = []
    for (jid, q), ca in sorted(tags.items()):
        if ca - {"near"}:              # 넘는 읽기로 센 것은 near에서 뺀다
            ca = ca - {"near"}
        for aln in idx.find(q):
            if aln.flag & 0x4:
                continue
            for bi, (a, b) in enumerate(gc.segments(aln), 1):
                rows.append(dict(sample_id=s, group=GROUP[s], join_id=jid, read_name=q,
                                 mate="R1" if aln.is_read1 else "R2", contig=aln.reference_name,
                                 block_index=bi, block_start=a + 1, block_end=b,
                                 strand="-" if aln.is_reverse else "+", cigar=aln.cigarstring,
                                 mapq=aln.mapping_quality, nh=aln.get_tag("NH"), hi=aln.get_tag("HI"),
                                 is_secondary=aln.is_secondary, is_duplicate=aln.is_duplicate,
                                 counted_as=";".join(sorted(ca))))
    bam.close()
    return rows


def strand_check(s, bam_path):
    """reverse-stranded 라이브러리: R1이 contig - 가닥이면 센스 fragment."""
    bam = pysam.AlignmentFile(bam_path)
    res = []
    for c in CONTIGS:
        sense, anti = set(), set()
        for aln in bam.fetch(c):
            if aln.flag & (gc.DROP_FLAGS | 0x100):
                continue
            r1_rev = aln.is_reverse if aln.is_read1 else not aln.is_reverse
            (sense if r1_rev else anti).add(aln.query_name)
        res.append(dict(sample_id=s, contig=c, sense_fragments=len(sense), antisense_fragments=len(anti - sense)))
    bam.close()
    return res


def recount(s, bam_path, targets, joins, ja_seq):
    gc.NEW_BAM = bam_path.replace(s, "{s}")      # slice BAM을 대신 읽게 한다
    f1 = gc.file1_sample(s, targets)
    f3 = gc.file3_sample(s, joins, ja_seq)
    f4 = gc.file4_sample(s, joins)
    return f1, f3, f4


def per_sample_after(s):
    bam = os.path.join(OUT, "construct_alignments", "inputs", f"{s}.construct.bam")
    targets = gc.load_cassette_features()
    joins = gc.load_joins()
    ja_seq = str(pysam.FastaFile(EXTRA_FA).fetch(gc.JA))
    return s, join_blocks(s, bam), strand_check(s, bam), recount(s, bam, targets, joins, ja_seq)


def compare(recounts):
    B = OUT
    old1 = pd.read_csv(os.path.join(B, "transgene_reads", "inputs", "data.csv"))
    old3 = pd.read_csv(os.path.join(B, "slc41a3_join_reads", "inputs", "data.csv"))
    old4 = pd.read_csv(os.path.join(B, "aldh1l1_cre_join_reads", "inputs", "data.csv"))
    rows = []
    for s, (f1, f3, f4) in recounts.items():
        for r in f1:
            o = old1[(old1.sample_id == s) & (old1.target == r["target"])].iloc[0]
            for k in ("reads", "reads_any", "reads_distinct_positions"):
                rows.append(dict(sample_id=s, file="File1", item=r["target"], column=k, delivered=int(o[k]), slice=int(r[k])))
        for r in f3:
            o = old3[(old3.sample_id == s) & (old3.join_id == r["join_id"])].iloc[0]
            for k in ("spanning_reads", "split_reads", "bridging_pairs"):
                rows.append(dict(sample_id=s, file="File3", item=r["join_id"], column=k, delivered=int(o[k]), slice=int(r[k])))
        for r in f4:
            o = old4[(old4.sample_id == s) & (old4.join_id == r["join_id"])].iloc[0]
            for k in ("spanning_reads", "split_reads", "bridging_pairs", "exon1_to_cre_reads"):
                if pd.isna(o[k]) or r[k] == "NA":
                    continue
                rows.append(dict(sample_id=s, file="File4", item=r["join_id"], column=k, delivered=int(o[k]), slice=int(r[k])))
    df = pd.DataFrame(rows)
    df["match"] = df.delivered == df.slice
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-slice", action="store_true")
    a = ap.parse_args()
    for b in ("construct_alignments", "construct_contig_features", "join_read_blocks"):
        for sub in ("inputs", "metadata"):
            os.makedirs(os.path.join(OUT, b, sub), exist_ok=True)
    nq = {}
    if not a.skip_slice:
        with ProcessPoolExecutor(3) as ex:
            for s, n in ex.map(slice_sample, SAMPLES):
                nq[s] = n
                print("sliced", s, n, flush=True)
    fa = write_contigs_fa()

    feats = build_features()
    feats.to_csv(os.path.join(OUT, "construct_contig_features", "inputs", "data.csv"), index=False)

    blocks, strands, rec = [], [], {}
    with ProcessPoolExecutor(6) as ex:
        for s, b, st, rc in ex.map(per_sample_after, SAMPLES):
            blocks += b; strands += st; rec[s] = rc
    jb = pd.DataFrame(blocks)
    jb.to_csv(os.path.join(OUT, "join_read_blocks", "inputs", "data.csv"), index=False)
    pd.DataFrame(strands).to_csv(os.path.join(OUT, "construct_alignments", "inputs", "strand_check.csv"), index=False)
    cmp_ = compare(rec)
    cmp_.to_csv(os.path.join(OUT, "construct_alignments", "inputs", "recount_check.csv"), index=False)
    # T3 재계수: read_name 수 (counted_as별)
    t3 = (jb.assign(ca=jb.counted_as.str.split(";")).explode("ca")
            .groupby(["sample_id", "join_id", "ca"]).read_name.nunique().unstack(fill_value=0))
    t3.to_csv(os.path.join(OUT, "join_read_blocks", "inputs", "read_counts_by_counted_as.csv"))
    print(cmp_[~cmp_.match].to_string() if (~cmp_.match).any() else "recount: all match")
    print(t3.to_string())
    print(pd.DataFrame(strands).to_string())

    # metadata (T1)
    d = os.path.join(OUT, "construct_alignments", "inputs")
    files = {}
    for f in sorted(os.listdir(d)):
        p = os.path.join(d, f)
        e = dict(md5=md5(p), bytes=os.path.getsize(p))
        if f.endswith(".bam"):
            e["records"] = n_records(p)
        files[f] = e
    meta = dict(
        bundle="construct_alignments", request="kyg_mouse_tg_rnaseq_read_tracks r1.0 (T1, T5)",
        date="2026-11-02", script="src/requests/kyg_rnaseq_read_tracks.py",
        source_bams=dict(T1=gc.NEW_BAM.replace("{s}", "<sample>") if "{s}" in gc.NEW_BAM else
                         "/media/ngs/MainStorage/ygkim/2026/01_RESULTS/2026-11-kyg-tg-rnaseq-genotype/<sample>/Aligned.sortedByCoord.out.bam",
                         T5=gc.ORIG_BAM.replace("{s}", "<sample>")),
        samtools=samtools_version(),
        aligner="STAR 2.7.10b (see kyg_rnaseq_genotype_realign.sh; @PG in each BAM header)",
        slice_method=[
            "1. samtools view <BAM> " + " ".join(CONTIGS) + " | cut -f1 | sort -u > qnames  (every record placed on the 5 contigs: primary, secondary, and unmapped mates placed next to a mapped mate by --outSAMunmapped Within)",
            "2. samtools view -b -N qnames -o tmp.bam <BAM>  (all records of those reads anywhere in the BAM, so mates on GRCm39 are included)",
            "3. samtools sort; samtools index",
        ],
        t5_method=f"samtools view -b <original GRCm39 BAM> {T5_REGION[0]}:{T5_REGION[1]}-{T5_REGION[2]} (Aldh1l1 canonical exons 1-4). The original BAM is used because in the re-alignment the J-b arms share chr6 sequence, so endogenous reads there become multi-mapped.",
        header="original BAM header kept; samtools adds its own @PG lines after STAR's",
        tags_present=["NH", "HI", "AS", "nM", "NM", "MD", "vA", "vG", "vW (only on reads overlapping W1 sites)"],
        tags_absent={"XS": "not written: the re-alignment did not use --outSAMstrandField; strand comes from the read flags (reverse-stranded library)",
                     "duplicate flag": "STAR does not mark duplicates and no duplicate marking was run; flag 0x400 is never set. File 1 reads_distinct_positions is the duplicate-collapsed count."},
        library_strandedness="reverse-stranded (featureCounts -s 2; read 1 antisense to the transcript). Per-contig sense/antisense fragment counts in inputs/strand_check.csv.",
        reads_on_contigs_per_sample=nq or "see records in files",
        recount="inputs/recount_check.csv: Files 1, 3, 4 counts recomputed from the slice BAMs with the same code (kyg_rnaseq_genotype_counts.py) against the delivered tables",
        contigs_fasta="inputs/construct_contigs.fa (+ .fai): the 5 TG-6102 contigs exactly as in the STAR reference",
        files=files,
    )
    with open(os.path.join(OUT, "construct_alignments", "metadata", "metadata.yaml"), "w") as f:
        yaml.safe_dump(meta, f, sort_keys=False, allow_unicode=True, width=120)
    with open(os.path.join(OUT, "construct_contig_features", "metadata", "metadata.yaml"), "w") as f:
        yaml.safe_dump(dict(
            bundle="construct_contig_features", request="kyg_mouse_tg_rnaseq_read_tracks r1.0 (T4)", date="2026-11-02",
            script="src/requests/kyg_rnaseq_read_tracks.py",
            coordinates="1-based, inclusive, on the contigs of construct_alignments/inputs/construct_contigs.fa; join rows give the last base left of the join (start = end)",
            sources=["construct_features r2.7 (cassette, vector)", "W2 tg6102_rna_join_references r1.0 (join positions, element sources)",
                     "WGS followup r1.0 R4 (J-b left arm corrected to chr6:90,528,973-90,534,206 with a 234 bp deletion after base 272)",
                     "GENCODE vM34 Ensembl_canonical exons projected onto chr6-derived excerpt segments"],
            caveats=["J-a A4 piece and the chr8 part are given with the approximate ends written in the W2 strand_note (~5679-5858)",
                     "the cDNA contig is built by the RNA side (kyg_rnaseq_genotype_build_ref.sh); it is not a WGS sequence"],
            columns=dict(contig="contig name", feature="element", start="1-based start", end="1-based end", strand="element orientation relative to the contig",
                         source_coord="GRCm39 or cassette/vector coordinates", note="source and remarks")),
            f, sort_keys=False, allow_unicode=True, width=120)
    with open(os.path.join(OUT, "join_read_blocks", "metadata", "metadata.yaml"), "w") as f:
        yaml.safe_dump(dict(
            bundle="join_read_blocks", request="kyg_mouse_tg_rnaseq_read_tracks r1.0 (T3; given with T1 as a cross-check and for the 'near' context)",
            date="2026-11-02", script="src/requests/kyg_rnaseq_read_tracks.py",
            source="construct_alignments/inputs/<sample>.construct.bam",
            joins={"5prime": "J-b 5000 and cDNA contig 205 (union, as in File 4)", "3prime": "J-b 7563", "J-a": "J-a 5000", "J-a2": "J-a 5045"},
            counted_as={"spanning": "one ungapped (N-free) segment covers >= 10 bp each side", "split": "consecutive N-separated segments on either side, each >= 10 bp",
                        "bridging_pair": "mates on opposite sides, neither crossing", "exon1_to_cre": "cDNA contig alignment from <= 172 to >= 215 (both boundaries)",
                        "near": f"not crossing; an alignment ends within {NEAR} bp left of the join or starts within {NEAR} bp right of it"},
            blocks="one row per N-separated segment (D/I do not split a block), all mapped records of the read in the slice BAM (both mates, secondary included; nh/hi/is_secondary given)",
            check="inputs/read_counts_by_counted_as.csv: distinct read_name per sample x join x counted_as; equals File 3/4 counts (see construct_alignments recount_check.csv). File 4 split_reads excludes reads already counted as spanning.",
            filters="unmapped, QC-fail and supplementary records excluded from the counting (same as Files 3-4); no MAPQ filter; duplicates not marked"),
            f, sort_keys=False, allow_unicode=True, width=120)


if __name__ == "__main__":
    main()
