"""kyg_rnaseq_donor_cis_scan.py -- File 2 후속: TG에서 non-B6 비율이 0.5에서 일관되게 벗어나는 유전자.

요청서 r1.1 File 2 '기대와 해석' 3번째 항목(cis 발현 차이 후보)에 답한다.
입력: donor_allele_counts/inputs/data.csv (WASP 적용 counts). 출력: donor_allele_counts/inputs/cis_candidates.csv
- 엑손 W1 위치(gene_summary와 같은 위치 집합), Naf1 탠덤 반복과 WT에서 non-B6 비율 >= 0.2인 위치(RNA 산물 의심) 제외
- 유전자 x TG 샘플 합계, 세 마리 합계로 이항검정(p=0.5), BH 보정
- candidate: FDR < 0.05, |pooled fraction - 0.5| >= 0.15, TG 세 마리 모두 같은 방향, 마리당 >= 10 reads
"""
import pandas as pd, numpy as np
from math import lgamma, log, exp


def binom_p(k, n):
    """양측 정확 이항검정 (p = 0.5): P(X)가 관측 확률 이하인 모든 X의 합. scipy 없이 계산."""
    lp = [lgamma(n + 1) - lgamma(i + 1) - lgamma(n - i + 1) - n * log(2) for i in range(n + 1)]
    return min(1.0, sum(exp(v) for v in lp if v <= lp[k] + 1e-9))


def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty_like(q); out[o] = np.minimum(q, 1); return out
B = "raw_data/kyg-mouse-tg-transcriptome/donor_allele_counts/inputs/"
EXONIC = {"CDS", "UTR5", "UTR3", "exon", "ncRNA_exon"}
d = pd.read_csv(B + "data.csv", low_memory=False)
d = d[d.nonb6_allele.isin(["ref", "alt"]) & (d.source == "W1") & ~d.naf1_tandem_repeat]
a = d.nonb6_allele == "alt"
d["nb"] = np.where(a, d.alt_reads, d.ref_reads); d["b6"] = np.where(a, d.ref_reads, d.alt_reads)
w = d[d.group == "WT"].groupby("pos")[["nb", "b6"]].sum()
wt_art = set(w.index[(w.nb + w.b6 >= 20) & (w.nb / (w.nb + w.b6) >= 0.2)])
feats = set(d.feature.dropna().unique())
d = d[d.feature.isin(EXONIC | {f for f in feats if "UTR" in f or "CDS" in f or "exon" in f})]
d = d[~d.pos.isin(wt_art)]
d = d.assign(gene_name=d.gene_name.str.split(";")).explode("gene_name")
tg = d[d.group == "TG"].groupby(["gene_name", "sample_id"])[["nb", "b6"]].sum().reset_index()
rows = []
for g, x in tg.groupby("gene_name"):
    nb, tot = int(x.nb.sum()), int((x.nb + x.b6).sum())
    if tot == 0: continue
    fr = (x.nb / (x.nb + x.b6)).where(x.nb + x.b6 > 0)
    blk = d[d.gene_name == g].block_class.dropna().unique()
    rows.append({"gene_name": g, "block_class": ";".join(sorted(blk)), "n_sites": d[(d.gene_name == g)].pos.nunique(),
                 "tg_nonb6_reads": nb, "tg_total_reads": tot, "tg_nonb6_fraction": round(nb / tot, 4),
                 **{f"frac_{s}": (round(v, 4) if pd.notna(v) else np.nan) for s, v in zip(x.sample_id, fr)},
                 "min_reads_per_tg": int((x.nb + x.b6).min()) if len(x) == 3 else 0,
                 "same_direction_all3": bool(len(x) == 3 and ((fr > 0.5).all() or (fr < 0.5).all())),
                 "p_binom": binom_p(nb, tot)})
r = pd.DataFrame(rows)
r["fdr"] = bh(r.p_binom)
r["candidate"] = (r.fdr < 0.05) & ((r.tg_nonb6_fraction - 0.5).abs() >= 0.15) & r.same_direction_all3 & (r.min_reads_per_tg >= 10)
r = r.sort_values(["candidate", "fdr"], ascending=[False, True])
r.to_csv(B + "cis_candidates.csv", index=False)
print("excluded WT-artefact sites:", sorted(wt_art))
print("genes tested:", len(r), "median TG fraction (genes >=30 reads):", r[r.tg_total_reads >= 30].tg_nonb6_fraction.median())
print(r[r.candidate].drop(columns=["p_binom"]).to_string(index=False))
for g in ["Naf1", "Tma16", "Marchf1", "Npy1r", "Npy5r"]:
    print(r[r.gene_name == g][["gene_name", "tg_nonb6_fraction", "tg_total_reads", "fdr", "candidate"]].to_string(index=False, header=False))
