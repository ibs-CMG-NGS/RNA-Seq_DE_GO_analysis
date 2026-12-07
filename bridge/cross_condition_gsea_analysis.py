#!/usr/bin/env python3
"""
Cross-Condition GSEA 비교 (docs/plan_cross_condition_go.md의 GO 버전을 GSEA 결과에 적용).

RNA-Seq_GO_GSEA_analysis가 비교쌍(조건)마다 만드는 final_gsea_results.xlsx(gene set
library별 시트)를 여러 조건에 걸쳐 대조해서:
  - 공통 term (여러 조건에서 일관되게 NES 양/음, FDR<cutoff)
  - 조건 특이 term (그 조건에만 유의하게 나타남)
을 gene set library별로 정리한다. 12_run_cross_condition_comparison.R(GO 버전)과
같은 로직이지만 입력이 GSEA xlsx이고 방향은 NES 부호로 판단한다는 점만 다르다.

사용법:
  python3 cross_condition_gsea_analysis.py \
    --result "10uM_H2O2_vs_Vehicle=../../RNA-Seq_GO_GSEA_analysis/results/pym-qc-pass_10uM_H2O2_vs_Vehicle_gsea/final_gsea_results.xlsx" \
    --result "1uM_H2O2_vs_Vehicle=../../RNA-Seq_GO_GSEA_analysis/results/pym-qc-pass_1uM_H2O2_vs_Vehicle_gsea/final_gsea_results.xlsx" \
    --result "GABA_vs_Vehicle=../../RNA-Seq_GO_GSEA_analysis/results/pym-qc-pass_GABA_vs_Vehicle_gsea/final_gsea_results.xlsx" \
    --fdr-cutoff 0.25 \
    --output-dir ../../RNA-Seq_GO_GSEA_analysis/results/pym-qc-pass_cross_condition
"""
import argparse
import math
from pathlib import Path

import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--result", "-r", action="append", required=True,
                    help="ComparisonName=path/to/final_gsea_results.xlsx (여러 번 지정)")
    p.add_argument("--fdr-cutoff", type=float, default=0.25, help="FDR q-val 컷오프 (기본 GSEA 관례 0.25)")
    p.add_argument("--min-conditions-common", type=int, default=None,
                    help="공통으로 인정할 최소 조건 수 (기본: round(조건수 * 0.75))")
    p.add_argument("--output-dir", "-o", required=True)
    return p.parse_args()


def load_all(results):
    """{comparison: {library: DataFrame(filtered, direction 컬럼 추가)}}"""
    data = {}
    all_libraries = set()
    for comparison, path in results:
        xl = pd.ExcelFile(path)
        data[comparison] = {}
        for lib in xl.sheet_names:
            df = xl.parse(lib)
            if "Term" not in df.columns or "NES" not in df.columns or "FDR q-val" not in df.columns:
                continue
            df = df.dropna(subset=["Term", "NES", "FDR q-val"]).copy()
            df["Direction"] = df["NES"].apply(lambda x: "UP" if x > 0 else "DOWN")
            data[comparison][lib] = df
            all_libraries.add(lib)
    return data, sorted(all_libraries)


def analyze_library(data, comparisons, library, fdr_cutoff, min_common, out_dir):
    # 조건별 (term -> best row) 유의 subset, FDR<cutoff만
    sig = {}
    for c in comparisons:
        df = data.get(c, {}).get(library)
        if df is None:
            sig[c] = pd.DataFrame(columns=["Term", "NES", "FDR q-val", "Direction"])
            continue
        sub = df[df["FDR q-val"] < fdr_cutoff]
        sig[c] = sub.sort_values("FDR q-val")

    counts = {c: len(sig[c]) for c in comparisons}
    print(f"  [{library}] 조건별 유의(FDR<{fdr_cutoff}) term 수: {counts}")

    # 통합 long-format
    rows = []
    for c in comparisons:
        for _, r in sig[c].iterrows():
            rows.append({"Term": r["Term"], "Comparison": c, "Direction": r["Direction"],
                         "NES": r["NES"], "FDR q-val": r["FDR q-val"]})
    if not rows:
        return
    all_df = pd.DataFrame(rows)

    # --- A. 공통 term (strict: 같은 방향으로만 등장) ---
    for direction in ["UP", "DOWN"]:
        dir_df = all_df[all_df["Direction"] == direction]
        opp_terms = set(all_df.loc[all_df["Direction"] != direction, "Term"])
        agg = (dir_df.groupby("Term")
               .agg(N_Conditions=("Comparison", "nunique"),
                    Conditions=("Comparison", lambda s: "; ".join(sorted(set(s)))),
                    Min_FDR=("FDR q-val", "min"))
               .reset_index()
               .sort_values(["N_Conditions", "Min_FDR"], ascending=[False, True]))
        loose = agg[agg["N_Conditions"] >= min_common]
        strict = loose[~loose["Term"].isin(opp_terms)]
        loose.to_csv(out_dir / f"common_{direction.lower()}_loose_{library}.csv", index=False)
        strict.to_csv(out_dir / f"common_{direction.lower()}_strict_{library}.csv", index=False)
        print(f"    common_{direction}: loose={len(loose)}, strict={len(strict)} (>= {min_common} conditions)")

    # --- B. 조건 특이(unique) term: 정확히 그 조건 하나에만 유의 ---
    term_condition_count = all_df.groupby("Term")["Comparison"].nunique()
    unique_terms = set(term_condition_count[term_condition_count == 1].index)
    for c in comparisons:
        sub = all_df[(all_df["Comparison"] == c) & (all_df["Term"].isin(unique_terms))]
        sub = sub.sort_values("FDR q-val")
        sub.to_csv(out_dir / f"unique_{c}_{library}.csv", index=False)
        print(f"    unique to {c}: {len(sub)}")


def main():
    args = parse_args()
    results = []
    for item in args.result:
        name, path = item.split("=", 1)
        results.append((name, path))
    comparisons = [c for c, _ in results]

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    min_common = args.min_conditions_common or round(0.75 * len(comparisons))
    print(f"조건 {len(comparisons)}개: {comparisons}")
    print(f"min_conditions_common = {min_common}, FDR cutoff = {args.fdr_cutoff}")

    data, libraries = load_all(results)
    print(f"gene set library {len(libraries)}개: {libraries}\n")

    for library in libraries:
        analyze_library(data, comparisons, library, args.fdr_cutoff, min_common, out_dir)

    print(f"\n완료. 결과 저장 위치: {out_dir}")


if __name__ == "__main__":
    main()
