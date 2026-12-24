<!--
HOW TO USE THIS TEMPLATE
========================
This is the master, project-independent version of the results README handed to
researchers alongside a project's output folder (see output/2026-08-prajitha-mouse-rna/README.md
for a filled-in example). To produce a project's README:

1. Copy this file to <output_dir>/README.md.
2. Fill in every {{PLACEHOLDER}} with real values from that project's config/data.
3. Delete any section marked "OPTIONAL — include only if ..." that doesn't apply to this
   project (e.g. remove the cross-condition section if enrichment.cross_condition.enabled
   is false, remove co-expression/time-series if neither is enabled, remove the fig_bundles
   section if export.fig_atlas_bundle.enabled is false).
4. If there are multiple pairwise comparisons, repeat the "pairwise/{{compare}}_vs_{{base}}/"
   block once per comparison, or describe it once generically and note that every
   comparison folder has the same layout (simplest when there are many comparisons).
5. Do not invent per-project numbers (gene counts, mapping rates, which GO sheets exist,
   etc.) — pull them from the actual generated files, or leave the general/conditional
   language as-is rather than guessing.
6. Remove this instructions comment block before delivering the final README.
-->

# {{PROJECT_NAME}} — RNA-seq Results Guide

Comparison(s): **{{COMPARISON_LABEL(S)}}** ({{SPECIES}}, n={{N_GROUP_A}} vs {{N_GROUP_B}}{{, ... one per comparison if there are several}})

This project has two stages of results, delivered together in the shared folder:

1. **`project_summary/`** — raw-read QC and count-matrix generation (upstream pipeline)
2. **Everything else at the top level** — differential expression (DE) and GO/KEGG
   enrichment analysis (downstream pipeline), built from the count matrix in `project_summary/`

If you only look at two files, make them **`project_summary/qc_report.html`** (were the
samples good enough to trust?) and **`summary_report.html`** (what did the analysis find?).

---

## 1. `project_summary/` — raw data QC & count matrix

*(OPTIONAL section — include only if this shared folder actually bundles the upstream
preprocessing output alongside the DE/GO results.)*

Produced by trimming (Cutadapt) → alignment (STAR) → gene-level counting (featureCounts) →
per-sample QC scoring, run once per sequencing file before any statistics are computed.

```
project_summary/
├── qc_report.html                # ★ Consolidated QC report — open this first
├── pipeline_qc_evaluation.txt/.json   # Same QC pass/fail table as qc_report.html, plain text/JSON
├── multiqc_report.html           # Standard MultiQC report (trimming/alignment/counting metrics per sample)
├── multiqc_report_data/          # Raw data behind multiqc_report.html (not meant to be opened directly)
├── methods_section.md            # Auto-generated Methods text for the raw-data processing steps
├── qc/                           # Per-sample FastQC reports (raw read quality) + fastqc_evaluation.txt/.json
└── counts/
    ├── counts_matrix_clean.csv   # ★ The gene x sample count matrix used as input to the DE analysis below
    ├── counts_matrix.txt         # Same counts, raw featureCounts output (includes Chr/Start/End/Length columns)
    └── counts_matrix.txt.summary # featureCounts assignment summary (how many reads were countable per sample)
```

**`qc_report.html` / `pipeline_qc_evaluation.txt`**: for every sequencing run, checks
adapter-trimming loss, STAR unique-mapping rate, STAR mismatch rate, and featureCounts
assignment rate against fixed thresholds, and marks each sample PASS / WARN / FAIL
("safe to use for DE analysis" or not). {{SUMMARIZE ACTUAL PASS/WARN/FAIL COUNTS HERE —
do not claim "all passed" unless the report actually says so.}}

{{IF SEQUENCING RUNS WERE RE-DONE / RENAMED / EXCLUDED BETWEEN THE RAW COUNT MATRIX AND
THE FINAL SAMPLE SHEET: note here which raw run(s) map to which final sample_id(s), and
which raw runs (if any) were not used in the final grouping. Omit this paragraph entirely
if every raw run in counts_matrix_clean.csv is used as-is in metadata.}}

---

## 2. DE / GO enrichment results (this folder)

```
{{PROJECT_NAME}}/
├── summary_report.html              # ★ One-page overview of the whole analysis — open this first
├── methods_section.md               # Ready-to-use Methods paragraph for this DE/GO analysis (auto-generated)
├── omnibus_test_results.csv         # Overall test for whether each gene differs across groups
├── global_pca_plot.png              # PCA of all samples (do groups separate cleanly?)
├── qc_plots/                        # Project-level QC plots
│   ├── pca_plot.png / pca_scree_plot.png
│   ├── sample_distance_heatmap.png  # Sample-to-sample similarity heatmap
│   ├── dispersion_plot.png          # DESeq2 dispersion estimate diagnostic
│   └── count_distribution_boxplot.png
├── seqviewer/                       # Data for the CMG-SeqViewer app (not meant to be opened manually)
├── logs/                            # Pipeline run logs (for troubleshooting only)
└── pairwise/
    └── {{compare}}_vs_{{base}}/     # All results for one comparison (one such folder per comparison)
        ├── final_de_results.csv/.xlsx            # ★ Differential expression summary
        ├── final_go_results.xlsx                 # ★ GO/KEGG enrichment summary
        ├── final_go_clustered_results.xlsx        # ★ GO results grouped by similar-gene-content clusters
        ├── final_go_rrvgo_clustered_results.xlsx  # ★ GO results semantically reduced (rrvgo)
        ├── volcano_plot.png                       # Volcano plot (log2FC vs significance)
        ├── normalized_counts.csv                  # Normalized expression per sample
        ├── config_used.yml                        # Exact settings used for this comparison
        ├── go_barplot_*.png, go_dotplot_*.png, kegg_dotplot_*.png   # Individual plots (BP/CC/MF x up/down/total)
        ├── go_enrichment_*.csv, kegg_enrichment_*.csv               # Raw GO/KEGG results per gene set x ontology
        ├── go_termcluster_*.csv/.png                                # Raw term-clustering data
        ├── go_rrvgo_*.csv/.png                                      # Raw semantic-reduction data
        ├── go_slim_*.csv/.png                                       # GO Slim (high-level category) rollup
        └── qc_plots/, logs/                                         # QC/logs specific to this comparison
```

> The **★-marked files** are the ones worth opening directly. Everything else
> (`go_enrichment_*`, `go_termcluster_*`, `go_rrvgo_*`, `go_slim_*`, etc.) is the
> intermediate data that the ★ summary files were built from — you don't need to open
> these unless you want to trace a specific number back to its source.

### `final_de_results.csv` / `final_de_results.xlsx` — differential expression
All {{TOTAL_GENE_COUNT}} genes tested for {{COMPARISON_LABEL}}, unfiltered.

- **DE_Results** sheet: `gene_id`, `symbol`, `baseMean` (mean expression), `log2FoldChange`
  (log2 of the {{GROUP_A}}/{{GROUP_B}} expression ratio; positive = higher in {{GROUP_A}}),
  `lfcSE` (standard error), `stat`, `pvalue`, `padj` (multiple-testing-adjusted p-value —
  **use this to call significance**), plus normalized expression for each sample
- **Normalized_Counts** sheet: normalized expression values only, per sample
- **Significant_Genes** sheet: pre-filtered to genes passing the padj/log2FC cutoff (fastest
  way to scan the headline results)
- The `.csv` has the same content as the DE_Results sheet, no Excel needed

### `final_go_results.xlsx` — GO/KEGG enrichment
GO (BP/CC/MF) and KEGG pathway enrichment run separately on the up-regulated,
down-regulated, and total significant gene sets.

- Sheet naming: `{UP|DOWN|TOTAL}_{BP|CC|MF}`, KEGG sheets are `KEGG_{UP|DOWN|TOTAL}`
- Columns: `GO ID` / `GO Term`, `Gene Ratio` / `Background Ratio`, `P-value` /
  `Adjusted P-value` / `Q-value` (**judge significance by Adjusted P-value**), `Gene Count`,
  `Gene Symbols`
- `Analysis_Info` sheet records the cutoffs used
- {{DESCRIBE WHICH SHEETS ARE ACTUALLY PRESENT/ABSENT FOR THIS PROJECT, IF NOTABLE}} — a
  missing sheet simply means that gene-set/ontology combination had no significant terms.

### `final_go_clustered_results.xlsx` — GO term clustering
Groups GO terms from the file above that share a very similar set of genes under one
`cluster_id`. Terms in the same cluster are usually different names for essentially the
same biological signal, so when reporting results, picking one representative term per
cluster avoids redundancy. {{NOTE WHICH SHEETS EXIST FOR THIS PROJECT, IF NOTABLE.}}

### `final_go_rrvgo_clustered_results.xlsx` — semantic GO reduction (rrvgo)
Similar purpose to the file above, but terms are grouped by semantic similarity in the GO
hierarchy rather than by shared genes. The `Representative Term` column is the higher-level
concept that best represents each group. {{NOTE WHICH SHEETS EXIST FOR THIS PROJECT, IF
NOTABLE.}}

---

## 3. Multi-comparison features

*(OPTIONAL section — include only the subsections that are actually enabled for this
project; delete the rest. All of these require 2+ pairwise comparisons.)*

### `cross_condition/` — cross-condition GO comparison
*(Include only if `enrichment.cross_condition.enabled: true`.)*
Compares the GO/KEGG results across all of this project's comparisons to find terms that
are consistently up/down everywhere (`common_*` files), terms whose direction flips between
groups of conditions (`flip_*`), terms unique to a specific condition or condition group
(`exclusive_*`), and terms that go both directions within the same group (`mixed_*`).
`final_cross_condition_go_results.xlsx` aggregates all of these into one workbook; the
`cross_condition_*.png` files are the corresponding heatmap/dot plot/UpSet visualizations.

### `time_series/` — time-course pattern analysis
*(Include only if `de_analysis.time_series.enabled: true`.)*
Uses maSigPro to test which genes change significantly over the time axis (not just at any
single timepoint), then groups the significant genes into `cluster_id` patterns.
`time_series_significant_genes.csv` lists every significant gene with its cluster and
expression value per sample; `final_go_results.xlsx` / `final_go_clustered_results.xlsx` /
`final_go_rrvgo_clustered_results.xlsx` are the same three summary workbooks as above, but
computed per time-course cluster instead of per up/down/total.

### `coexpression_modules/` — co-expression module analysis
*(Include only if `de_analysis.coexpression_modules.enabled: true`.)*
Uses DEGreport::degPatterns to group genes that move together across all conditions
(regardless of a time axis) into `module_id` co-expression modules.
`coexpression_module_assignments.csv` lists every gene with its module and expression value
per sample; the same three GO summary workbooks as above are provided per module.

### `fig_bundles/` — figure-pipeline data bundles
*(Include only if `export.fig_atlas_bundle.enabled: true`.)*
Not meant for direct use by researchers — this is machine-readable data prepared for a
separate figure-rendering pipeline (fig-atlas), repackaging the results above (volcano,
GO cluster dot plots, GO/KEGG bar charts, rrvgo treemaps, cross-condition heatmaps/dot
plots/UpSet, and — if `time_series`/`coexpression_modules` are enabled — per-cluster/module
heatmaps) into a standard folder+column contract. Safe to ignore unless you are the person
assembling publication figures from this project.

---

## Notes
- {{IF THIS PROJECT HAS ONLY ONE COMPARISON: "This project has a single comparison, so
  cross-condition comparison and co-expression/time-course module analysis (features used
  in multi-comparison projects) do not apply here." — OTHERWISE delete this line and make
  sure the relevant subsections in section 3 are filled in and kept.}}
- Opening `summary_report.html` in a browser gives a visual, one-page version of the DE/GO
  summary above.
