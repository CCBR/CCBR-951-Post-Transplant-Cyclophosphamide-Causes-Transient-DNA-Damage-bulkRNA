# CCBR-951 bulk RNA-seq analysis (PTCy, liver)

Downstream analysis code for the bulk RNA-seq data in *Post-transplant cyclophosphamide causes
transient DNA damage …* (Cancer Discovery, manuscript CD-26-2622). The workflow starts from the
gene-level raw count matrix deposited in GEO (GSEXXXXX) and reproduces the differential-expression
and gene-set enrichment results shown in Figure 4B, 4C, 4E, 4F and Supplementary Figures S8–S9.

The single-cell RNA-seq analysis for the same manuscript is in a separate repository and capsule:
[CCBR-951 … scRNA](https://github.com/CCBR/CCBR-951-Post-Transplant-Cyclophosphamide-Causes-Transient-DNA-Damage-scRNA-).

## Layout (Code Ocean capsule structure)

```
code/          analysis scripts; `run` is the entry point
  R/common.R   shared paths and constants
data/          inputs (see data/README.md)
environment/   postInstall: package installation for the capsule environment
results/       created by the run (not tracked)
```

## Running

On Code Ocean: **Reproducible Run** (the file to run is `code/run`).

Locally (R 4.4, Bioconductor 3.20; install packages as in `environment/postInstall`):

```sh
cd code
./run          # writes ../results/ ; set CCBR951_RESULTS to write elsewhere
```

Runtime is a few minutes on 4 CPUs and < 4 GB RAM.

## Workflow

| Stage | What it does | Main outputs (`results/`) | Manuscript |
|---|---|---|---|
| `01_deg_limma_voom.R` | MOSuite: clean raw counts, filter low-expression genes (MOSuite defaults), limma-voom (quantile normalization) with design `~ 0 + Group + Batch`; contrasts LT7−LC7 and LT21−LC21 | `tables/DEG_limma_voom_Group_plus_Batch.csv`, `tables/DEG_LT7-LC7_LT21-LC21_long.csv` | Fig 4B (and inputs to all GSEA/IPA) |
| `02_gsea_mouse_msigdb.R` | Preranked GSEA (fgseaMultilevel; rank = limma t; min/max size 15/500; seed 20260930) on mouse MSigDB 2023.2 Hallmark and GO; BH FDR within each collection | `tables/GSEA_mouse_MSigDB_2023.2_Hallmark_GO.csv` | Fig 4C, 4E/F, S9 |
| `03_gsea_human_hallmark_S8.R` | Map mouse genes to human orthologs, GSEA on human MSigDB 2023.2 Hallmark (fgsea, 10,000 permutations, min size 5) | `tables/GSEA_human_Hallmark_orthologs_FigS8.csv` | Fig S8 |
| `04_fig4B_volcano.R` | Volcano plots (p < 0.05, \|log2FC\| ≥ 1), labelling the genes discussed in the text plus the top 5 by p-value | `figures/Fig4B_volcano/` | Fig 4B |
| `05_fig4EF_enrichment.R` | Enrichment plots for Hallmark oxidative phosphorylation and glycolysis | `figures/Fig4EF_enrichment/` | Fig 4E, 4F |
| `06_figure_pathway_lists.R` | Pathways plotted in the figures (FDR < 0.05; 4C: all mouse Hallmark; S8: all human Hallmark; S9: top 10 up/down by NES per GO subcollection) | `tables/figure_pathway_lists/` | Fig 4C, S8, S9 |

`results/logs/` contains one log per stage, `run_summary.tsv` and `session_info.txt`.

## Upstream processing (not run here)

Paired-end reads (Illumina HiSeq 4000) were trimmed with Cutadapt 1.18, aligned to mm10 with
STAR 2.6.1 (two-pass) and quantified against GENCODE M9 with RSEM 1.2.31; see the manuscript
Methods. Raw reads and the count matrix are in GEO (GSEXXXXX). 5 of 57 libraries failed
upstream QC and are excluded; the 52 retained samples are those in `data/`.

## Not included

Ingenuity Pathway Analysis (Figure 4D, S10) uses proprietary QIAGEN software; its input was the
DEG table produced by stage 01. The Supplementary Figure S7 heatmap (voom-normalized,
ComBat-adjusted expression for visualization only) is not regenerated in this capsule. Final figure layout and typography were finished outside R.

## Key software

R 4.4, MOSuite ([CCBR/MOSuite](https://github.com/CCBR/MOSuite) commit `7ac1994`), limma, edgeR,
fgsea, EnhancedVolcano, ggplot2. Exact versions of a run are recorded in `results/logs/session_info.txt`.

## License

Code: MIT License (see `LICENSE`). Data: the count matrix is also deposited in GEO (GSEXXXXX);
MSigDB gene sets are distributed under CC BY 4.0 (see `data/README.md`).
