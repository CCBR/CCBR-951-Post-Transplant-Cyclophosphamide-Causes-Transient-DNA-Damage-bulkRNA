# Input data

| File | Contents |
|---|---|
| `ccbr951_bulk_raw_counts_52samples.csv` | Gene-level RSEM expected counts (mm10, GENCODE M9), unmodified, for the 52 samples analysed. One row per gene (`GeneName`), one column per sample. This is the same matrix deposited as the processed file in GEO (GSEXXXXX). |
| `ccbr951_bulk_sample_metadata.csv` | One row per sample: `Sample` (matches count columns), `Group` (tissue_condition_day), `Batch` (A/B), `drug_exposure` (day), `Label` (sequencing library ID), `cust1` (upstream QC status; all `pass`). |
| `msigdb_v2023_2_hallmark_go_subset.tsv.gz` | MSigDB 2023.2 gene sets used for GSEA: mouse (`MSigDB_2023.2.Mm`) MH Hallmark and M5 GO BP/CC/MF, and human (`MSigDB_2023.2.Hs`) H Hallmark. Columns: `pathways_database`, `species`, `collection`, `gene_set_name`, `gene_symbol`. |
| `mouse_to_human_orthologs_l2psupp_0.0-14.csv` | Mouse-to-human gene symbol map used for the human Hallmark analysis (Figure S8), exported with `l2psupp::m2h()` (l2psupp 0.0-14), first human symbol per mouse gene. Blank `human_gene` = no ortholog. |
| `reference_R4.4.3/` | Reference outputs of the published analysis (R 4.4.3, Bioconductor 3.20): DEG and GSEA tables, figure pathway lists, Figure 4B labels and Figure 4E/4F statistics, in the same format the workflow writes. Used only by `07_compare_to_reference.R`. |

## Group codes

| `Group` | Short code | Meaning |
|---|---|---|
| `Liver_Ctrl_7` / `Liver_Ctrl_21` | LC7 / LC21 | Liver, PBS control, day 7 / 21 |
| `Liver_Treatment_7` / `Liver_Treatment_21` | LT7 / LT21 | Liver, PTCy, day 7 / 21 |
| `Liver_Ctrl_3`, `Spleen_Ctrl_0` | LC3, SC0 | Other groups; included in the model fit but not in the reported contrasts |

## Gene set licence

MSigDB gene sets are © Broad Institute and UC San Diego, distributed under
[Creative Commons Attribution 4.0](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp).
Cite: Liberzon A, et al. *Cell Syst* 2015;1:417–425 and Castanza AS, et al. *Nat Methods* 2023;20:1661–1673.
