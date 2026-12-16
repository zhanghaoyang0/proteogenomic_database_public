# 09 Downstream analyses, figures and tables

Analyses that build on the fine-mapped signals, and the scripts behind every figure and
supplementary table ([list](../../docs/figures_and_tables.md)). The numeric prefix groups an
analysis with its figure script.

| Prefix | Module |
|---|---|
| `00` | Analysed assays, sample counts, GWAS quality metrics |
| `01` | pQTL architecture, replication, *trans* hotspots |
| `02` | Protein features and pQTLs |
| `03` | Shared and single-fluid signals, functional annotation |
| `04` | Tissue and cell-type context, brain pQTLs |
| `05` | Protein–disease associations, drug targets |
| `06` | Supplementary tables |
| `07`, `09` | Comparison with previous pQTL studies, *LRRC25* locus |
| `10` | Cross-fluid comparison and its sensitivity analyses |
| `11`, `12` | Clinical associations |
| `13` | Olink–SomaScan comparison |
| `14` | *trans*-hotspot effects across fluids |
| `15` | Global protein levels and the albumin quotient |
| `16` | Statistical tests reported in the text |

`overview_plot.R` draws the panels of Fig. 1. `lib/` holds the helpers, thresholds and figure
style of this folder.

**Individual-level data.** Scripts in `local/` use individual-level BioFINDER data and write
only summary statistics. All other scripts use summary-level results.

**Order.** Scripts run in order of their prefix, with two exceptions:
`local/10a_fluid_heterogeneity.R` runs before `04d_brain_pqtl.R`, `10f_paired_sensitivity.R`
and the figures that show its classes, and `13_somascan_olink_plasma.R` runs before
`01d_plot.R`.

**Signal classes.** The code and the paper use different names:

| Paper | Code |
|---|---|
| Shared | `shared` |
| Divergent | `effect-specific` |
| Concordant | `attenuated`, `detection-limited` |
| Undetermined | `unresolved` |
