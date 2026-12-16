# Figures and tables

The script that writes each figure and table of the paper. Unless a path is given,
scripts are in [`code/09_statistical_analysis`](../code/09_statistical_analysis/); those in
`local/` use individual-level data.

## Main figures

| Item | Content | Script |
|---|---|---|
| Fig. 1 | Study overview | [`overview_plot.R`](../code/09_statistical_analysis/overview_plot.R) (panels, assembled by hand) |
| Fig. 2 | pQTL architecture, *trans* hotspots | [`01d_plot.R`](../code/09_statistical_analysis/01d_plot.R) |
| Fig. 3 | Previously unreported CSF *cis*-pQTLs, *LRRC25* | [`09h_plot_novelty.R`](../code/09_statistical_analysis/09h_plot_novelty.R) |
| Fig. 4 | Cross-fluid effects and regulatory context | [`03c_plot_annotation.R`](../code/09_statistical_analysis/03c_plot_annotation.R) |
| Fig. 5 | Protein–disease associations | [`05c_plot.R`](../code/09_statistical_analysis/05c_plot.R) |
| Fig. 6 | Genetic and clinical differences between CSF and plasma | [`12e_plot_clinical_overview.R`](../code/09_statistical_analysis/12e_plot_clinical_overview.R) |

## Supplementary Figures

| Item | Content | Script |
|---|---|---|
| Supplementary Fig. 1 | Replication across cohorts, studies and amyloid status | [`09h_plot_novelty.R`](../code/09_statistical_analysis/09h_plot_novelty.R) |
| Supplementary Fig. 2 | Protein features | [`02_protein_features.R`](../code/09_statistical_analysis/02_protein_features.R) |
| Supplementary Fig. 3 | Cross-fluid effects of the *trans*-pQTL hotspots | [`14b_plot_trans_hotspot_effects.R`](../code/09_statistical_analysis/14b_plot_trans_hotspot_effects.R) (data from [`14a_trans_hotspot_effects.R`](../code/09_statistical_analysis/14a_trans_hotspot_effects.R)) |
| Supplementary Fig. 4 | Shared and single-fluid signals | [`03c_plot_annotation.R`](../code/09_statistical_analysis/03c_plot_annotation.R) (panels from [`lib/paired_panels.R`](../code/09_statistical_analysis/lib/paired_panels.R)) |
| Supplementary Fig. 5 | Effects of the global CSF protein level and albumin quotient lead variants | [`15b_plot_global_level_loci.R`](../code/09_statistical_analysis/15b_plot_global_level_loci.R) (data from [`local/15_global_level_gwas.R`](../code/09_statistical_analysis/local/15_global_level_gwas.R)) |
| Supplementary Fig. 6 | Colocalization across tissues and cell types | [`04c_plot_tissue_context.R`](../code/09_statistical_analysis/04c_plot_tissue_context.R) |
| Supplementary Fig. 7 | Protein–disease support by category | [`05c_plot.R`](../code/09_statistical_analysis/05c_plot.R) |

## Supplementary Tables

Supplementary Tables 2, 3, 12 and 20 are assembled in the manuscript source from the
outputs of the scripts listed.

| Item | Content | Script |
|---|---|---|
| Supplementary Table 1 | All credible sets, replication and novelty | [`06_supplementary_tables.R`](../code/09_statistical_analysis/06_supplementary_tables.R) (novelty from [`07b_novelty_scan.R`](../code/09_statistical_analysis/07b_novelty_scan.R), Western replication from [`07c_western_replication.R`](../code/09_statistical_analysis/07c_western_replication.R)) |
| Supplementary Table 2 | Discovery and replication counts | [`01a_pqtl_data.R`](../code/09_statistical_analysis/01a_pqtl_data.R) |
| Supplementary Table 3 | *trans*-pQTL hotspots | [`01b_hotspot_data.R`](../code/09_statistical_analysis/01b_hotspot_data.R), [`01c_hotspot_enrichment.R`](../code/09_statistical_analysis/01c_hotspot_enrichment.R) |
| Supplementary Table 4 | Paired-fluid effects | [`local/10a_fluid_heterogeneity.R`](../code/09_statistical_analysis/local/10a_fluid_heterogeneity.R) |
| Supplementary Table 5 | Albumin quotient | [`10h_albumin_summary.R`](../code/09_statistical_analysis/10h_albumin_summary.R) |
| Supplementary Table 6 | GWAS of global protein levels and the albumin quotient | [`local/15_global_level_gwas.R`](../code/09_statistical_analysis/local/15_global_level_gwas.R) |
| Supplementary Table 7 | Tissue and cell-type colocalization | [`06_supplementary_tables.R`](../code/09_statistical_analysis/06_supplementary_tables.R) |
| Supplementary Table 8 | Brain pQTL effects | [`04d_brain_pqtl.R`](../code/09_statistical_analysis/04d_brain_pqtl.R) |
| Supplementary Table 9 | Brain pQTL colocalization | [`04d_brain_pqtl.R`](../code/09_statistical_analysis/04d_brain_pqtl.R) |
| Supplementary Table 10 | Protein–disease MR and colocalization | [`06_supplementary_tables.R`](../code/09_statistical_analysis/06_supplementary_tables.R) |
| Supplementary Table 11 | Drug targets | [`05b_drug_support.py`](../code/09_statistical_analysis/05b_drug_support.py) |
| Supplementary Table 12 | Numbers of clinical associations per fluid | [`local/12_fluid_clinical.R`](../code/09_statistical_analysis/local/12_fluid_clinical.R), [`12g_amyloid_sensitivity.R`](../code/09_statistical_analysis/12g_amyloid_sensitivity.R) |
| Supplementary Table 13 | Clinical association results | [`local/12_fluid_clinical.R`](../code/09_statistical_analysis/local/12_fluid_clinical.R) |
| Supplementary Table 14 | Clinical summary per protein | [`12b_fluid_clinical_summary.R`](../code/09_statistical_analysis/12b_fluid_clinical_summary.R), [`12f_pathology_proteins.R`](../code/09_statistical_analysis/12f_pathology_proteins.R) |
| Supplementary Table 15 | Between-fluid differences in clinical associations by A/T stage | [`12f_pathology_proteins.R`](../code/09_statistical_analysis/12f_pathology_proteins.R) |
| Supplementary Table 16 | Subcortical volumes of the representative proteins | [`12e_plot_clinical_overview.R`](../code/09_statistical_analysis/12e_plot_clinical_overview.R) |
| Supplementary Table 17 | Clinical associations of the representative proteins | [`local/11c_snp_clinical.R`](../code/09_statistical_analysis/local/11c_snp_clinical.R) |
| Supplementary Table 18 | GWAS sample size and genomic inflation | [`00b_gwas_qc.R`](../code/09_statistical_analysis/00b_gwas_qc.R) |
| Supplementary Table 19 | Panels and GWAS sample sizes per cohort | [`00b_gwas_qc.R`](../code/09_statistical_analysis/00b_gwas_qc.R) |
| Supplementary Table 20 | External resources | [`collect_trait_info.R`](../code/06_external_data/collect_trait_info.R), [`metabrain_clean.R`](../code/06_external_data/metabrain_clean.R) |
| Supplementary Table 21 | Clinical sample | [`local/12d_clinical_sample.R`](../code/09_statistical_analysis/local/12d_clinical_sample.R) |
