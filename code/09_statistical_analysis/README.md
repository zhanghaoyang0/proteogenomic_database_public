# 09 Downstream analyses, figures and tables

The analyses that build on the fine-mapped signals, and the scripts that draw every
figure and write every supplementary table. The numeric prefix groups an analysis with
its figure script (for example `05a`–`05h`, protein–disease support). The main
[README](../../README.md#figures-and-tables) maps each figure and table to its script.

Scripts in [`local/`](local/) use individual-level BioFINDER data, loaded through
[`lib/local_data.R`](lib/local_data.R), and write only per-protein summary statistics.
All other scripts here use summary-level results.

Order exceptions: [`local/10a_fluid_heterogeneity.R`](local/10a_fluid_heterogeneity.R)
runs before `04d`, `10f` and the figures that show its classes, and
[`13_somascan_olink_plasma.R`](13_somascan_olink_plasma.R) runs before
[`01d_plot.R`](01d_plot.R).

## 00 Assays, samples, GWAS QC

| Script | Role |
|---|---|
| [`00_dedup_assays.R`](00_dedup_assays.R) | Analysed assays, one per protein and fluid |
| [`00b_gwas_qc.R`](00b_gwas_qc.R) | GWAS sample size and genomic inflation per assay |
| [`local/00c_sample_counts.R`](local/00c_sample_counts.R) | Participants per cohort and fluid |
| [`local/00d_cohort_kinship.sh`](local/00d_cohort_kinship.sh) | Relatedness within and between BioFINDER-1 and BioFINDER-2 |

## 01 pQTL architecture, replication, *trans* hotspots

| Script | Role |
|---|---|
| [`01a_pqtl_data.R`](01a_pqtl_data.R) | Discovery and replication counts and summaries |
| [`01b_hotspot_data.R`](01b_hotspot_data.R) | *trans* loci, hotspots, candidate regulators |
| [`01c_hotspot_enrichment.R`](01c_hotspot_enrichment.R) | Gene-set enrichment of hotspot targets |
| [`01d_plot.R`](01d_plot.R) | pQTL architecture figure |
| [`lib/hotspot_panels.R`](lib/hotspot_panels.R) | *trans*-hotspot panel |
| [`lib/repl_panel.R`](lib/repl_panel.R) | BioFINDER-2 versus BioFINDER-1 effect panel |

## 02 Protein features

| Script | Role |
|---|---|
| [`02_protein_features.R`](02_protein_features.R) | Protein features versus carrying a pQTL, and versus shared or single-fluid regulation; their figure |

## 03 Functional annotation, shared and single-fluid signals

| Script | Role |
|---|---|
| [`03_fluid_specificity.R`](03_fluid_specificity.R) | Shared and single-fluid credible sets |
| [`03b_variant_annotation.R`](03b_variant_annotation.R) | VEP consequence classes, chromatin-state enrichment |
| [`03c_plot_annotation.R`](03c_plot_annotation.R) | Cross-fluid and regulatory-context figure |

## 04 Tissue and cell-type context, brain pQTLs

| Script | Role |
|---|---|
| [`04_protein_tissue.R`](04_protein_tissue.R) | GTEx and MetaBrain colocalization summaries |
| [`04b_protein_celltype.R`](04b_protein_celltype.R) | SingleBrain cell-type summaries |
| [`04c_plot_tissue_context.R`](04c_plot_tissue_context.R) | Tissue-context figure |
| [`04d_brain_pqtl.R`](04d_brain_pqtl.R), [`04d_brain_pqtl_extract.sh`](04d_brain_pqtl_extract.sh), [`lib/brain_pqtl_filter.awk`](lib/brain_pqtl_filter.awk) | Brain pQTL lookup and colocalization |
| [`lib/eqtl_coloc_scope.R`](lib/eqtl_coloc_scope.R) | Loading and scope of the eQTL colocalizations |

## 05 Protein–disease support, drug targets

| Script | Role |
|---|---|
| [`05a_disease_data.R`](05a_disease_data.R) | Pairs supported by MR and colocalization, by fluid and category |
| [`05b_drug_support.py`](05b_drug_support.py) | Drug support of the pairs |
| [`05c_plot.R`](05c_plot.R) | Protein–disease figures |
| [`05d_link_matrix.R`](05d_link_matrix.R) | Protein–disease links by fluid |
| [`05e_joint_iv_match.R`](05e_joint_iv_match.R) | MR instruments versus colocalizing loci |
| [`05f_locus_data.R`](05f_locus_data.R), [`05g_locus_plot.R`](05g_locus_plot.R) | Locus plots of protein–disease examples |
| [`05h_ad_gwas.R`](05h_ad_gwas.R) | Colocalization with the Alzheimer's disease GWAS |
| [`05i_case_data.R`](05i_case_data.R) | Supported pairs without a prior report |

## 06 Supplementary tables

| Script | Role |
|---|---|
| [`06_supplementary_tables.R`](06_supplementary_tables.R) | Supplementary tables of credible sets, colocalization and protein–disease results |

## 07, 09 Comparison with previous pQTL studies

| Script | Role |
|---|---|
| [`07a_novelty_refs.R`](07a_novelty_refs.R) | Reference tables of published pQTLs |
| [`07b_novelty_scan.R`](07b_novelty_scan.R) | Matching against the references, novelty classes |
| [`07c_western_download.sh`](07c_western_download.sh), [`07c_western_replication.R`](07c_western_replication.R) | Replication in Western et al. 2026 |
| [`09a_novel_candidates.R`](09a_novel_candidates.R) | CSF associations without a prior report |
| [`09d_novel_evidence.R`](09d_novel_evidence.R) | Supporting evidence for these associations |
| [`09e_novel_vs_known.R`](09e_novel_vs_known.R) | Unmatched versus matched associations |
| [`09f_lrrc25_locus.R`](09f_lrrc25_locus.R), [`09g_lrrc25_alleles.R`](09g_lrrc25_alleles.R) | *LRRC25* locus and allele alignment across AD, CSF, plasma and microglial eQTL |
| [`09h_plot_novelty.R`](09h_plot_novelty.R) | Novelty and replication figures |

## 10 Cross-fluid comparison

| Script | Role |
|---|---|
| [`local/10a_fluid_heterogeneity.R`](local/10a_fluid_heterogeneity.R) | Paired-fluid models and signal classes |
| [`local/10b_pqtl_context.R`](local/10b_pqtl_context.R) | Effect modification by amyloid status |
| [`10f_paired_sensitivity.R`](10f_paired_sensitivity.R) | NPX and BioFINDER-1 sensitivity analyses |
| [`local/10g_albumin_quotient.R`](local/10g_albumin_quotient.R), [`10h_albumin_summary.R`](10h_albumin_summary.R) | Albumin-quotient models and comparison |
| [`lib/regulatory_panels.R`](lib/regulatory_panels.R) | Regulatory-context panels |
| [`lib/paired_panels.R`](lib/paired_panels.R) | Cross-fluid panels |

The signal classes carry different names in the code and in the paper:

| Paper | Code |
|---|---|
| Shared | `shared` |
| Divergent | `effect-specific` |
| Concordant | `attenuated`, `detection-limited` |
| Undetermined | `unresolved` |

## 11, 12 Clinical associations

| Script | Role |
|---|---|
| [`local/12_fluid_clinical.R`](local/12_fluid_clinical.R) | Joint and single-fluid clinical models |
| [`local/12d_clinical_sample.R`](local/12d_clinical_sample.R) | Participants, observations and events per outcome |
| [`12b_fluid_clinical_summary.R`](12b_fluid_clinical_summary.R) | Association counts, heterogeneity, correlation with the genetic difference |
| [`12f_pathology_proteins.R`](12f_pathology_proteins.R) | Proteins by A/T stage |
| [`12g_amyloid_sensitivity.R`](12g_amyloid_sensitivity.R) | Amyloid PET sensitivity analysis |
| [`local/11a_snp_brain.R`](local/11a_snp_brain.R), [`local/11c_snp_clinical.R`](local/11c_snp_clinical.R) | Brain structure, cognition and progression models for the example proteins |
| [`12e_plot_clinical_overview.R`](12e_plot_clinical_overview.R) | Clinical figures; subcortical regions of the representative proteins |
| [`lib/local_outcomes.R`](lib/local_outcomes.R), [`lib/brain_maps.R`](lib/brain_maps.R) | Outcome definitions; brain-map panels |

## 13 Olink–SomaScan comparison

| Script | Role |
|---|---|
| [`13_somascan_olink_plasma.R`](13_somascan_olink_plasma.R) | Plasma Olink versus SomaScan pQTLs in BioFINDER-2 |

## 14 *trans*-hotspot effects across fluids

| Script | Role |
|---|---|
| [`14a_trans_hotspot_effects.R`](14a_trans_hotspot_effects.R), [`14b_plot_trans_hotspot_effects.R`](14b_plot_trans_hotspot_effects.R) | Effect of each hotspot's variant on every protein assayed in both fluids, and its figure |

## 15 Global protein level

| Script | Role |
|---|---|
| [`local/15_global_level_gwas.R`](local/15_global_level_gwas.R) | GWAS of the global CSF and plasma protein levels and of the albumin quotient |

## 16 Tests reported in the text

| Script | Role |
|---|---|
| [`16_text_tests.R`](16_text_tests.R) | Tests behind statements in the text that no other script computes: the stricter single-fluid call (sensitivity analysis of `local/10a`), the brain pQTL Fisher and binomial tests and the colocalization Fisher test (`04d`), and protein–disease associations with weaker support in the other fluid (`05a`) |

## Other

| Script | Role |
|---|---|
| [`overview_plot.R`](overview_plot.R) | Study-overview panels (Fig. 1, assembled by hand) |
| [`lib/common.R`](lib/common.R) | Shared helpers and thresholds of this folder |
| [`lib/cs_signals.R`](lib/cs_signals.R) | Signal identifiers after credible-set deduplication; study-wide *trans* threshold |
| [`lib/fig_theme.R`](lib/fig_theme.R) | Shared figure style |
