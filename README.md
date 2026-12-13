# BioFINDER Proteogenomic Database

Analysis code for the BioFINDER proteogenomic study of cerebrospinal fluid (CSF)
and plasma proteins. pQTLs were mapped in BioFINDER-2, replicated in BioFINDER-1,
fine-mapped, compared between the two fluids in the same participants, and linked
to gene expression, disease and clinical outcomes through colocalization,
Mendelian randomization and clinical association models. The methods are described
in the paper; this repository holds the code that implements them.

Results can be browsed at https://biofindertools.med.lu.se/proteogenomic.

![Study overview](figures/overview.png)

## Cohorts and data

|  | BioFINDER-2 (discovery) | BioFINDER-1 (replication) |
|---|---|---|
| Analysis sample | 1,809 (1,771 CSF, 1,526 plasma, 1,488 both) | 1,485 (1,484 CSF, 1,477 plasma, 1,476 both) |
| Genotyping | Illumina GSA-MDA v3, TOPMed r3 imputation; 7,691,455 variants (MAF ≥ 0.01) | Illumina GSA-MDA v2, TOPMed r3 imputation; 7,675,488 variants (MAF ≥ 0.01) |
| CSF proteomics | Olink Explore 3072, NULISA | Olink, NULISA |
| Plasma proteomics | Olink Explore HT (SomaScan for the platform comparison only) | Olink Explore HT |
| Analysed proteins | 1,406 CSF, 2,132 plasma (1,202 in both) | assays matched to the discovery signals |

Nineteen participants are in both analysis samples. External data integrated with the
pQTLs:

| Resource | Type | Scope |
|---|---|---|
| GTEx v8 (eQTL Catalogue) | Bulk-tissue *cis*-eQTL | 49 tissues (13 brain, 36 peripheral) |
| MetaBrain | Bulk brain *cis*-eQTL | 5 brain regions |
| SingleBrain | Single-nucleus brain *cis*-eQTL | 7 cell types |
| ADSP FunGen xQTL Atlas (NG00184.v1) | Brain pQTL | 3 cohorts, 3 brain regions |
| FinnGen R12 + UK Biobank + MVP | Disease GWAS meta-analysis | 314 traits |
| FinnGen R12 + UK Biobank | Disease GWAS meta-analysis | 497 traits |
| Uffelmann et al. 2026 (PGC-ALZ3) | Alzheimer's disease GWAS | 1.76 million participants |
| Western et al. 2024 (SomaScan), Western et al. 2026 (Olink), UKB-PPP | Published pQTLs | CSF and plasma |
| Open Targets Platform 26.03 | Drug targets and indications | ChEMBL mechanisms |

**Data availability.** Full pQTL summary statistics are deposited in the SciLifeLab
Data Repository. Protein, variant, gene and disease results can be browsed
at https://biofindertools.med.lu.se/proteogenomic. Pseudonymized BioFINDER data are
available to qualified academic researchers on request, for the purpose of
replicating the analyses reported in this study. Requests should be directed to
bf_executive@med.lu.se. No individual-level data are included in this repository.

## Repository layout

One folder per analysis step. Each folder has a README that lists its scripts.

| Folder | Step |
|---|---|
| [`01_genotype_qc`](code/01_genotype_qc/) | Genotype QC, TOPMed imputation, ancestry |
| [`02_protein_qc`](code/02_protein_qc/) | Protein QC, covariates, assay annotation (Ensembl, UniProt), protein features, drug targets |
| [`03_pqtl_mapping`](code/03_pqtl_mapping/) | Protein GWAS (PLINK 2), clumping, *cis*/*trans* class, VEP annotation |
| [`04_finemapping`](code/04_finemapping/) | SuSiE fine-mapping, credible-set deduplication |
| [`05_replication`](code/05_replication/) | Replication in BioFINDER-1 |
| [`06_external_data`](code/06_external_data/) | Download and cleaning of the eQTL, brain pQTL and disease GWAS resources |
| [`07_colocalization`](code/07_colocalization/) | `coloc.susie` with eQTLs, brain pQTLs and disease GWAS |
| [`08_mendelian_randomization`](code/08_mendelian_randomization/) | *cis*-instrument two-sample MR |
| [`09_statistical_analysis`](code/09_statistical_analysis/) | Downstream analyses, figures and tables; [`local/`](code/09_statistical_analysis/local/) uses individual-level data |
| [`lib`](code/lib/) | Paths, thresholds and helpers shared across steps |

## Figures and tables

Supplementary Tables 1, 2, 11 and 20 are assembled in the manuscript source from the
outputs of the scripts listed.

| Item | Content | Script that writes it |
|---|---|---|
| Fig. 1 | Study overview | [`overview_plot.R`](code/09_statistical_analysis/overview_plot.R) (panels, assembled by hand) |
| Fig. 2 | pQTL architecture, *trans* hotspots | [`01d_plot.R`](code/09_statistical_analysis/01d_plot.R) |
| Fig. 3 | Previously unreported CSF *cis*-pQTLs, *LRRC25* | [`09h_plot_novelty.R`](code/09_statistical_analysis/09h_plot_novelty.R) |
| Fig. 4 | Cross-fluid effects and regulatory context | [`03c_plot_annotation.R`](code/09_statistical_analysis/03c_plot_annotation.R) |
| Fig. 5 | Protein–disease associations | [`05c_plot.R`](code/09_statistical_analysis/05c_plot.R) |
| Fig. 6 | Genetic and clinical differences between CSF and plasma | [`12e_plot_clinical_overview.R`](code/09_statistical_analysis/12e_plot_clinical_overview.R) |
| Fig. 7 | Representative proteins across fluids | [`12e_plot_clinical_overview.R`](code/09_statistical_analysis/12e_plot_clinical_overview.R) |
| Supplementary Fig. 1 | Replication across cohorts, studies and amyloid status | [`09h_plot_novelty.R`](code/09_statistical_analysis/09h_plot_novelty.R) |
| Supplementary Fig. 2 | Protein features | [`02_protein_features.R`](code/09_statistical_analysis/02_protein_features.R) |
| Supplementary Fig. 3 | Cross-fluid effects of the *trans*-pQTL hotspots | [`14b_plot_trans_hotspot_effects.R`](code/09_statistical_analysis/14b_plot_trans_hotspot_effects.R) (data from [`14a_trans_hotspot_effects.R`](code/09_statistical_analysis/14a_trans_hotspot_effects.R)) |
| Supplementary Fig. 4 | Shared and single-fluid signals | [`03c_plot_annotation.R`](code/09_statistical_analysis/03c_plot_annotation.R) (panels from [`lib/paired_panels.R`](code/09_statistical_analysis/lib/paired_panels.R)) |
| Supplementary Fig. 5 | Colocalization across tissues and cell types | [`04c_plot_tissue_context.R`](code/09_statistical_analysis/04c_plot_tissue_context.R) |
| Supplementary Fig. 6 | Protein–disease support by category | [`05c_plot.R`](code/09_statistical_analysis/05c_plot.R) |
| Supplementary Table 1 | Discovery and replication counts | [`01a_pqtl_data.R`](code/09_statistical_analysis/01a_pqtl_data.R) |
| Supplementary Table 2 | *trans*-pQTL hotspots | [`01b_hotspot_data.R`](code/09_statistical_analysis/01b_hotspot_data.R), [`01c_hotspot_enrichment.R`](code/09_statistical_analysis/01c_hotspot_enrichment.R) |
| Supplementary Table 3 | Paired-fluid effects | [`local/10a_fluid_heterogeneity.R`](code/09_statistical_analysis/local/10a_fluid_heterogeneity.R) |
| Supplementary Table 4 | Albumin quotient | [`10h_albumin_summary.R`](code/09_statistical_analysis/10h_albumin_summary.R) |
| Supplementary Table 5 | GWAS of the global protein levels and the albumin quotient | [`local/15_global_level_gwas.R`](code/09_statistical_analysis/local/15_global_level_gwas.R) |
| Supplementary Table 6 | Tissue and cell-type colocalization | [`06_supplementary_tables.R`](code/09_statistical_analysis/06_supplementary_tables.R) |
| Supplementary Table 7 | Brain pQTL effects | [`04d_brain_pqtl.R`](code/09_statistical_analysis/04d_brain_pqtl.R) |
| Supplementary Table 8 | Brain pQTL colocalization | [`04d_brain_pqtl.R`](code/09_statistical_analysis/04d_brain_pqtl.R) |
| Supplementary Table 9 | Protein–disease MR and colocalization | [`06_supplementary_tables.R`](code/09_statistical_analysis/06_supplementary_tables.R) |
| Supplementary Table 10 | Drug targets | [`05b_drug_support.py`](code/09_statistical_analysis/05b_drug_support.py) |
| Supplementary Table 11 | Numbers of clinical associations per fluid | [`local/12_fluid_clinical.R`](code/09_statistical_analysis/local/12_fluid_clinical.R), [`12g_amyloid_sensitivity.R`](code/09_statistical_analysis/12g_amyloid_sensitivity.R) |
| Supplementary Table 12 | Clinical association results | [`local/12_fluid_clinical.R`](code/09_statistical_analysis/local/12_fluid_clinical.R) |
| Supplementary Table 13 | Clinical summary per protein | [`12b_fluid_clinical_summary.R`](code/09_statistical_analysis/12b_fluid_clinical_summary.R), [`12f_pathology_proteins.R`](code/09_statistical_analysis/12f_pathology_proteins.R) |
| Supplementary Table 14 | Between-fluid differences in clinical associations by A/T stage | [`12f_pathology_proteins.R`](code/09_statistical_analysis/12f_pathology_proteins.R) |
| Supplementary Table 15 | Subcortical volumes of the representative proteins | [`12e_plot_clinical_overview.R`](code/09_statistical_analysis/12e_plot_clinical_overview.R) |
| Supplementary Table 16 | Clinical associations of the representative proteins | [`local/11c_snp_clinical.R`](code/09_statistical_analysis/local/11c_snp_clinical.R) |
| Supplementary Table 17 | GWAS sample size and genomic inflation | [`00b_gwas_qc.R`](code/09_statistical_analysis/00b_gwas_qc.R) |
| Supplementary Table 18 | Panels and GWAS sample sizes per cohort | [`00b_gwas_qc.R`](code/09_statistical_analysis/00b_gwas_qc.R) |
| Supplementary Table 19 | All credible sets, replication and novelty | [`06_supplementary_tables.R`](code/09_statistical_analysis/06_supplementary_tables.R) (novelty from [`07b_novelty_scan.R`](code/09_statistical_analysis/07b_novelty_scan.R), Western replication from [`07c_western_replication.R`](code/09_statistical_analysis/07c_western_replication.R)) |
| Supplementary Table 20 | External resources | [`collect_trait_info.R`](code/06_external_data/collect_trait_info.R), [`metabrain_clean.R`](code/06_external_data/metabrain_clean.R) |
| Supplementary Table 21 | Clinical sample | [`local/12d_clinical_sample.R`](code/09_statistical_analysis/local/12d_clinical_sample.R) |

## Running the code

The scripts reproduce the study-specific analyses; they are not a general-purpose
pipeline.

- **Order.** Steps follow folder order (`01` to `09`) and file order within a folder.
  The `06_external_data` downloads come before the `prep_*` scripts in
  `04_finemapping`; the exceptions inside `09_statistical_analysis` are listed in
  [its README](code/09_statistical_analysis/).
- **Working directory.** Every script runs from the repository root.
- **Paths.** Shared data locations and thresholds (genome-wide *P*, fine-mapping window,
  PP4 cut-off) are set in [`code/lib/common.R`](code/lib/common.R),
  [`code/lib/common.sh`](code/lib/common.sh) and
  [`code/09_statistical_analysis/lib/common.R`](code/09_statistical_analysis/lib/common.R).
  Many scripts also set their own input paths, and some their own thresholds, at the
  top of the file; all paths must be changed to local copies.
- **Conventions.** Genome positions are GRCh37 and the LD reference is the 1000 Genomes
  Phase 3 European panel. The MHC is chr6:25–35 Mb
  ([`code/lib/mhc_hg19.range`](code/lib/mhc_hg19.range)) and the *APOE* region
  chr19:44,409,011–46,412,650 (*APOE* ± 1 Mb).
- **Inputs.** Individual-level genotypes, proteomics and clinical data are needed for
  `01`–`03` and for `09_statistical_analysis/local/`; they are available on request (see
  [Data availability](#cohorts-and-data)). External resources are downloaded by the
  scripts in `06_external_data`. All other steps run on summary-level results.
- **Cluster.** Genome-wide steps were run as Slurm array jobs; the job wrappers are not
  included.
- **Comments.** Some comments cite the authors' internal notes (`docs/*.md`); these notes
  are not part of this repository.

## Software

PLINK 2.0 (v2.00a5.12) for genotype QC, kinship, principal components and association
testing; PLINK 1.9 (v1.9b_6.21) for clumping and LD matrices; susieR 0.14.2;
coloc 5.2.3; TwoSampleMR 0.7.4; Ensembl VEP release 107 (GRCh37 cache). Summary-level
analyses used R 4.4.3 (environment in [`environment.yml`](environment.yml)).
Individual-level analyses used R 4.5.3 with data.table 1.17.8, lme4 1.1.38, lmerTest
3.2.1, survival 3.8.6, sandwich 3.1.3 and ggseg 1.6.8. Drug-target records were
processed in Python 3.14.3 with pandas 3.0.3.

## License

MIT; see [LICENSE](LICENSE).
