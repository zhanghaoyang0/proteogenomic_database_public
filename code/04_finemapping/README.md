# 04 Fine-mapping

This step fine-maps every clumped lead with SuSiE on summary statistics. The resulting
95% credible sets are deduplicated across overlapping windows and define the signals
used in all later steps. The same procedure, with the same LD reference, fine-maps
the eQTL, brain pQTL and disease GWAS loci that enter colocalization.

| Script | Role |
|---|---|
| [`01_finemapping.R`](01_finemapping.R) | SuSiE fine-mapping of each locus |
| [`02_collect_lead_snps.R`](02_collect_lead_snps.R) | Credible sets and their lead variants |
| [`03_dedup_credible_sets.R`](03_dedup_credible_sets.R) | Deduplication across overlapping windows |
| [`04_build_signal_tables.R`](04_build_signal_tables.R) | Locus and credible-set tables |
| [`refresh_info.sh`](refresh_info.sh) | Rebuild the derived signal tables after a rerun |
| [`prep_eqtl_cis_loci.R`](prep_eqtl_cis_loci.R) | eQTL and brain pQTL loci to fine-map (genes encoding a tested protein) |
| [`prep_finngen_cis_loci.R`](prep_finngen_cis_loci.R) | Disease GWAS loci near protein *cis* windows to fine-map |

The two `prep_*` scripts need the cleaned external data from
[`06_external_data`](../06_external_data/). Signal identifiers after deduplication are
assigned in [`lib/cs_signals.R`](../09_statistical_analysis/lib/cs_signals.R).
