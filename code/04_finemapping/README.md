# 04 Fine-mapping

- **SuSiE** (`01_*`, `02_*`): fine-mapping of every clumped lead on summary statistics, and
  collection of the 95% credible sets.
- **Signals** (`03_*`, `04_*`): deduplication of credible sets across overlapping windows,
  which defines the signals used in all later steps. `refresh_info.sh` rebuilds these
  tables after a rerun.
- **External loci** (`prep_*`): eQTL, brain pQTL and disease GWAS loci to fine-map for
  colocalization, with the same procedure and LD reference. These scripts need the cleaned
  data from [`06_external_data`](../06_external_data/).
