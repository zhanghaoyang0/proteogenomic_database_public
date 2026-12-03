# 05 Replication

This step tests each BioFINDER-2 signal in BioFINDER-1 at its sentinel. When the
sentinel cannot be tested, the highest-PIP testable variant of the same credible set
is used instead.

| Script | Role |
|---|---|
| [`01_prepare_bf1_replication.R`](01_prepare_bf1_replication.R) | Sentinels to test, matched assays |
| [`01a_extract_cs_members.R`](01a_extract_cs_members.R) | Credible-set members used when a sentinel is missing |
| [`02_extract_replication_chunk.R`](02_extract_replication_chunk.R) | Variants from the BioFINDER-1 summary statistics |
| [`03_collect_bf1_replication.R`](03_collect_bf1_replication.R) | Replication results |
| [`04_credible_set_status.R`](04_credible_set_status.R) | Replication status of every credible set |

Related scripts in other folders:
[`07c_western_download.sh`](../09_statistical_analysis/07c_western_download.sh) and
[`07c_western_replication.R`](../09_statistical_analysis/07c_western_replication.R)
run the same test in the CSF study of Western et al. 2026, and
[`01a_pqtl_data.R`](../09_statistical_analysis/01a_pqtl_data.R) summarizes replication
for the figures.
