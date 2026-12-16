# 05 Replication

Each BioFINDER-2 signal is tested in BioFINDER-1 at its sentinel variant or, when that
cannot be tested, at the testable variant of the same credible set with the highest PIP.
The scripts select the variants and matched assays (`01_*`, `01a_*`), extract them from the
BioFINDER-1 summary statistics (`02_*`), and collect the results per signal and credible
set (`03_*`, `04_*`).

Replication in the CSF study of Western et al. 2026 is in
[`09_statistical_analysis`](../09_statistical_analysis/) (`07c_*`).
