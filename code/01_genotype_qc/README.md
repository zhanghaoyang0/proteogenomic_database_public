# 01 Genotype QC and imputation

Each cohort runs through the same pipeline separately. Needs individual-level genotypes.

- **Reference data** (`00_*`): 1000 Genomes European reference and high-LD regions on hg38.
- **Pre-imputation QC** (`01_*`): array QC and VCFs for the TOPMed Imputation Server (TOPMed
  r3). BioFINDER-1 was called on hg19 and BioFINDER-2 on hg38.
- **Sample identifiers** (`02_*`, `03_*`): participant to genotype sample ID.
- **Post-imputation QC** (`04_*` to `06_*`): import with INFO and MAF filters, sex check,
  liftover to GRCh37 and harmonization with the 1000 Genomes European panel.
- **Ancestry** (`07_*`): principal components and ancestry projection.

The imputation itself runs on the TOPMed server, between `01_*` and `04_*`. Shared QC
functions are in `lib/`.
