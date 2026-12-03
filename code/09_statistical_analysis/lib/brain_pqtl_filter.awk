# Used by 04d_brain_pqtl_extract.sbatch on one ADSP FunGen xQTL pQTL "all" file (bed3plus17).
# Prints the rows whose dbSNP rsID|target Ensembl gene is in the pairs file, and writes every
# target gene of the file to protfile (the proteins that cohort measured).
# Vars: pairs, cohort, protfile. Output columns: cohort rsid ensembl symbol chrom chromEnd
# ref alt pval beta_non_ref beta_se_non_ref non_ref_af target (the brain protein entry).
BEGIN { FS = OFS = "\t"; while ((getline l < pairs) > 0) want[l] = 1
        if (length(want) == 0) { print "no pairs read from " pairs > "/dev/stderr"; exit 1 } }
/^#/ { next }
{ prot[$10] = 1
  if (match($18, /dbSNP_rsid=rs[0-9]+/)) {
    rs = substr($18, RSTART + 11, RLENGTH - 11)
    if ((rs "|" $10) in want) print cohort, rs, $10, $9, $1, $3, $7, $8, $5, $13, $14, $16, $11
  } }
END { for (p in prot) print cohort, p > protfile }
