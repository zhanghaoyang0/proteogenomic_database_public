# Shared R helpers and constants for code. Source with
#   source(path.expand("code/lib/common.R"))
# Dependency-free on purpose: the web database and projects/ read the coloc constants and
# coloc_reported() from here (sys.source into an env), so nothing here may load a package.

REPO_ROOT <- path.expand(".")
GWAS_BASE <- path.expand("~/db/shared_data/gwas")
# The clump set that annotation, fine-mapping, coloc and MR use (p 5e-8, 1000 kb,
# r2 0.01). The PRS sets (250 kb / 0.1) are separate and named in prs/.
CLUMP_SUBDIR <- "output_5e-8Pthres_1000kb_0.01r2"
COLOC_ROOT <- path.expand("~/db/shared_data/coloc")
MR_ROOT    <- path.expand("~/db/shared_data/mr")
# MR arms (source2outcome), one directory each under MR_ROOT (mr/README.md "Naming").
MR_ARMS    <- c("protein2disease", "metabolite2disease", "protein2metabolite")
# Protein x molecular-QTL coloc chains (coloc/protein_x_<chain>): the resource directory
# under gwas/ and info/ that each chain argument names, and its label. The one definition
# for coloc/protein_x_eqtl_01/02/03 and finemap/prep_eqtl_cis_loci.R.
EQTL_RESOURCE <- c(mb = "metabrain", gtex = "gtex", sb = "singlebrain", bpq = "fungen_xqtl")
EQTL_LABEL    <- c(mb = "MetaBrain", gtex = "GTEx eQTL", sb = "SingleBrain single-nucleus eQTL",
                   bpq = "FunGen xQTL brain pQTL")
eqtl_chain <- function(chain) {   # the chain argument, checked
  if (length(chain) != 1L || is.na(chain) || !chain %in% names(EQTL_RESOURCE))
    stop("usage: <script> <", paste(names(EQTL_RESOURCE), collapse = "|"), ">  (got: ",
         if (!length(chain) || is.na(chain[1L])) "nothing" else chain, ")", call. = FALSE)
  chain
}
# The LD reference (1000 Genomes phase 3 EUR, hg19; PLINK bfile prefix) for clump,
# fine-mapping, dedup and the locus plots.
LD_REF     <- path.expand("~/db/shared_data/ref_geno/1kg_v3/EUR")

P_GWS        <- 5e-8      # genome-wide significance: clump leads, kept credible sets
FM_WINDOW_BP <- 500000L   # fine-mapping half-window around a clump lead (finemap 01, 05)
PP4_STRONG   <- 0.8       # strong colocalisation: plots, web database, manuscript
CIS_HALF_BP  <- 5e5L      # coloc: loci compared when their CS spans lie this close (coloc/loci_near)

# The coloc rows that are reported -- retained (PP4 >= PP4_KEEP), both compared SuSiE
# components kept GWS credible sets and both fits converged (coloc/README.md). The web database
# and the manuscript call this; restating it is how the copies drifted before.
coloc_reported <- function(status, primary, PP4)
  as.character(status) == "ok" & primary %in% TRUE & is.finite(as.numeric(PP4))

# Elapsed-time logger. `t0` is the caller's start time (set per script before use),
# resolved lexically at call time.
msg <- function(...) message(sprintf("[%.1fs] ", proc.time()[[3L]] - t0), ...)

# Clump output dirs are named after the clump parameters, so a parameter change -- or a
# stale hardcoded subdir name -- silently points at a directory that does not exist.
# list.files()/file.exists() then report "nothing there", which downstream reads as
# "this trait had no significant SNPs" rather than as a misconfiguration. Fail loudly.
assert_clump_dirs <- function(...) {
  d <- unlist(list(...), use.names = FALSE)
  miss <- d[!dir.exists(d)]
  if (length(miss)) stop("clump dir not found: ", paste(miss, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

# Write a table only when its content changed, so the file's mtime moves only when the
# content does. Fine-mapping skips a trait whose output is newer than its staged
# .clumped (lib/common.sh fm_is_current); a prep step that rewrote every staged file
# on each run would make every trait look stale.
write_if_changed <- function(dt, out, sep = "\t") {
  tmp <- paste0(out, ".tmp", Sys.getpid())
  data.table::fwrite(dt, tmp, sep = sep)
  if (file.exists(out) && identical(unname(tools::md5sum(tmp)), unname(tools::md5sum(out)))) {
    unlink(tmp)
  } else if (!file.rename(tmp, out)) {
    stop("could not write ", out)
  }
  invisible(out)
}

# The proteins of the protein x molecular-QTL coloc chains: BF2 protein traits with
# >= 1 credible-set row in their fine-mapping output (BF1 too with COLOC_INCLUDE_BF1=1;
# why BF2 only: coloc/protein_x_eqtl_01_pair.R). The chains' pair step, the eQTL
# fine-mapping prep (finemap/prep_eqtl_cis_loci.R) and mb_x_disease all call this, so the
# cognate eQTL loci follow the current fine-mapping, not the list a previous coloc run
# left in protein_x_<chain>/info/ (2026-12-07: 30 proteins were missed that way).
coloc_protein_list <- function() {
  has_cs <- function(dir) {
    files <- list.files(dir, pattern = "\\.finemapped\\.tsv\\.gz$", full.names = TRUE)
    if (!length(files)) stop("no fine-mapping output in ", dir)
    keep <- vapply(files, function(f) length(readLines(gzfile(f), n = 2)) >= 2, logical(1L))
    sub("\\.finemapped\\.tsv\\.gz$", "", basename(files[keep]))
  }
  ids <- has_cs(file.path(GWAS_BASE, "bf2/finemapping/protein"))
  if (identical(Sys.getenv("COLOC_INCLUDE_BF1"), "1"))
    ids <- c(ids, has_cs(file.path(GWAS_BASE, "bf1/finemapping/protein")))
  ti <- data.table::fread(file.path(REPO_ROOT, "info", "trait_info.csv"),
                          select = c("trait_id", "source", "category"))
  prot <- ti[source %in% c("BioFINDER1", "BioFINDER2") &
               category %in% c("Protein CSF", "Protein plasma") & trait_id %in% ids,
             .(exposure_id = trait_id, exposure_source = source)]
  # trait_info can carry more than one row per trait_id; without this the same protein
  # lands in several chunks and gets colocalised twice.
  prot <- unique(prot, by = "exposure_id")
  data.table::setorder(prot, exposure_id)
  prot
}

# Cognate genes (version-less ENSG) of the given exposure ids; an assay can list several
# genes ("ENSG1,ENSG2"), each counted, or the whole string would match no eQTL gene.
cognate_ensg <- function(exposure_ids) {
  ae <- data.table::fread(file.path(REPO_ROOT, "info/bf_protein/ensg/assay_ensg.csv"),
                          select = c("cohort", "protein_assay", "ensembl_gene_id"))
  g <- ae[paste0(cohort, "__", protein_assay) %in% exposure_ids & !is.na(ensembl_gene_id),
          ensembl_gene_id]
  g <- unique(sub("\\..*$", "", trimws(unlist(strsplit(g, ",", fixed = TRUE)))))
  g[nzchar(g)]
}
