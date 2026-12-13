# Shared R helpers and constants for code. Source with
#   source(path.expand("code/lib/common.R"))
# Dependency-free on purpose: the web database and projects/ read the coloc constants and
# coloc_reported() from here (sys.source into an env), so nothing here may load a package.

REPO_ROOT <- path.expand(".")
GWAS_BASE <- path.expand("~/db/shared_data/gwas")
CLUMP_SUBDIR <- "output_5e-8Pthres_1000kb_0.01r2"
COLOC_ROOT <- path.expand("~/db/shared_data/coloc")
MR_ROOT    <- path.expand("~/db/shared_data/mr")
MR_ARMS    <- c("protein2disease", "metabolite2disease", "protein2metabolite")
EQTL_RESOURCE <- c(mb = "metabrain", gtex = "gtex", sb = "singlebrain", bpq = "fungen_xqtl")
EQTL_LABEL    <- c(mb = "MetaBrain", gtex = "GTEx eQTL", sb = "SingleBrain single-nucleus eQTL",
                   bpq = "FunGen xQTL brain pQTL")
eqtl_chain <- function(chain) {
  if (length(chain) != 1L || is.na(chain) || !chain %in% names(EQTL_RESOURCE))
    stop("usage: <script> <", paste(names(EQTL_RESOURCE), collapse = "|"), ">  (got: ",
         if (!length(chain) || is.na(chain[1L])) "nothing" else chain, ")", call. = FALSE)
  chain
}
LD_REF     <- path.expand("~/db/shared_data/ref_geno/1kg_v3/EUR")

P_GWS        <- 5e-8
FM_WINDOW_BP <- 500000L
PP4_STRONG   <- 0.8
CIS_HALF_BP  <- 5e5L

coloc_reported <- function(status, primary, PP4)
  as.character(status) == "ok" & primary %in% TRUE & is.finite(as.numeric(PP4))

msg <- function(...) message(sprintf("[%.1fs] ", proc.time()[[3L]] - t0), ...)

assert_clump_dirs <- function(...) {
  d <- unlist(list(...), use.names = FALSE)
  miss <- d[!dir.exists(d)]
  if (length(miss)) stop("clump dir not found: ", paste(miss, collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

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
  prot <- unique(prot, by = "exposure_id")
  data.table::setorder(prot, exposure_id)
  prot
}

cognate_ensg <- function(exposure_ids) {
  ae <- data.table::fread(file.path(REPO_ROOT, "info/bf_protein/ensg/assay_ensg.csv"),
                          select = c("cohort", "protein_assay", "ensembl_gene_id"))
  g <- ae[paste0(cohort, "__", protein_assay) %in% exposure_ids & !is.na(ensembl_gene_id),
          ensembl_gene_id]
  g <- unique(sub("\\..*$", "", trimws(unlist(strsplit(g, ",", fixed = TRUE)))))
  g[nzchar(g)]
}
