# Shared helpers for coloc runs (protein x disease, protein x mb, etc.).
# Window-based: loci are compared when their credible-set spans lie within CIS_HALF_BP
# (loci_near).

suppressPackageStartupMessages({
  library(data.table)
  library(coloc)
})

MIN_N_OVERLAP <- 50L
PP4_KEEP      <- 0.7

source(path.expand("code/lib/common.R"))

finemap_path <- function(src, id) {
  sub <- ifelse(src == "BioFINDER1", "bf1/finemapping/protein", "bf2/finemapping/protein")
  file.path(GWAS_BASE, sub, paste0(id, ".finemapped.tsv.gz"))
}

protein_src <- function(exposure_id) {
  ifelse(startsWith(exposure_id, "bf1__"), "BioFINDER1", "BioFINDER2")
}
protein_susie_path <- function(src, id, lead) {
  sub <- ifelse(src == "BioFINDER1", "bf1/finemapping/protein/susie_rds",
                "bf2/finemapping/protein/susie_rds")
  file.path(GWAS_BASE, sub, paste0(id, "__", lead, ".susie.rds"))
}
metabolite_finemap_path <- function(id) disease_finemap_path("Metabolite", id)
metabolite_susie_path <- function(id, lead) disease_susie_path("Metabolite", id, lead)
outcome_fm_dir <- function(src) {
  ifelse(src == "Other", "other/finemapping",
         ifelse(src == "Metabolite", "bf2/finemapping/metabolite", "finngen/finemapping"))
}
disease_finemap_path <- function(src, id) {
  file.path(GWAS_BASE, outcome_fm_dir(src), paste0(id, ".finemapped.tsv.gz"))
}
disease_susie_path <- function(src, id, lead) {
  file.path(GWAS_BASE, outcome_fm_dir(src), "susie_rds", paste0(id, "__", lead, ".susie.rds"))
}
eqtl_susie_path <- function(resource, tissue, ensg, lead) {
  file.path(GWAS_BASE, resource, "finemapping/susie_rds",
            paste0(tissue, "_", ensg, "__", lead, ".susie.rds"))
}
eqtl_finemap_path <- function(resource, tissue, ensg) {
  file.path(GWAS_BASE, resource, "finemapping",
            paste0(tissue, "_", ensg, ".finemapped.tsv.gz"))
}

protein_fm  <- function(d) finemap_path(protein_src(d$exposure_id), d$exposure_id)
protein_rds <- function(d, lead) protein_susie_path(protein_src(d$exposure_id), d$exposure_id, lead)
X_CHAINS <- list(
  protein_x_disease = list(
    exposure = "protein", keys = c("exposure_id", "outcome_id"), e_cis_only = TRUE,
    e_fm = protein_fm, e_rds = protein_rds, progress_every = 50L),
  mb_x_disease = list(
    exposure = "eqtl", keys = c("tissue", "ENSG", "outcome_id"), e_cis_only = FALSE,
    e_fm  = function(d) eqtl_finemap_path("metabrain", d$tissue, d$ENSG),
    e_rds = function(d, lead) eqtl_susie_path("metabrain", d$tissue, d$ENSG, lead),
    pair_ok = function(pair) {
      pair <- pair[!is.na(tissue) & !is.na(ENSG) & !is.na(outcome_id)]
      pair[, exposure_id := paste0(tissue, "_", ENSG)]
      pair
    },
    id_cols = function(p) list(exposure_id = p$exposure_id, tissue = p$tissue, ENSG = p$ENSG,
                               GENE = p$GENE),
    progress_every = 200L),
  metabolite_x_disease = list(
    exposure = "metabolite", keys = c("exposure_id", "outcome_id"), e_cis_only = FALSE,
    e_fm  = function(d) metabolite_finemap_path(d$exposure_id),
    e_rds = function(d, lead) metabolite_susie_path(d$exposure_id, lead),
    progress_every = 50L),
  protein_x_metabolite = list(
    exposure = "protein", keys = c("exposure_id", "outcome_id"), e_cis_only = FALSE,
    e_fm = protein_fm, e_rds = protein_rds, progress_every = 50L, outcome = "metabolite",
    annotate = function(all, e_rds, e_fm) {
      cis_set <- component_flags(e_rds, e_fm, all$e_idx, all$computed_at, cis_only = TRUE)$retained
      all[, is_cis := cis_set]
    })
)
x_chain <- function(chain) {
  if (length(chain) != 1L || !chain %in% names(X_CHAINS))
    stop("usage: <script> <", paste(names(X_CHAINS), collapse = "|"), ">  (got: ",
         if (!length(chain) || is.na(chain[1L])) "nothing" else chain, ")", call. = FALSE)
  X_CHAINS[[chain]]
}
COLOC_CHAIN_NAMES <- c(paste0("protein_x_", names(EQTL_RESOURCE)), names(X_CHAINS))
finemap_loci <- function(finemap_file, cis_only = FALSE) {
  if (!file.exists(finemap_file)) return(NULL)
  d <- fread(finemap_file)
  if (!nrow(d)) return(NULL)
  if (cis_only) { d <- d[is_cis %in% TRUE]; if (!nrow(d)) return(NULL) }
  setorder(d, -pip)
  d[, .(chr = chr[1L], pos = pos[1L], lo = min(pos), hi = max(pos)), by = clump_lead_snp]
}

loci_near <- function(loci, r) {
  if (is.null(loci) || !nrow(loci)) return(loci)
  loci[as.character(chr) == as.character(r$chr) &
       lo <= r$hi + CIS_HALF_BP & hi >= r$lo - CIS_HALF_BP]
}

rekey_susie <- function(fit) {
  if (is.null(fit) || is.null(fit$sets$cs) || !length(fit$sets$cs)) return(NULL)
  k   <- fit$snp
  dup <- duplicated(k); k[dup] <- paste0(k[dup], "_d", which(dup))
  colnames(fit$lbf_variable) <- k
  fit$snp <- k
  fit
}

run_coloc_susie <- function(rds_e, rds_o, fe = NULL) {
  if (!file.exists(rds_o)) stop("finemapped locus without its SuSiE fit: ", rds_o)
  if (is.null(fe)) {
    if (!file.exists(rds_e)) stop("finemapped locus without its SuSiE fit: ", rds_e)
    fe <- rekey_susie(readRDS(rds_e))
  }
  fo <- rekey_susie(readRDS(rds_o))
  if (is.null(fe) || is.null(fo)) return(NULL)
  if (length(intersect(fe$snp, fo$snp)) < MIN_N_OVERLAP) return("low_overlap")
  res <- tryCatch(coloc.susie(fe, fo), error = function(e) {
    message("coloc.susie failed (", basename(rds_o), "): ", conditionMessage(e))
    NULL
  })
  if (is.null(res)) return("coloc_error")
  if (is.null(res$summary) || !nrow(res$summary)) return(NULL)
  s <- as.data.table(res$summary)
  s[, .(n_snps = nsnps, e_hit = as.character(hit1), o_hit = as.character(hit2),
        e_idx = as.integer(idx1), o_idx = as.integer(idx2),
        PP0 = PP.H0.abf, PP1 = PP.H1.abf, PP2 = PP.H2.abf,
        PP3 = PP.H3.abf, PP4 = PP.H4.abf)]
}

cs_key <- function(snps) paste(sort(unique(snps)), collapse = ";")

lead_or_na <- function(x) replace(x, !is.na(x) & x == "", NA)

component_flags <- function(rds, fm, idx, computed_at, cis_only = FALSE) {
  out <- data.table(retained = rep(NA, length(idx)), converged = rep(NA, length(idx)))
  has <- !is.na(idx)
  key_cache <- new.env()
  table_keys <- function(path) {
    if (is.null(key_cache[[path]])) {
      if (!file.exists(path)) stop("result row without its finemapped table: ", path)
      d <- fread(path, select = c("clump_lead_snp", "cs_id", "is_cis", "snp"))
      if (cis_only) d <- d[is_cis %in% TRUE]
      key_cache[[path]] <- d[, cs_key(snp), by = .(clump_lead_snp, cs_id)]$V1
    }
    key_cache[[path]]
  }
  fits <- unique(rds[has])
  miss <- fits[!file.exists(fits)]
  if (length(miss)) stop(length(miss), " result fit(s) missing, e.g. ", miss[1L])
  fm_mt <- as.numeric(file.mtime(fm))
  stale <- has & (fm_mt > as.numeric(computed_at)) %in% TRUE
  if (any(stale))
    stop(sum(stale), " row(s) on ", uniqueN(rds[stale]), " fit(s) refit after the row was ",
         "computed, e.g. ", rds[stale][1L], " -- rerun the chain (pair -> run) before collecting")
  for (f in fits) {
    i <- which(has & rds == f)
    keys <- table_keys(fm[i[1L]])
    fit <- readRDS(f)
    k <- match(idx[i], fit$sets$cs_index)
    if (anyNA(k)) stop("component not a credible set of its fit: ", f)
    set(out, i, "retained", vapply(k, function(j) cs_key(fit$snp[fit$sets$cs[[j]]]) %chin% keys, NA))
    set(out, i, "converged", isTRUE(fit$converged))
  }
  out
}

add_component_flags <- function(dt, e_rds, e_fm, o_rds, o_fm, e_cis_only) {
  if (!"computed_at" %in% names(dt)) stop("add_component_flags needs the ledger's computed_at")
  e <- component_flags(e_rds, e_fm, dt$e_idx, dt$computed_at, cis_only = e_cis_only)
  o <- component_flags(o_rds, o_fm, dt$o_idx, dt$computed_at)
  dt[, `:=`(e_retained = e$retained, o_retained = o$retained,
            e_converged = e$converged, o_converged = o$converged)]
  dt[, primary := status == "ok" & e_retained %in% TRUE & o_retained %in% TRUE &
                    e_converged %in% TRUE & o_converged %in% TRUE]
  if (dt[status == "ok", anyNA(e_retained) || anyNA(o_retained)])
    stop("ok rows without component flags (missing e_idx/o_idx)")
  msg("component flags: ok ", sum(dt$status == "ok"), " -> primary ", sum(dt$primary),
      " (e not retained ", dt[status == "ok", sum(!e_retained)],
      ", o not retained ", dt[status == "ok", sum(!o_retained)],
      ", non-converged fit ", dt[status == "ok", sum(!(e_converged & o_converged))], ")")
  invisible(dt)
}

pair_status <- function(ran_any, fails, no_cs_status) {
  if (ran_any) "no_sig_coloc"
  else if ("coloc_error" %in% fails) "coloc_error"
  else if ("low_overlap" %in% fails) "low_overlap"
  else no_cs_status
}

coloc_acc <- function() {
  acc <- new.env()
  acc$rows <- list(); acc$best <- NULL; acc$ran_any <- FALSE; acc$fails <- character()
  acc
}
coloc_acc_add <- function(acc, sres, annot) {
  if (is.character(sres)) { acc$fails <- c(acc$fails, sres); return(0L) }
  if (is.null(sres)) return(0L)
  acc$ran_any <- TRUE
  top <- sres[!is.na(PP4)]; top <- top[which.max(top$PP4)]
  if (nrow(top) && (is.null(acc$best) || top$PP4 > acc$best$PP4))
    acc$best <- annot(top, "no_sig_coloc")
  sig <- sres[!is.na(PP4) & PP4 >= PP4_KEEP]
  if (!nrow(sig)) return(0L)
  acc$rows[[length(acc$rows) + 1L]] <- annot(sig, "ok")
  1L
}
COLOC_ERRORS <- new.env(); COLOC_ERRORS$units <- character(0); COLOC_ERRORS$n <- 0L
coloc_failed_report <- function() {
  if (COLOC_ERRORS$n > 0L)
    message("WARNING: ", COLOC_ERRORS$n, " coloc.susie comparison(s) errored in ",
            length(COLOC_ERRORS$units), " unit(s) that still kept ok or no_sig_coloc rows: ",
            paste(head(COLOC_ERRORS$units, 20), collapse = ", "))
}
coloc_acc_rows <- function(acc, no_cs_status, stub, unit = "") {
  n_err <- sum(acc$fails == "coloc_error")
  if (acc$ran_any && n_err) {
    COLOC_ERRORS$units <- c(COLOC_ERRORS$units, unit)
    COLOC_ERRORS$n <- COLOC_ERRORS$n + n_err
  }
  if (length(acc$rows)) return(rbindlist(acc$rows, fill = TRUE))
  st <- pair_status(acc$ran_any, acc$fails, no_cs_status)
  if (st == "no_sig_coloc" && !is.null(acc$best)) acc$best else stub(st)
}

disease_no_cs_status <- function(o_leads, oloc) {
  leads <- strsplit(as.character(o_leads), ";", fixed = TRUE)[[1L]]
  if (!is.null(oloc) && any(leads %chin% oloc$clump_lead_snp)) "disease_cs_outside_window"
  else "no_disease_cs"
}

read_disease_leads <- function(clump_dirs) {
  one <- function(src_name, dir) {
    files <- list.files(dir, pattern = "\\.clumped$", full.names = TRUE)
    if (!length(files)) return(NULL)
    rbindlist(lapply(files, function(f) {
      if (file.size(f) == 0) return(NULL)
      d <- tryCatch(fread(f, select = c("CHR", "BP", "SNP"), showProgress = FALSE),
                    error = function(e) stop("cannot read ", f, ": ", conditionMessage(e)))
      if (!nrow(d)) return(NULL)
      d[, `:=`(outcome_id = sub("\\.clumped$", "", basename(f)), outcome_source = src_name)]
    }), fill = TRUE)
  }
  d <- rbindlist(mapply(one, names(clump_dirs), clump_dirs, SIMPLIFY = FALSE), fill = TRUE)
  d <- d[!is.na(CHR) & !is.na(BP)]
  d[, CHR := as.integer(CHR)]
  d
}

write_coloc_todo <- function(pair, db_file, db_table, key_cols, tmp_dir, info_dir) {
  key_of <- function(d) do.call(paste, c(lapply(key_cols, function(k) as.character(d[[k]])), sep = KEY_SEP))
  done_keys <- db_done_keys(db_file, db_table, key_cols)
  msg("ledger done: ", length(done_keys))
  chunk_files <- list.files(tmp_dir, pattern = "^chunk_.*\\.tsv$", full.names = TRUE)
  if (length(chunk_files)) {
    done <- rbindlist(lapply(chunk_files, fread, select = c(key_cols, "computed_at")), fill = TRUE)
    mt <- pair[, c(key_cols, "input_mtime"), with = FALSE]
    for (k in key_cols) { done[, (k) := as.character(get(k))]; mt[, (k) := as.character(get(k))] }
    done <- merge(done, mt, by = key_cols, all.x = TRUE)
    done <- done[is.na(input_mtime) | (!is.na(computed_at) & computed_at >= input_mtime)]
    done_keys <- unique(c(done_keys, key_of(done)))
    msg("plus un-imported chunks: ", length(chunk_files), " file(s)")
  }
  stale_keys <- db_stale_keys(db_file, db_table, key_cols, pair[, c(key_cols, "input_mtime"), with = FALSE])
  msg("stale (a fine-map is newer than its ledger rows): ", length(stale_keys))
  todo <- pair[!key_of(pair) %in% setdiff(done_keys, stale_keys)]
  todo[, input_mtime := NULL]
  out_todo <- file.path(info_dir, "coloc_pair_todo.csv")
  fwrite(todo, out_todo)
  msg("todo: ", nrow(todo), "/", nrow(pair), " -> ", out_todo)
  invisible(todo)
}
