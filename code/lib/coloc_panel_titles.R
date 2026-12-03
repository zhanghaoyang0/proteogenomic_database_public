# Panel titles of a coloc locus plot: which track each panel is and where its data
# came from, one pair per row of a coloc result. Shared by the exporter
# (code/07_colocalization/plot_coloc_loci.R, PNG titles) and the web database, which titles
# its interactive plot at render time -- so a wording fix is a web-database redeploy, not
# a re-export of the plot data.
#
#   d        coloc result rows of `type`: exposure_id, and outcome_id (disease
#            types) or tissue (eQTL and brain pQTL types)
#   type     protein_x_mb | protein_x_gtex | protein_x_sb | protein_x_bpq |
#            protein_x_disease | mb_x_disease | metabolite_x_disease | protein_x_metabolite
#   ti       info/trait_info.csv: trait_id, trait_name, cohort, fluid
#   regions  info/eqtl_region_info.csv: resource, region, label
#   sp       code/lib/locus_plot_spec.json, parsed (labels, cohort_names)
# Returns list(exposure = <chr>, outcome = <chr>), each nrow(d) long.
#
# What a title names (the source, never the protein or gene) is the spec's
# labels$_panel_note.
coloc_panel_titles <- function(d, type, ti, regions, sp) {
  types <- c("protein_x_mb", "protein_x_gtex", "protein_x_sb", "protein_x_bpq",
             "protein_x_disease", "mb_x_disease", "metabolite_x_disease", "protein_x_metabolite")
  if (!type %in% types) stop("coloc_panel_titles: unknown type ", type, call. = FALSE)
  miss <- setdiff(c("trait_id", "trait_name", "cohort", "fluid"), names(ti))
  if (length(miss)) stop("coloc_panel_titles: trait_info lacks ", paste(miss, collapse = ", "),
                         call. = FALSE)

  # "Protein pQTL ({source})" with the source filled in, or without the
  # bracket when there is none.
  fill <- function(template, source) vapply(as.character(source), function(s)
    if (is.na(s) || !nzchar(s)) sub(" ({source})", "", template, fixed = TRUE)
    else sub("{source}", s, template, fixed = TRUE), "", USE.NAMES = FALSE)
  # A region code in the words the result tables use (eqtl_region_info label:
  # "Ast" -> "Astrocytes", "artery_aorta" -> "artery (aorta)"); the directory
  # name with spaces only for a code the table lacks.
  region <- function(resource, code) {
    code <- as.character(code)
    r <- regions$resource == resource
    lab <- as.character(regions$label[r])[match(code, as.character(regions$region[r]))]
    ifelse(is.na(lab) | !nzchar(lab), gsub("_", " ", code), lab)
  }
  ti_col <- function(col, id)
    as.character(ti[[col]])[match(as.character(id), as.character(ti$trait_id))]

  # BF2 CSF metabolites are not in trait_info; their source is fixed.
  cn <- unlist(sp$cohort_names)
  mqtl <- fill(sp$labels$panel_mqtl, paste(if ("bf2" %in% names(cn)) cn[["bf2"]] else "bf2", "CSF", sep = ", "))
  exposure <- if (type == "metabolite_x_disease") {
    rep(mqtl, nrow(d))
  } else if (type == "mb_x_disease") {
    # exposure_id is <tissue>_<ENSG>: a MetaBrain eQTL.
    fill(sp$labels$panel_eqtl,
         paste("MetaBrain", region("MetaBrain", sub("_ENSG[0-9]+$", "", d$exposure_id)), sep = ", "))
  } else {
    cn <- unlist(sp$cohort_names)
    coh <- ti_col("cohort", d$exposure_id)
    coh <- ifelse(coh %in% names(cn), cn[coh], coh)
    fl <- ti_col("fluid", d$exposure_id)
    fill(sp$labels$panel_pqtl, mapply(function(a, b) {
      x <- c(a, b); paste(x[!is.na(x) & nzchar(x)], collapse = ", ")
    }, coh, fl, USE.NAMES = FALSE))
  }

  outcome <- switch(type,
    # A disease panel takes the study's own trait name, which already reads as
    # name-plus-source: "Lewy body dementia (Chia 2021)".
    protein_x_disease = , mb_x_disease = , metabolite_x_disease = {
      nm <- ti_col("trait_name", d$outcome_id)
      ifelse(is.na(nm) | !nzchar(nm), as.character(d$outcome_id), nm)
    },
    # A brain pQTL partner is a protein track; its cohort and region in words
    # ("Knight_PC" -> "Knight ADRC parietal cortex").
    protein_x_bpq = fill(sp$labels$panel_pqtl, region("Brain pQTL", d$tissue)),
    protein_x_metabolite = rep(mqtl, nrow(d)),
    {
      res <- c(protein_x_mb = "MetaBrain", protein_x_gtex = "GTEx",
               protein_x_sb = "SingleBrain")[[type]]
      fill(sp$labels$panel_eqtl, paste(res, region(res, d$tissue), sep = ", "))
    })

  list(exposure = exposure, outcome = outcome)
}
