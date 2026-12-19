###############################################################################
# 05_artery_coloc_and_controls.R
#
#   1. Minimum detectable effect (80% power, two-sided alpha 0.05) from the
#      UNROUNDED standard errors of the primary IGGC and FinnGen R12 strict
#      POAG estimates: exp(+/- 2.80 x SE), per 1 and per 10 mmHg lower SBP
#   2. Internal positive control: the PDE5A pQTL (rs4447843) on SBP.
#      Lower PDE5A protein should mean lower SBP.
#   3. Colocalisation of SBP with PDE5A (and ARLN, USP53) expression in
#      GTEx v8 artery tissues (tibial, aorta, coronary), via eQTL Catalogue
#      tabix files (needs install.packages("seqminer"))
#
# Run after 04_finngen_r12.R, from the same folder:
#     Rscript R/05_artery_coloc_and_controls.R
# Outputs go to results_revision/.
###############################################################################

suppressPackageStartupMessages({
  library(ieugwasr)
  library(data.table)
  library(coloc)
})

OUT_DIR <- "results_revision"; dir.create(OUT_DIR, showWarnings = FALSE)

SBP_ID   <- "ieu-b-38"
PQTL_ID  <- "prot-c-5256_86_3"
PQTL_SNP <- "rs4447843"
REGION37 <- "4:120265550-120700146"         # PDE5A +/- 150 kb, GRCh37
GENES <- c(PDE5A = "ENSG00000138735", ARLN = "ENSG00000164096", USP53 = "ENSG00000145390")

with_retry <- function(fn, tries = 4, wait = 15) {
  for (k in seq_len(tries)) {
    r <- tryCatch(fn(), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    message("  error (", conditionMessage(r), ")", if (k < tries) ", retrying" else "")
    if (k < tries) Sys.sleep(wait)
  }
  NULL
}

# ------------------------------------------------------------- 1. power ---
cat("\n==== 1. Minimum detectable effect (unrounded SE) ====\n")
pw <- list()
add_pw <- function(label, se) data.frame(
  analysis = label, se_logOR_per_mmHg = se,
  OR_low_per_1mmHg  = exp(-2.80 * se),      OR_high_per_1mmHg  = exp(2.80 * se),
  OR_low_per_10mmHg = exp(-2.80 * se * 10), OR_high_per_10mmHg = exp(2.80 * se * 10))
v4 <- fread("results_v4/C_primary_results_with_fdr_and_steiger.csv")
ig <- v4[grepl("IGGC", outcome) & family == "PDE5A"]
if (nrow(ig)) pw[[1]] <- add_pw("POAG, IGGC (primary)", ig$se[1])
if (file.exists("results_r12/1_main_mr_six_outcomes.csv")) {
  r12 <- fread("results_r12/1_main_mr_six_outcomes.csv")
  fs <- r12[grepl("strict", outcome)]
  if (nrow(fs)) pw[[2]] <- add_pw("Strict POAG, FinnGen R12", fs$se[1])
  r12[, ci := sprintf("%.4f (%.4f-%.4f)", estimate, lo, hi)]
  cat("\nUnrounded estimates (for the text):\n"); print(r12[, .(outcome, b, se, ci, pval)])
}
pw <- rbindlist(pw); print(pw, digits = 4)
fwrite(pw, file.path(OUT_DIR, "1_min_detectable_effect.csv"))

# ---------------------------------------------- 2. pQTL -> SBP control ---
cat("\n==== 2. Positive control: rs4447843 (PDE5A protein) on SBP ====\n")
a <- with_retry(function() associations(PQTL_SNP, c(PQTL_ID, SBP_ID), proxies = 0))
if (is.null(a) || !NROW(a)) stop("OpenGWAS returned nothing -- check your token (401 = expired)")
a <- as.data.table(a)
print(a[, .(id, rsid, ea, nea, eaf, beta, se, p, n)])
pr <- a[id == PQTL_ID]; sb <- a[id == SBP_ID]
if (nrow(pr) && nrow(sb)) {
  # align SBP to the protein-LOWERING allele
  low_allele <- if (pr$beta < 0) pr$ea else pr$nea
  b_prot <- -abs(pr$beta)
  b_sbp  <- if (sb$ea == low_allele) sb$beta else -sb$beta
  wr <- b_sbp / b_prot; wr_se <- abs(sb$se / b_prot)
  pc <- data.frame(protein_lowering_allele = low_allele,
    beta_SBP_mmHg_per_allele = b_sbp, se = sb$se, p_SBP = sb$p,
    wald_mmHg_SBP_per_SD_lower_protein = -wr,            # per SD LOWER protein
    lo = -wr - 1.96 * wr_se, hi = -wr + 1.96 * wr_se)
  print(pc, digits = 3)
  cat("Expected: protein-lowering allele lowers SBP (negative beta).\n")
  fwrite(pc, file.path(OUT_DIR, "2_positive_control_pqtl_sbp.csv"))
}

# ------------------------------------------ 3. GTEx artery colocalisation ---
# The eQTL Catalogue REST API has been retired, so summary statistics are
# fetched by tabix straight from the EBI FTP (GRCh38), as in the Catalogue's
# own coloc tutorial. Needs: install.packages("seqminer")
cat("\n==== 3. Coloc: SBP x GTEx v8 artery expression (eQTL Catalogue, tabix) ====\n")
suppressPackageStartupMessages(library(seqminer))

META_URLS <- c(
  "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r7.tsv",
  "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata.tsv")
meta <- NULL
for (u in META_URLS) { meta <- tryCatch(fread(u, showProgress = FALSE), error = function(e) NULL)
                       if (!is.null(meta) && nrow(meta)) break }
if (is.null(meta)) stop("Could not read eQTL Catalogue dataset metadata")
art <- meta[study_label == "GTEx" & quant_method == "ge" &
            grepl("artery", tolower(paste(sample_group, tissue_label)))]
cat("GTEx artery datasets:\n"); print(art[, .(study_id, dataset_id, sample_group, tissue_label, sample_size)])
if (!nrow(art)) stop("No GTEx artery datasets in the metadata table")

EQ_COLS <- c("molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
             "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
             "molecular_trait_object_id", "gene_id", "median_tpm", "rsid")
REGION38 <- "4:119000000-120100000"     # covers PDE5A +/- 150 kb on GRCh38

fetch_eqtl <- function(study, dataset) {
  for (proto in c("http", "ftp")) {
    url <- sprintf("%s://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/%s/%s/%s.all.tsv.gz",
                   proto, study, dataset, dataset)
    x <- tryCatch(seqminer::tabix.read.table(tabixFile = url, tabixRange = REGION38,
                                              stringsAsFactors = FALSE),
                  error = function(e) NULL)
    if (!is.null(x) && nrow(x)) {
      if (ncol(x) != length(EQ_COLS)) stop("unexpected column count (", ncol(x), ") for ", dataset)
      names(x) <- EQ_COLS
      return(as.data.table(x))
    }
  }
  NULL
}

sbp <- as.data.table(with_retry(function() associations(REGION37, SBP_ID, proxies = 0)))
sbp <- sbp[!is.na(beta) & se > 0 & !is.na(eaf) & grepl("^rs", rsid)][!duplicated(rsid)]
cat("SBP region variants:", nrow(sbp), "\n")
d_sbp_full <- list(snp = sbp$rsid, beta = sbp$beta, varbeta = sbp$se^2,
                   MAF = pmin(sbp$eaf, 1 - sbp$eaf),
                   N = ifelse(is.na(sbp$n), median(sbp$n, na.rm = TRUE), sbp$n), type = "quant")

# GRCh38 position -> rsID map from the FinnGen R12 file already downloaded by
# script 04 (the eQTL Catalogue rsid column didn't match OpenGWAS rsIDs)
FG_FILE <- "finngen_r12/finngen_R12_H7_GLAUCOMA_POAG.gz"
rsmap <- NULL
if (file.exists(FG_FILE)) {
  rsmap <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || ($1==\"4\" && $2>=119000000 && $2<=120100000)'", FG_FILE),
                 showProgress = FALSE)
  names(rsmap) <- sub("^#", "", names(rsmap))
  rsmap <- rsmap[, .(rsid_fg = unlist(strsplit(rsids, ","))), by = .(pos, ref, alt)]
  cat("FinnGen GRCh38 rsID map:", nrow(rsmap), "variants\n")
} else cat("!! ", FG_FILE, " not found -- run script 04 first\n")

add_rsid <- function(e) {
  e[, position := as.integer(position)]
  if (is.null(rsmap)) return(e)
  m1 <- merge(e, rsmap, by.x = c("position", "ref", "alt"), by.y = c("pos", "ref", "alt"), all.x = TRUE)
  m2 <- merge(e, rsmap, by.x = c("position", "ref", "alt"), by.y = c("pos", "alt", "ref"))
  m1[is.na(rsid_fg), rsid_fg := m2$rsid_fg[match(paste(m1$position[is.na(m1$rsid_fg)], m1$ref[is.na(m1$rsid_fg)]),
                                                   paste(m2$position, m2$ref))]]
  m1[, rsid := fifelse(!is.na(rsid_fg), rsid_fg, as.character(rsid))]
  m1
}

run_one <- function(eq, tis, g) {
  e <- eq[gene_id == GENES[[g]] & !is.na(beta) & se > 0 & maf > 0]
  if (nrow(e)) e <- add_rsid(e)
  e <- e[!is.na(rsid) & grepl("^rs", rsid)][!duplicated(rsid)]
  if (!nrow(e)) { cat(sprintf("  %-16s %-6s no eQTL data\n", tis, g)); return(NULL) }
  common <- intersect(sbp$rsid, e$rsid)
  if (length(common) < 50) {
    cat(sprintf("  %-16s %-6s only %d shared variants\n", tis, g, length(common))); return(NULL) }
  i1 <- match(common, d_sbp_full$snp); e2 <- e[match(common, rsid)]
  d1 <- list(snp = common, beta = d_sbp_full$beta[i1], varbeta = d_sbp_full$varbeta[i1],
             MAF = d_sbp_full$MAF[i1], N = d_sbp_full$N[i1], type = "quant")
  d2 <- list(snp = common, beta = e2$beta, varbeta = e2$se^2, MAF = e2$maf,
             N = median(e2$an, na.rm = TRUE) / 2, type = "quant")
  r  <- suppressWarnings(coloc.abf(d1, d2))
  rs <- suppressWarnings(coloc.abf(d1, d2, p12 = 1e-6))
  top <- r$results[which.max(r$results$SNP.PP.H4), ]
  data.frame(tissue = tis, gene = g, n_snps = length(common), eqtl_N = d2$N,
    min_eqtl_p = min(e2$pvalue, na.rm = TRUE),
    rs2389873_eqtl_p = if ("rs2389873" %in% e2$rsid) e2$pvalue[e2$rsid == "rs2389873"][1] else NA,
    t(signif(r$summary[-1], 3)), PP.H4_p12_1e6 = signif(rs$summary["PP.H4.abf"], 3),
    top_snp_H4 = top$snp)
}

res <- list()
for (k in seq_len(nrow(art))) {
  tis <- art$tissue_label[k]
  cat("Fetching", tis, "(", art$dataset_id[k], ") ...\n")
  eq <- tryCatch(fetch_eqtl(art$study_id[k], art$dataset_id[k]), error = function(e) {
    cat("  fetch failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(eq)) next
  if (k == 1) { cat("First rows returned:\n"); print(head(eq[, .(chromosome, position, ref, alt, rsid, gene_id, beta, se)], 3)) }
  Sys.sleep(2)                                   # be polite to the FTP server
  for (g in names(GENES)) {
    x <- tryCatch(run_one(eq, tis, g), error = function(err) {
      cat(sprintf("  %s %s failed: %s\n", tis, g, conditionMessage(err))); NULL })
    if (!is.null(x)) res[[length(res) + 1]] <- x
  }
}
res <- rbindlist(res)
if (!nrow(res)) stop("No artery colocalisation could be run (see messages above)")
cat("\n================ ARTERY COLOC RESULTS ================\n")
print(res[, .(tissue, gene, n_snps, min_eqtl_p, rs2389873_eqtl_p, PP.H0.abf, PP.H1.abf, PP.H2.abf,
              PP.H3.abf, PP.H4.abf, PP.H4_p12_1e6)], digits = 3)
cat("\nH1 = SBP signal only; H2 = expression signal only; H3 = distinct variants; H4 = shared variant.\n")
fwrite(res, file.path(OUT_DIR, "3_coloc_gtex_artery.csv"))

cat("\nDone. Outputs in", OUT_DIR, "\n")
sink(file.path(OUT_DIR, "sessionInfo.txt")); print(sessionInfo()); sink()
