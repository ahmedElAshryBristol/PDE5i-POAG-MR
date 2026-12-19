###############################################################################
# 04_finngen_r12.R
#
# Re-runs every FinnGen part of the analysis on FinnGen release 12 (R12)
# instead of R5, and adds an erectile dysfunction positive control.
#
#   1. Main MR (rs2389873, per 1 mmHg lower SBP) on the four R12 glaucoma
#      endpoints, Steiger, and BH-FDR / Bonferroni across all six outcomes
#      (IGGC and IOP taken from results_v4/, which do not change)
#   2. IGGC vs FinnGen R12 strict POAG heterogeneity (z-test)
#   3. Strand sensitivity for the palindromic lead rs4834792 on R12
#   4. pQTL instrument (rs4447843, per SD lower PDE5A protein) on R12, with
#      FDR across six outcomes (IGGC / IOP from results_pqtl/)
#   5. Positive control: erectile dysfunction in R12 (PDE5 inhibition should
#      LOWER ED risk), for both instruments
#   6. Colocalisation: SBP x FinnGen R12 strict POAG
#
# FinnGen R12 summary statistics are public (no application needed). The
# script downloads the files it needs into finngen_r12/ (each is a few hundred
# MB). If you already have them (e.g. from the lipid MR paper), put them there
# named finngen_R12_<ENDPOINT>.gz and they won't be downloaded again.
#
# R12 files are GRCh38; variants are matched by rsID, so build doesn't matter.
#
# Run AFTER 01-03, from the same folder:
#     Rscript R/04_finngen_r12.R
# Outputs go to results_r12/.
###############################################################################

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(data.table)
  library(dplyr)
  library(coloc)
})

OUT_DIR <- "results_r12"; dir.create(OUT_DIR, showWarnings = FALSE)
FG_DIR  <- "finngen_r12"; dir.create(FG_DIR,  showWarnings = FALSE)
options(timeout = 3600)   # large downloads

# ---------------------------------------------------------------- settings ---
FG_BASE <- "https://storage.googleapis.com/finngen-public-data-r12/summary_stats"
MANIFEST_CANDIDATES <- c(file.path(FG_BASE, "finngen_R12_manifest.tsv"),
                         file.path(FG_BASE, "R12_manifest.tsv"),
                         file.path(FG_BASE, "release", "finngen_R12_manifest.tsv"))

ENDPOINTS <- data.frame(
  code  = c("H7_GLAUCOMA_POAG", "H7_GLAUCPRIMOPEN", "H7_GLAUCOMA", "H7_GLAUCOMA_NTG"),
  label = c("POAG strict (FinnGen R12)", "POAG broad (FinnGen R12)",
            "All glaucoma (FinnGen R12)", "NTG (FinnGen R12)"),
  prevalence = c(0.02, 0.02, 0.03, 0.005),
  stringsAsFactors = FALSE)

# Fallback case/control counts if the manifest can't be read. Strict POAG is
# from the lipid MR paper; fill the others from https://r12.risteys.finngen.fi
FALLBACK_N <- list(H7_GLAUCOMA_POAG = c(10832, 473757),
                   H7_GLAUCPRIMOPEN = c(NA, NA),
                   H7_GLAUCOMA      = c(NA, NA),
                   H7_GLAUCOMA_NTG  = c(NA, NA))

# ED endpoint: found automatically from the manifest (phenotype name contains
# "erectile"). If that fails, put the code here, e.g. from Risteys.
ED_CODE_OVERRIDE <- NA

SBP_ID   <- "ieu-b-38"; SBP_N <- 757601
PQTL_ID  <- "prot-c-5256_86_3"; PQTL_N <- 1000
MAIN_SNP <- "rs2389873"; PAL_SNP <- "rs4834792"; PQTL_SNP <- "rs4447843"

# SBP region for coloc (GRCh37, as main analysis); FinnGen region is taken
# wide on GRCh38 and matched by rsID
REGION37   <- "4:120265550-120700146"
FG_CHR     <- 4; FG_START38 <- 118500000; FG_END38 <- 121500000

# --------------------------------------------------------------- helpers ---
with_retry <- function(fn, tries = 4, wait = 20) {
  for (k in seq_len(tries)) {
    r <- tryCatch(fn(), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    message("  error (", conditionMessage(r), ")", if (k < tries) ", retrying" else "")
    if (k < tries) Sys.sleep(wait)
  }
  NULL
}
r2_continuous <- function(beta, se, n) { t2 <- (beta / se)^2; t2 / (t2 + n - 2) }
steiger_test <- function(r2_exp, r2_out, n_exp, n_out) {
  z <- (atanh(sqrt(r2_exp)) - atanh(sqrt(r2_out))) / sqrt(1 / (n_exp - 3) + 1 / (n_out - 3))
  data.frame(r2_exposure = r2_exp, r2_outcome = r2_out, steiger_z = z,
             steiger_p = 2 * pnorm(-abs(z)), correct_direction = r2_exp > r2_out)
}
orient_lowering <- function(d) {
  f <- d$beta.exposure > 0
  if (any(f)) {
    ea <- d$effect_allele.exposure[f]
    d$effect_allele.exposure[f] <- d$other_allele.exposure[f]
    d$other_allele.exposure[f]  <- ea
    d$beta.exposure[f] <- -d$beta.exposure[f]
    d$eaf.exposure[f]  <- 1 - d$eaf.exposure[f]
  }
  d
}
safe <- function(label, expr) tryCatch(expr, error = function(e) {
  message("\n!! ", label, " failed: ", conditionMessage(e)); NULL })

# ---------------------------------------------------------- 0. manifest ---
cat("\n==== FinnGen R12 manifest ====\n")
man <- NULL
for (u in MANIFEST_CANDIDATES) {
  man <- tryCatch(fread(u, showProgress = FALSE), error = function(e) NULL)
  if (!is.null(man) && nrow(man)) { cat("Read", u, "\n"); break }
}
if (!is.null(man)) {
  names(man) <- tolower(names(man))
  code_col <- intersect(c("phenocode", "phenotype_code", "code"), names(man))[1]
  name_col <- intersect(c("phenotype", "name", "longname"), names(man))[1]
  case_col <- intersect(c("num_cases", "n_cases", "cases"), names(man))[1]
  ctrl_col <- intersect(c("num_controls", "n_controls", "controls"), names(man))[1]
  path_col <- intersect(c("path_https", "url", "path"), names(man))[1]
} else cat("Manifest not available -- using fallback counts and standard file names\n")

endpoint_info <- function(code) {
  if (!is.null(man) && code %in% man[[code_col]]) {
    r <- man[man[[code_col]] == code][1]
    url <- if (!is.na(path_col)) r[[path_col]] else NA
    if (is.na(url) || !grepl("^http", url)) url <- sprintf("%s/finngen_R12_%s.gz", FG_BASE, code)
    return(list(ncase = as.numeric(r[[case_col]]), nctrl = as.numeric(r[[ctrl_col]]),
                name = r[[name_col]], url = url))
  }
  fb <- FALLBACK_N[[code]]; if (is.null(fb)) fb <- c(NA, NA)
  list(ncase = fb[1], nctrl = fb[2], name = code,
       url = sprintf("%s/finngen_R12_%s.gz", FG_BASE, code))
}

# Drop endpoints that don't exist in R12 (e.g. H7_GLAUCPRIMOPEN)
if (!is.null(man)) {
  missing_ep <- setdiff(ENDPOINTS$code, man[[code_col]])
  if (length(missing_ep)) {
    cat("Not in R12, skipped:", paste(missing_ep, collapse = ", "), "\n")
    ENDPOINTS <- ENDPOINTS[!ENDPOINTS$code %in% missing_ep, ]
  }
}

ED_CODE <- ED_CODE_OVERRIDE
if (is.na(ED_CODE) && !is.null(man)) {
  hits <- man[grepl("erectile", man[[name_col]], ignore.case = TRUE)]
  if (nrow(hits)) {
    cat("\nErectile dysfunction endpoints in R12:\n")
    print(hits[, c(code_col, name_col, case_col, ctrl_col), with = FALSE])
    ED_CODE <- hits[[code_col]][which.max(hits[[case_col]])]
    cat("Using:", ED_CODE, "\n")
  } else cat("\nNo endpoint with 'erectile' in its name -- set ED_CODE_OVERRIDE\n")
}

get_file <- function(code) {
  f <- file.path(FG_DIR, sprintf("finngen_R12_%s.gz", code))
  if (!file.exists(f)) {
    info <- endpoint_info(code)
    urls <- unique(c(info$url,
                     sprintf("%s/finngen_R12_%s.gz", FG_BASE, code),
                     sprintf("%s/release/finngen_R12_%s.gz", FG_BASE, code)))
    ok <- FALSE
    for (u in urls) {
      cat("Downloading", code, "from", u, "...\n")
      ok <- tryCatch(download.file(u, f, mode = "wb", quiet = TRUE) == 0, error = function(e) FALSE)
      if (ok) break
    }
    if (!ok) { unlink(f); stop("download failed for ", code,
      ". Download it manually (links: https://finngen.gitbook.io/documentation/data-download) ",
      "and save it as ", f) }
  }
  f
}

# Rows for given rsIDs (rsids column can hold several, comma-separated)
read_fg_snps <- function(code, snps) {
  f <- get_file(code)
  hdr <- sub("^#", "", names(fread(cmd = sprintf("gzip -dc '%s' | head -2", f))))
  rc  <- match("rsids", hdr); if (is.na(rc)) stop("no 'rsids' column in ", f)
  pat <- paste(snps, collapse = "|")
  d <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || $%d ~ /(^|,)(%s)(,|$)/'", f, rc, pat),
             showProgress = FALSE)
  names(d) <- sub("^#", "", names(d))
  if (!nrow(d)) return(NULL)
  d <- d[, .(rsid = unlist(strsplit(rsids, ","))), by = .(chrom, pos, ref, alt, beta, sebeta, pval, af_alt)]
  d[rsid %in% snps][!duplicated(rsid)]
}

fg_outcome <- function(code, label, snps) {
  d <- read_fg_snps(code, snps); if (is.null(d) || !nrow(d)) return(NULL)
  info <- endpoint_info(code)
  d[, `:=`(ncase = info$ncase, ncontrol = info$nctrl,
           samplesize = info$ncase + info$nctrl, phen = label)]
  format_data(as.data.frame(d), type = "outcome", snp_col = "rsid", beta_col = "beta",
              se_col = "sebeta", effect_allele_col = "alt", other_allele_col = "ref",
              eaf_col = "af_alt", pval_col = "pval", ncase_col = "ncase",
              ncontrol_col = "ncontrol", samplesize_col = "samplesize", phenotype_col = "phen")
}

cat("\nCase/control counts used:\n")
counts <- rbindlist(lapply(c(ENDPOINTS$code, if (!is.na(ED_CODE)) ED_CODE), function(cd) {
  i <- endpoint_info(cd); data.table(endpoint = cd, name = i$name, ncase = i$ncase, ncontrol = i$nctrl) }))
print(counts); fwrite(counts, file.path(OUT_DIR, "r12_case_control_counts.csv"))
if (any(is.na(counts$ncase[counts$endpoint %in% ENDPOINTS$code])))
  warning("Some R12 case/control counts are missing -- Steiger for those will be NA. Fill FALLBACK_N.")

# --------------------------------------------------------- exposures ---
cat("\n==== Instruments ====\n")
get_exp <- function(id, snps, n, label) {
  a <- with_retry(function() associations(snps, id, proxies = 0))
  if (is.null(a) || !nrow(a)) stop("no exposure data for ", id)
  a <- as.data.frame(a); a$n[is.na(a$n)] <- n; a$phen <- label
  e <- format_data(a, type = "exposure", snp_col = "rsid", beta_col = "beta", se_col = "se",
                   eaf_col = "eaf", effect_allele_col = "ea", other_allele_col = "nea",
                   pval_col = "p", samplesize_col = "n", phenotype_col = "phen")
  e$id.exposure <- id
  orient_lowering(e)
}
exp_sbp  <- get_exp(SBP_ID,  c(MAIN_SNP, PAL_SNP), SBP_N,  "SBP (lowering allele)")
exp_pqtl <- get_exp(PQTL_ID, PQTL_SNP,             PQTL_N, "PDE5A protein (lowering allele)")
print(rbind(exp_sbp, exp_pqtl)[, c("exposure", "SNP", "effect_allele.exposure",
        "other_allele.exposure", "eaf.exposure", "beta.exposure", "se.exposure")])
exp_main <- exp_sbp[exp_sbp$SNP == MAIN_SNP, ]

wald <- function(e, o, action = 2) {
  h <- harmonise_data(e, o, action = action); h <- h[h$mr_keep, , drop = FALSE]
  if (!nrow(h)) return(NULL)
  r <- mr(h, method_list = "mr_wald_ratio")
  list(h = h, b = -r$b, se = r$se, p = r$pval)     # negate: per unit LOWER exposure
}

# ------------------------------------------- 1. main MR on R12 outcomes ---
cat("\n==== 1. Main MR, FinnGen R12 ====\n")
out_cache <- list(); main <- list(); st <- list()
for (i in seq_len(nrow(ENDPOINTS))) {
  ep <- ENDPOINTS[i, ]
  o <- safe(ep$code, fg_outcome(ep$code, ep$label, c(MAIN_SNP, PAL_SNP, PQTL_SNP)))
  if (is.null(o)) next
  out_cache[[ep$code]] <- o
  w <- wald(exp_main, o); if (is.null(w)) next
  main[[ep$code]] <- data.frame(outcome = ep$label, b = w$b, se = w$se, pval = w$p,
                                eaf_outcome = w$h$eaf.outcome)
  h <- w$h
  if (!is.na(h$ncase.outcome[1])) {
    r_out <- get_r_from_lor(h$beta.outcome, h$eaf.outcome, h$ncase.outcome,
                            h$ncontrol.outcome, ep$prevalence, model = "logit")
    st[[ep$code]] <- cbind(outcome = ep$label,
      steiger_test(r2_continuous(h$beta.exposure, h$se.exposure, SBP_N), r_out^2,
                   SBP_N, h$ncase.outcome + h$ncontrol.outcome))
  }
}
main <- bind_rows(main); st <- bind_rows(st)

v4 <- fread("results_v4/C_primary_results_with_fdr_and_steiger.csv")
keep_v4 <- v4[grepl("IGGC|IOP", outcome) & family == "PDE5A", .(outcome, b, se, pval)]
all6 <- rbind(as.data.table(keep_v4), as.data.table(main[, c("outcome", "b", "se", "pval")]))
all6[, `:=`(q_fdr_bh = p.adjust(pval, "BH"), p_bonferroni = p.adjust(pval, "bonferroni"))]
all6[, binary := !grepl("IOP", outcome)]
all6[, `:=`(estimate = ifelse(binary, exp(b), b),
            lo = ifelse(binary, exp(b - 1.96 * se), b - 1.96 * se),
            hi = ifelse(binary, exp(b + 1.96 * se), b + 1.96 * se))]
cat("\nAll six outcomes, per 1 mmHg lower SBP (FDR across six):\n")
print(all6[, .(outcome, estimate, lo, hi, pval, q_fdr_bh, p_bonferroni)], digits = 3)
fwrite(all6, file.path(OUT_DIR, "1_main_mr_six_outcomes.csv"))
cat("\nSteiger (R12):\n"); print(st, digits = 3)
fwrite(st, file.path(OUT_DIR, "1_steiger_r12.csv"))
cat("\nrs2389873 effect allele frequency in R12:\n"); print(main[, c("outcome", "eaf_outcome")])

# ----------------------------------------------------- 2. heterogeneity ---
cat("\n==== 2. IGGC vs FinnGen R12 strict POAG ====\n")
ig <- all6[grepl("IGGC", outcome)]; fs <- all6[grepl("strict", outcome)]
if (nrow(ig) && nrow(fs)) {
  z <- (ig$b - fs$b) / sqrt(ig$se^2 + fs$se^2)
  het <- data.frame(z = z, p_heterogeneity = 2 * pnorm(-abs(z)))
  print(het); fwrite(het, file.path(OUT_DIR, "2_heterogeneity.csv"))
}

# ------------------------------------------------ 3. strand sensitivity ---
cat("\n==== 3. Strand sensitivity (rs4834792), R12 ====\n")
ss <- list()
for (i in seq_len(nrow(ENDPOINTS))) {
  ep <- ENDPOINTS[i, ]; o <- out_cache[[ep$code]]; if (is.null(o)) next
  h <- harmonise_data(exp_sbp, o, action = 1)
  for (s in intersect(c(MAIN_SNP, PAL_SNP), h$SNP)) {
    r <- h[h$SNP == s, ][1, ]
    b <- r$beta.outcome / r$beta.exposure; se <- abs(r$se.outcome / r$beta.exposure)
    ss[[length(ss) + 1]] <- data.frame(outcome = ep$label, SNP = s,
      OR_forward = exp(-b), OR_flipped = exp(b), p = 2 * pnorm(-abs(b / se)))
  }
}
ss <- bind_rows(ss); print(ss, digits = 3)
fwrite(ss, file.path(OUT_DIR, "3_strand_sensitivity_r12.csv"))

# ------------------------------------------------------------- 4. pQTL ---
cat("\n==== 4. pQTL instrument on R12 ====\n")
pq <- list()
for (i in seq_len(nrow(ENDPOINTS))) {
  ep <- ENDPOINTS[i, ]; o <- out_cache[[ep$code]]; if (is.null(o)) next
  w <- wald(exp_pqtl, o); if (is.null(w)) next
  pq[[ep$code]] <- data.frame(outcome = ep$label, b = w$b, se = w$se, pval = w$p)
}
pq <- bind_rows(pq)
pq_old <- fread("results_pqtl/S4b_pqtl_results.csv")
pq6 <- rbind(pq_old[grepl("IGGC|IOP", outcome), .(outcome, b, se, pval)], as.data.table(pq))
pq6[, `:=`(q_fdr_bh = p.adjust(pval, "BH"), p_bonferroni = p.adjust(pval, "bonferroni"))]
pq6[, binary := !grepl("IOP", outcome)]
pq6[, `:=`(estimate = ifelse(binary, exp(b), b),
           lo = ifelse(binary, exp(b - 1.96 * se), b - 1.96 * se),
           hi = ifelse(binary, exp(b + 1.96 * se), b + 1.96 * se))]
cat("\npQTL, per SD lower PDE5A protein (FDR across six):\n")
print(pq6[, .(outcome, estimate, lo, hi, pval, q_fdr_bh, p_bonferroni)], digits = 3)
fwrite(pq6, file.path(OUT_DIR, "4_pqtl_six_outcomes.csv"))

# ---------------------------------------------- 5. ED positive control ---
cat("\n==== 5. Positive control: erectile dysfunction (R12) ====\n")
if (!is.na(ED_CODE)) {
  o_ed <- safe("ED", fg_outcome(ED_CODE, "Erectile dysfunction (FinnGen R12)",
                                c(MAIN_SNP, PQTL_SNP)))
  pc <- list()
  if (!is.null(o_ed)) for (e in list(list(exp_main, "rs2389873, per 1 mmHg lower SBP"),
                                    list(exp_pqtl, "rs4447843, per SD lower PDE5A protein"))) {
    w <- wald(e[[1]], o_ed); if (is.null(w)) next
    pc[[e[[2]]]] <- data.frame(instrument = e[[2]], endpoint = ED_CODE,
      OR = exp(w$b), lo = exp(w$b - 1.96 * w$se), hi = exp(w$b + 1.96 * w$se), p = w$p)
  }
  pc <- bind_rows(pc); print(pc, digits = 3)
  cat("Expected direction if the instrument captures PDE5 inhibition: OR < 1\n")
  fwrite(pc, file.path(OUT_DIR, "5_positive_control_ED.csv"))
} else cat("Skipped (no ED endpoint identified)\n")

# ------------------------------------------------- 6. coloc with R12 ---
cat("\n==== 6. Coloc: SBP x FinnGen R12 strict POAG ====\n")
cl <- safe("coloc", {
  sbp <- as.data.table(with_retry(function() associations(REGION37, SBP_ID, proxies = 0)))
  sbp <- sbp[!is.na(beta) & se > 0 & !is.na(eaf) & grepl("^rs", rsid)][!duplicated(rsid)]
  f <- get_file("H7_GLAUCOMA_POAG")
  fg <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || ($1==\"%d\" && $2>=%d && $2<=%d)'",
                            f, FG_CHR, FG_START38, FG_END38), showProgress = FALSE)
  names(fg) <- sub("^#", "", names(fg))
  fg <- fg[, .(rsid = unlist(strsplit(rsids, ","))), by = .(beta, sebeta)][!duplicated(rsid)]
  common <- intersect(sbp$rsid, fg$rsid)
  s1 <- sbp[match(common, rsid)]; s2 <- fg[match(common, rsid)]
  info <- endpoint_info("H7_GLAUCOMA_POAG")
  d1 <- list(snp = common, beta = s1$beta, varbeta = s1$se^2, MAF = pmin(s1$eaf, 1 - s1$eaf),
             N = ifelse(is.na(s1$n), median(s1$n, na.rm = TRUE), s1$n), type = "quant")
  d2 <- list(snp = common, beta = s2$beta, varbeta = s2$sebeta^2,
             N = info$ncase + info$nctrl, s = info$ncase / (info$ncase + info$nctrl), type = "cc")
  r  <- coloc.abf(d1, d2); rs <- coloc.abf(d1, d2, p12 = 1e-6)
  data.frame(comparison = "SBP x strict POAG (FinnGen R12)", n_snps = length(common),
             t(signif(r$summary[-1], 3)), PP.H4_p12_1e6 = signif(rs$summary["PP.H4.abf"], 3))
})
if (!is.null(cl)) { print(cl); fwrite(cl, file.path(OUT_DIR, "6_coloc_r12.csv")) }

cat("\nDone. Outputs in", OUT_DIR, "\n")
sink(file.path(OUT_DIR, "sessionInfo.txt")); print(sessionInfo()); sink()
