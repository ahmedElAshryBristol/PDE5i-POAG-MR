###############################################################################
# 07_multivariant_cis_mr.R
#
# Multi-variant cis-MR at PDE5A, as suggested in review:
#   * exposures: SBP and DBP (Evangelou 2018, ieu-b-38 / ieu-b-39) and, if it
#     can be downloaded, SBP from Keaton et al. 2024 (GCST90310294, n ~1.03M)
#   * instrument sets from the PDE5A +/- 150 kb window, P < 5e-8:
#       r2 < 0.001 (single signal), r2 < 0.1, r2 < 0.3 (clump window 10 Mb so
#       the whole cis region is clumped together), and all GW-significant
#       variants (PCA method only)
#   * methods: Wald ratio (1 variant); IVW and MR-Egger allowing for
#     correlation (LD matrix, 1000G EUR); PCA-IVW (Burgess et al. 2017)
#   * outcomes: POAG (IGGC), FinnGen R12 strict POAG / all glaucoma / NTG,
#     IOP, and erectile dysfunction (FinnGen R12, positive control)
#   * diagnostic for the clumping question: positions / LD of the variants
#     retained by the original r2 < 0.001, 250 kb clump
#
# All estimates are per 1 mmHg LOWER blood pressure (OR for binary outcomes).
#
# Needs: install.packages("MendelianRandomization"); OpenGWAS token; the
# IGGC file and finngen_r12/ files from scripts 01/04.
#     Rscript R/07_multivariant_cis_mr.R
# Outputs go to results_multivariant/.
###############################################################################

suppressPackageStartupMessages({
  library(TwoSampleMR); library(ieugwasr); library(data.table)
  library(MendelianRandomization)
})
OUT <- "results_multivariant"; dir.create(OUT, showWarnings = FALSE)
options(timeout = 7200)

REGION37 <- "4:120265550-120700146"
P_THR <- 5e-8
IGGC_FILE <- "GCST90011767_buildGRCh37.tsv.gz"; IGGC_N <- c(15229, 177473)
FG <- list(
  list(code = "H7_GLAUCOMA_POAG",     label = "POAG strict (FinnGen R12)",  n = c(10832, 473757)),
  list(code = "H7_GLAUCOMA",          label = "All glaucoma (FinnGen R12)", n = c(26591, 473757)),
  list(code = "H7_GLAUCOMA_NTG",      label = "NTG (FinnGen R12)",          n = c(2938, 473757)),
  list(code = "ERECTILE_DYSFUNCTION", label = "Erectile dysfunction (FinnGen R12, positive control)", n = c(2886, 215272)))
IOP_ID <- "ebi-a-GCST004074"
KEATON_DIR <- "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90310001-GCST90311000/GCST90310294/"
KEATON_N <- 1028980

with_retry <- function(fn, tries = 4, wait = 20) {
  for (k in seq_len(tries)) {
    r <- tryCatch(fn(), error = function(e) e)
    if (!inherits(r, "error")) return(r)
    message("  error (", conditionMessage(r), ")", if (k < tries) ", retrying" else "")
    if (k < tries) Sys.sleep(wait)
  }
  NULL
}
safe <- function(label, expr) tryCatch(expr, error = function(e) {
  message("!! ", label, ": ", conditionMessage(e)); NULL })

# ------------------------------------------------------------ exposures ---
cat("\n==== Exposures (PDE5A window) ====\n")
reg <- as.data.table(with_retry(function() associations(REGION37, c("ieu-b-38", "ieu-b-39"), proxies = 0)))
if (!nrow(reg)) stop("No data from OpenGWAS -- check your token")
reg <- reg[!is.na(beta) & se > 0 & grepl("^rs", rsid)]
region_rsids <- unique(reg$rsid)

exp_tables <- list(
  "SBP (Evangelou)" = reg[id == "ieu-b-38", .(rsid, ea, nea, eaf, beta, se, p, n)],
  "DBP (Evangelou)" = reg[id == "ieu-b-39", .(rsid, ea, nea, eaf, beta, se, p, n)])

# Keaton 2024 SBP (optional): download, keep the window's rsIDs
keaton <- safe("Keaton 2024 download", {
  f <- "keaton_sbp_GCST90310294.tsv.gz"
  if (!file.exists(f)) {
    idx <- paste(readLines(KEATON_DIR, warn = FALSE), collapse = "\n")
    files <- unique(regmatches(idx, gregexpr('href="[^"]+\\.(tsv|txt)\\.gz"', idx))[[1]])
    files <- gsub('href="|"', "", files)
    if (!length(files)) {
      hidx <- paste(readLines(paste0(KEATON_DIR, "harmonised/"), warn = FALSE), collapse = "\n")
      files <- paste0("harmonised/", gsub('href="|"', "", unique(regmatches(hidx, gregexpr('href="[^"]+\\.tsv\\.gz"', hidx))[[1]])))
    }
    if (!length(files)) stop("no summary statistics file found in ", KEATON_DIR)
    cat("Downloading Keaton SBP:", files[1], "(large file, may take a while)\n")
    download.file(paste0(KEATON_DIR, files[1]), f, mode = "wb", quiet = TRUE)
  }
  hdr <- names(fread(cmd = sprintf("gzip -dc '%s' | head -2", f)))
  pick <- function(...) { for (x in c(...)) if (x %in% hdr) return(x); NA }
  c_rs <- pick("rsid", "rs_id", "hm_rsid", "variant_id", "SNP", "MarkerName")
  if (is.na(c_rs)) stop("no rsID column in Keaton file; columns: ", paste(hdr, collapse = ", "))
  writeLines(region_rsids, "tmp_region_rsids.txt")
  d <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==FNR{a[$1];next} FNR==1 || ($%d in a)' tmp_region_rsids.txt -",
                           f, match(c_rs, hdr)), showProgress = FALSE)
  unlink("tmp_region_rsids.txt")
  g <- function(...) { x <- pick(...); if (is.na(x)) NA else d[[x]] }
  out <- data.table(rsid = d[[c_rs]], ea = toupper(g("effect_allele", "hm_effect_allele", "A1")),
                    nea = toupper(g("other_allele", "hm_other_allele", "A2")),
                    eaf = as.numeric(g("effect_allele_frequency", "hm_effect_allele_frequency", "Freq1", "EAF")),
                    beta = as.numeric(g("beta", "hm_beta", "Effect", "BETA")),
                    se = as.numeric(g("standard_error", "SE", "StdErr", "se")),
                    p = as.numeric(g("p_value", "P", "P-value", "pval")), n = KEATON_N)
  out[!is.na(beta) & se > 0]
})
if (!is.null(keaton) && nrow(keaton)) {
  exp_tables[["SBP (Keaton 2024)"]] <- keaton
  cat("Keaton SBP: ", nrow(keaton), " window variants\n")
}

to_exposure <- function(d, label) {
  d <- as.data.frame(d[!duplicated(rsid)]); d$phen <- label
  e <- format_data(d, type = "exposure", snp_col = "rsid", beta_col = "beta", se_col = "se",
                   eaf_col = "eaf", effect_allele_col = "ea", other_allele_col = "nea",
                   pval_col = "p", samplesize_col = "n", phenotype_col = "phen")
  e$id.exposure <- label; e
}

# The palindromic lead rs4834792 (MAF 0.48) cannot be strand-aligned and is
# dropped at harmonisation, so it is swapped for its perfect proxy rs2389873
# (r2 = 1.00), as in the main analysis.
PROXY <- c(rs4834792 = "rs2389873")
clump_set <- function(d, r2, kb, proxy = TRUE) {
  g <- d[p < P_THR][!duplicated(rsid)]
  if (nrow(g) <= 1) out <- g$rsid else {
    cl <- with_retry(function() ld_clump(data.frame(rsid = g$rsid, pval = g$p, id = "x"),
                                        clump_kb = kb, clump_r2 = r2, clump_p = P_THR, pop = "EUR"))
    out <- cl$rsid
  }
  if (proxy) for (k in names(PROXY)) if (k %in% out && PROXY[[k]] %in% d$rsid) out[out == k] <- PROXY[[k]]
  unique(out)
}

# --------------------------------------------- clumping diagnostic (point 1) ---
cat("\n==== Clumping diagnostic (SBP, Evangelou) ====\n")
sbp <- exp_tables[["SBP (Evangelou)"]]
c250 <- clump_set(sbp, 0.001, 250, proxy = FALSE); c10m <- clump_set(sbp, 0.001, 10000, proxy = FALSE)
cat("r2 < 0.001, 250 kb window retains:", paste(c250, collapse = ", "), "\n")
cat("r2 < 0.001, 10 Mb window retains: ", paste(c10m, collapse = ", "), "\n")
pos <- as.data.table(with_retry(function() associations(c250, "ieu-b-38", proxies = 0)))
if ("position" %in% names(pos)) print(pos[, .(rsid, position, p)])
if (length(c250) > 1) { cat("Pairwise r2:\n"); print(round(ld_matrix(c250, with_alleles = FALSE, pop = "EUR")^2, 3)) }
fwrite(data.table(window_250kb = paste(c250, collapse = ";"), window_10Mb = paste(c10m, collapse = ";")),
       file.path(OUT, "0_clumping_diagnostic.csv"))

# ------------------------------------------------------------- outcomes ---
cat("\n==== Outcomes (regional) ====\n")
read_iggc <- function() {
  hdr <- names(fread(cmd = sprintf("gzip -dc '%s' | head -2", IGGC_FILE)))
  ci <- match("chromosome", hdr); pi <- match("base_pair_location", hdr)
  d <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || ($%d==4 && $%d>=120265550 && $%d<=120700146)'",
                           IGGC_FILE, ci, pi, pi), showProgress = FALSE)
  d <- d[!duplicated(variant_id)]
  format_data(as.data.frame(d[, .(SNP = variant_id, beta, se = standard_error, ea = effect_allele, oa = other_allele,
                                  p = p_value, ncase = IGGC_N[1], ncontrol = IGGC_N[2], phen = "POAG (IGGC)")]),
              type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se", effect_allele_col = "ea",
              other_allele_col = "oa", pval_col = "p", ncase_col = "ncase", ncontrol_col = "ncontrol", phenotype_col = "phen")
}
read_fg <- function(o) {
  f <- sprintf("finngen_r12/finngen_R12_%s.gz", o$code)
  if (!file.exists(f)) stop("missing ", f, " (run script 04 first)")
  d <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || ($1==\"4\" && $2>=118500000 && $2<=121500000)'", f),
             showProgress = FALSE)
  names(d) <- sub("^#", "", names(d))
  d <- d[, .(SNP = unlist(strsplit(rsids, ","))), by = .(ref, alt, beta, sebeta, pval, af_alt)][!duplicated(SNP)]
  d <- d[SNP %in% region_rsids]
  format_data(as.data.frame(d[, .(SNP, beta, se = sebeta, ea = alt, oa = ref, eaf = af_alt, p = pval,
                                  ncase = o$n[1], ncontrol = o$n[2], phen = o$label)]),
              type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se", effect_allele_col = "ea",
              other_allele_col = "oa", eaf_col = "eaf", pval_col = "p", ncase_col = "ncase",
              ncontrol_col = "ncontrol", phenotype_col = "phen")
}
outcomes <- list("POAG (IGGC)" = safe("IGGC", read_iggc()))
for (o in FG) outcomes[[o$label]] <- safe(o$code, read_fg(o))
iop_all <- safe("IOP", with_retry(function() extract_outcome_data(region_rsids, IOP_ID, proxies = FALSE)))
if (!is.null(iop_all)) { iop_all$outcome <- "IOP (Springelkamp, IGGC)"; outcomes[["IOP (Springelkamp, IGGC)"]] <- iop_all }
outcomes <- outcomes[!sapply(outcomes, is.null)]
for (n in names(outcomes)) cat(sprintf("  %-55s %5d variants\n", n, nrow(outcomes[[n]])))

# -------------------------------------------------------------- methods ---
harm_ld <- if (exists("harmonise_ld_dat", where = asNamespace("TwoSampleMR")))
  getFromNamespace("harmonise_ld_dat", "TwoSampleMR") else stop("TwoSampleMR::harmonise_ld_dat not found")

pca_ivw <- function(bx, bxse, by, byse, rho, thres = 0.99) {
  Phi <- (bx / byse) %o% (bx / byse) * rho
  pc <- prcomp(Phi, scale. = FALSE)
  K <- which(cumsum(pc$sdev^2 / sum(pc$sdev^2)) > thres)[1]
  W <- pc$rotation[, 1:K, drop = FALSE]
  bx0 <- as.numeric(t(W) %*% bx); by0 <- as.numeric(t(W) %*% by)
  Om <- t(W) %*% ((byse %o% byse) * rho) %*% W
  Oi <- solve(Om)
  est <- as.numeric(solve(t(bx0) %*% Oi %*% bx0) %*% t(bx0) %*% Oi %*% by0)
  se_f <- sqrt(as.numeric(solve(t(bx0) %*% Oi %*% bx0)))
  res <- by0 - est * bx0
  Q <- as.numeric(t(res) %*% Oi %*% res)
  se_r <- if (K > 1) se_f * max(1, sqrt(Q / (K - 1))) else se_f
  list(b = est, se = se_r, k = K)
}

row_out <- function(exposure, set, outcome, method, nsnp, b, se, binary, extra = NA) {
  b <- -b   # per 1 mmHg LOWER blood pressure
  data.table(exposure, instrument_set = set, outcome, method, n_variants = nsnp,
             estimate = if (binary) exp(b) else b,
             lo = if (binary) exp(b - 1.96 * se) else b - 1.96 * se,
             hi = if (binary) exp(b + 1.96 * se) else b + 1.96 * se,
             p = 2 * pnorm(-abs(b / se)), note = extra)
}

ld_cache <- list()
get_ld <- function(snps) {
  key <- paste(sort(snps), collapse = ",")
  if (is.null(ld_cache[[key]])) ld_cache[[key]] <<- with_retry(function() ld_matrix(snps, with_alleles = TRUE, pop = "EUR"))
  ld_cache[[key]]
}

run_set <- function(expo_label, set_label, snps, methods) {
  e <- to_exposure(exp_tables[[expo_label]][rsid %in% snps], expo_label)
  res <- list()
  for (on in names(outcomes)) {
    o <- outcomes[[on]]; o <- o[o$SNP %in% snps, ]
    if (!nrow(o)) next
    act <- if (grepl("IGGC\\)$", on) && !grepl("IOP", on)) 3 else 2
    o <- o[!duplicated(o$SNP), ]
    h <- suppressMessages(harmonise_data(e, o, action = act)); h <- h[h$mr_keep, ]
    h <- h[!duplicated(h$SNP), ]
    binary <- !grepl("IOP", on)
    if (nrow(h) == 0) next
    if (nrow(h) == 1) {
      w <- mr(h, method_list = "mr_wald_ratio")
      res[[length(res) + 1]] <- row_out(expo_label, set_label, on, "Wald ratio", 1, w$b, w$se, binary, h$SNP)
      next
    }
    ld <- get_ld(h$SNP)
    if (is.null(ld) || is.null(dim(ld))) next
    ldsnps <- sapply(strsplit(rownames(ld), "_"), `[`, 1)
    h <- h[h$SNP %in% ldsnps, ]
    h <- h[order(match(h$SNP, ldsnps)), ]
    if (nrow(h) == 1) {
      w <- mr(h, method_list = "mr_wald_ratio")
      res[[length(res) + 1]] <- row_out(expo_label, set_label, on, "Wald ratio", 1, w$b, w$se, binary, h$SNP)
      next
    }
    hl <- harm_ld(h, ld); h2 <- hl$x; rho <- hl$ld
    if (nrow(h2) < 2) next
    inp <- mr_input(bx = h2$beta.exposure, bxse = h2$se.exposure, by = h2$beta.outcome,
                    byse = h2$se.outcome, correlation = rho, snps = h2$SNP)
    k <- nrow(h2)
    if ("ivw" %in% methods) {
      r <- safe("IVW", mr_ivw(inp, correl = TRUE))
      if (!is.null(r)) res[[length(res) + 1]] <- row_out(expo_label, set_label, on, "IVW (correlated)", k, r@Estimate, r@StdError, binary)
    }
    if ("egger" %in% methods && k >= 3) {
      r <- safe("Egger", mr_egger(inp, correl = TRUE))
      if (!is.null(r)) res[[length(res) + 1]] <- row_out(expo_label, set_label, on, "MR-Egger (correlated)", k,
          r@Estimate, r@StdError.Est, binary, sprintf("intercept P = %.2g", r@Pvalue.Int))
    }
    if ("pca" %in% methods) {
      r <- safe("PCA-IVW", pca_ivw(h2$beta.exposure, h2$se.exposure, h2$beta.outcome, h2$se.outcome, rho))
      if (!is.null(r)) res[[length(res) + 1]] <- row_out(expo_label, set_label, on, "PCA-IVW", k, r$b, r$se, binary,
                                                          sprintf("%d PCs", r$k))
    }
  }
  rbindlist(res)
}

# ------------------------------------------------------------------ run ---
all_res <- list(); sets_info <- list()
for (ex in names(exp_tables)) {
  d <- exp_tables[[ex]]
  cat("\n==== ", ex, ": ", nrow(d[p < P_THR]), " GW-significant window variants ====\n", sep = "")
  if (nrow(d[p < P_THR]) == 0) next
  sets <- list(
    "single SNP (rs2389873)" = list(snps = intersect("rs2389873", d$rsid), methods = character(0)),
    "r2 < 0.001" = list(snps = clump_set(d, 0.001, 10000), methods = c("ivw", "egger", "pca")),
    "r2 < 0.1"   = list(snps = clump_set(d, 0.1,   10000), methods = c("ivw", "egger", "pca")),
    "r2 < 0.3"   = list(snps = clump_set(d, 0.3,   10000), methods = c("ivw", "egger", "pca")),
    "all GW-significant" = list(snps = head(d[p < P_THR][order(p)]$rsid, 500), methods = c("pca")))
  for (s in names(sets)) {
    sn <- sets[[s]]$snps
    sets_info[[length(sets_info) + 1]] <- data.table(exposure = ex, set = s, n = length(sn),
      snps = paste(head(sn, 30), collapse = ";"),
      mean_F = mean((d[rsid %in% sn]$beta / d[rsid %in% sn]$se)^2))
    cat(sprintf("  %-24s %3d variants: %s\n", s, length(sn), paste(head(sn, 8), collapse = ", ")))
    r <- safe(paste(ex, s), run_set(ex, s, sn, sets[[s]]$methods))
    if (!is.null(r)) all_res[[length(all_res) + 1]] <- r
  }
}
res <- rbindlist(all_res, fill = TRUE)
fwrite(rbindlist(sets_info), file.path(OUT, "1_instrument_sets.csv"))
fwrite(res, file.path(OUT, "2_multivariant_results.csv"))

cat("\n================ RESULTS (per 1 mmHg lower BP) ================\n")
options(width = 200)
print(res[, .(exposure, instrument_set, outcome = substr(outcome, 1, 28), method, n_variants,
              est = round(estimate, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), note)])
cat("\nDone. Outputs in", OUT, "\n")
sink(file.path(OUT, "sessionInfo.txt")); print(sessionInfo()); sink()
