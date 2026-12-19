###############################################################################
# 06_steiger_prevalence_and_artery_direction.R
#
#   1. Steiger sensitivity to the assumed population prevalence used for the
#      liability-scale r2 of binary outcomes (0.5% to 5%), for IGGC POAG and
#      the three FinnGen R12 endpoints
#   2. Direction of effect of the SBP-lowering A allele of rs2389873 on
#      PDE5A, ARLN and USP53 expression in GTEx artery tissues
#
# Uses files already downloaded by scripts 04/05 (no OpenGWAS token needed).
# Run from the same folder:
#     Rscript R/06_steiger_prevalence_and_artery_direction.R
# Outputs go to results_revision/.
###############################################################################

suppressPackageStartupMessages({
  library(TwoSampleMR)   # get_r_from_lor
  library(data.table)
  library(seqminer)
})
OUT_DIR <- "results_revision"; dir.create(OUT_DIR, showWarnings = FALSE)

SNP <- "rs2389873"
# Exposure: A allele (SBP-lowering), from the main analysis
EXP_BETA <- -0.1972; EXP_SE <- 0.0303; EXP_N <- 757601; EXP_EAF <- 0.5204
PREVALENCES <- c(0.005, 0.01, 0.02, 0.03, 0.05)

r2_continuous <- function(beta, se, n) { t2 <- (beta / se)^2; t2 / (t2 + n - 2) }
r2_exp <- r2_continuous(EXP_BETA, EXP_SE, EXP_N)

# ---------------------------------------------- outcome rows for rs2389873 ---
fg_row <- function(code) {
  f <- sprintf("finngen_r12/finngen_R12_%s.gz", code)
  if (!file.exists(f)) stop("missing ", f)
  d <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || $5 ~ /(^|,)%s(,|$)/'", f, SNP),
             showProgress = FALSE)
  names(d) <- sub("^#", "", names(d))
  d[1, .(pos, ref, alt, beta, se = sebeta, eaf = af_alt)]
}
iggc_row <- function() {
  f <- "GCST90011767_buildGRCh37.tsv.gz"
  hdr <- names(fread(cmd = sprintf("gzip -dc '%s' | head -2", f)))
  vc <- match("variant_id", hdr)
  d <- fread(cmd = sprintf("gzip -dc '%s' | awk -F'\\t' 'NR==1 || $%d==\"%s\"'", f, vc, SNP),
             showProgress = FALSE)
  d[1, .(beta, se = standard_error, eaf = EXP_EAF)]      # IGGC has no EAF
}

outs <- list(
  list(label = "POAG (IGGC)",               row = iggc_row(),               ncase = 15229, nctrl = 177473),
  list(label = "POAG strict (FinnGen R12)",  row = fg_row("H7_GLAUCOMA_POAG"), ncase = 10832, nctrl = 473757),
  list(label = "All glaucoma (FinnGen R12)", row = fg_row("H7_GLAUCOMA"),      ncase = 26591, nctrl = 473757),
  list(label = "NTG (FinnGen R12)",          row = fg_row("H7_GLAUCOMA_NTG"),  ncase = 2938,  nctrl = 473757))

# -------------------------------------------- 1. Steiger x prevalence grid ---
cat("\n==== 1. Steiger sensitivity to assumed prevalence ====\n")
cat(sprintf("r2 SBP = %.3g\n", r2_exp))
st <- rbindlist(lapply(outs, function(o) rbindlist(lapply(PREVALENCES, function(k) {
  r <- get_r_from_lor(o$row$beta, o$row$eaf, o$ncase, o$nctrl, k, model = "logit")
  n_out <- o$ncase + o$nctrl
  z <- (atanh(sqrt(r2_exp)) - atanh(abs(r))) / sqrt(1 / (EXP_N - 3) + 1 / (n_out - 3))
  data.table(outcome = o$label, prevalence = k, r2_outcome = r^2,
             steiger_z = z, steiger_p = 2 * pnorm(-abs(z)),
             direction = ifelse(r2_exp > r^2, "SBP -> outcome", "outcome -> SBP"))
}))))
print(st, digits = 3)
fwrite(st, file.path(OUT_DIR, "4_steiger_prevalence_sensitivity.csv"))

# -------------------------------------- 2. artery eQTL direction for SNP ---
cat("\n==== 2. rs2389873 A allele on artery expression (GTEx v8) ====\n")
pos38 <- outs[[2]]$row$pos
cat("rs2389873 GRCh38 position:", pos38, "\n")
GENES <- c(PDE5A = "ENSG00000138735", ARLN = "ENSG00000164096", USP53 = "ENSG00000145390")
DATASETS <- data.table(tissue = c("Artery (aorta)", "Artery (coronary)", "Artery (tibial)"),
                       study = "QTS000015", dataset = c("QTD000131", "QTD000136", "QTD000141"))
EQ_COLS <- c("molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
             "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
             "molecular_trait_object_id", "gene_id", "median_tpm", "rsid")
dirs <- list()
for (i in seq_len(nrow(DATASETS))) {
  url <- sprintf("http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/%s/%s/%s.all.tsv.gz",
                 DATASETS$study[i], DATASETS$dataset[i], DATASETS$dataset[i])
  x <- tryCatch(tabix.read.table(url, sprintf("4:%d-%d", pos38, pos38), stringsAsFactors = FALSE),
                error = function(e) NULL)
  if (is.null(x) || !nrow(x)) { cat("  no data for", DATASETS$tissue[i], "\n"); next }
  names(x) <- EQ_COLS; x <- as.data.table(x)[gene_id %in% GENES]
  # eQTL Catalogue beta is for the ALT allele; express it for the A allele
  x[, beta_A := fifelse(alt == "A", beta, fifelse(ref == "A", -beta, NA_real_))]
  x[, gene := names(GENES)[match(gene_id, GENES)]]
  dirs[[i]] <- x[, .(tissue = DATASETS$tissue[i], gene, ref, alt, beta_A, se, pvalue,
                     direction_A = fifelse(beta_A < 0, "lower expression", "higher expression"))]
  Sys.sleep(2)
}
dirs <- rbindlist(dirs)
print(dirs, digits = 3)
cat("\nFor reference, whole blood (eQTLGen): A allele lowers PDE5A (beta -0.15),",
    "raises ARLN (+0.33) and USP53 (+0.26).\n")
fwrite(dirs, file.path(OUT_DIR, "5_artery_eqtl_direction.csv"))
cat("\nDone. Outputs in", OUT_DIR, "\n")
