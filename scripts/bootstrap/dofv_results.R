# =====================================================================
# IW2 - Tomovicen : dOFV results of the run30 bootstrap (step 3 of 3)
#
#   step 1  make_dofv_models.R  writes the 501 models (dofv_000 ... dofv_500)
#   step 2  run_dofv.bat        runs them with PsN execute (3 batches)
#   step 3  this script         reads the OFV of each model, computes the
#                               dOFV, prints the numbers of README_dofv.md
#                               and draws the plot
#
# dOFV = OFV of run30 on the original data with the parameters of one
# bootstrap sample - OFV with the run30 estimates (dofv_000).
# It is compared with a chi-square distribution with df = 23 (number of
# estimated parameters of run30). Method: Dosne et al. 2016.
#
# This is the R version of the Python code that made the result files of
# results/bootstrap/dofv_run30/. It writes its own copies in
# runs/dofv_run30_R/results/ (ignored by Git: nothing in results/ is
# overwritten) and section 7 checks that the values are the same.
# Run from the repository root (open iw2-tomovicen-poppk.Rproj).
# =====================================================================

pacman::p_load(ggplot2)

dofv_dir <- file.path("results", "bootstrap", "dofv_run30")
out_dir  <- file.path("runs", "dofv_run30_R", "results")      # check folder, ignored by Git
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
df <- 23                                                       # estimated parameters of run30

# ---------------------------------------------------------------------
# 1. OFV of the 501 models (PsN raw results of the 3 batches)
#    PsN numbers the models of each batch 1, 2, 3... in the order of the
#    execute command, so: dofv number = first model of the batch + PsN number - 1
# ---------------------------------------------------------------------
read_batch <- function(start) {
  x <- read.csv(file.path(dofv_dir, "psn_raw_results", sprintf("raw_results_dofv_%03d.csv", start)),
                check.names = FALSE)
  x$dofv_number <- start + x$model - 1
  x
}
psn <- rbind(read_batch(0), read_batch(167), read_batch(334))
psn <- psn[order(psn$dofv_number), ]
stopifnot(nrow(psn) == 501, all(psn$dofv_number == 0:500))

# ---------------------------------------------------------------------
# 2. The bootstrap samples, in the same order as the models
#    (run30 itself, then boot1 samples 1-200, then boot2 samples 1-300)
# ---------------------------------------------------------------------
read_boot <- function(folder, set) {
  x <- read.csv(file.path("results", "bootstrap", folder, "raw_results_run30_boot.csv"),
                check.names = FALSE)
  x <- x[order(x$model), ]                                    # model 0 = run30 itself
  x$bootstrap <- ifelse(x$model == 0, "run30", set)
  x
}
b1   <- read_boot("run30_b1_200", "boot1")
b2   <- read_boot("run30_b2_300", "boot2")
boot <- rbind(b1, b2[b2$model > 0, ])                         # run30 only once
stopifnot(nrow(boot) == 501)

# Check that each model contains the parameters of the right sample:
# with MAXEVAL=0 NONMEM keeps the parameters of the .mod file, so the 23
# parameter columns of PsN (after "ofv") must equal the bootstrap estimates
par_psn  <- as.matrix(psn[,  which(names(psn)  == "ofv") + 1:23])
par_boot <- as.matrix(boot[, which(names(boot) == "ofv") + 1:23])
max_diff <- max(abs(par_psn - par_boot) / abs(par_boot))
cat("Largest relative difference between model parameters and bootstrap estimates:",
    signif(max_diff, 2), "(expected: 0)\n")

# ---------------------------------------------------------------------
# 3. dOFV table and files
# ---------------------------------------------------------------------
res <- data.frame(dofv                         = psn$dofv_number,
                  bootstrap                    = boot$bootstrap,
                  sample                       = boot$model,
                  boot_minimization_successful = boot$minimization_successful,
                  boot_rounding_errors         = boot$rounding_errors,
                  boot_near_boundary           = boot$estimate_near_boundary,
                  ofv_original_data            = psn$ofv)
res$dOFV <- res$ofv_original_data - res$ofv_original_data[1]  # line 1 = dofv_000 (run30 estimates)
cat("Reference OFV (dofv_000):", round(res$ofv_original_data[1], 3),
    "| OFV of run30:", round(boot$ofv[1], 3), "\n")

write.csv(res, file.path(out_dir, "dofv_results.csv"), row.names = FALSE)
folders <- c(boot1 = "run30_b1_200", boot2 = "run30_b2_300")
for (s in names(folders)) {                                   # format read by dofv_combined.R
  x <- res[res$bootstrap == s, ]
  write.csv(data.frame(model = x$sample, ofv = x$ofv_original_data, dofv = x$dOFV),
            file.path(out_dir, paste0("dofv_original_data_", s, ".csv")), row.names = FALSE)
}

# ---------------------------------------------------------------------
# 4. Numbers of README_dofv.md (the 500 samples, without dofv_000)
# ---------------------------------------------------------------------
k   <- res[-1, ]
d   <- k$dOFV
q95 <- qchisq(0.95, df)                                       # 35.2
cat("\n--- dOFV of the 500 samples ---\n")
cat("median", round(median(d), 1), "(chi-square:", round(qchisq(0.5, df), 1), ")",
    "| mean", round(mean(d), 1), "(chi-square:", df, ")\n")
probs <- c(0.05, 0.25, 0.75, 0.95)
print(round(rbind(dOFV = quantile(d, probs), chi_square = qchisq(probs, df)), 1))
cat("range", round(min(d), 1), "to", round(max(d)), "\n")
cat("above the 95th percentile of chi-square(23) (", round(q95, 1), "):",
    sum(d > q95), "of", length(d), "(", round(100 * mean(d > q95), 1), "% ; expected 5 %)\n")

ok <- k$boot_minimization_successful == 1
cat("Successful minimizations only:", sum(ok), "samples, median", round(median(d[ok]), 1), "|",
    round(100 * mean(d[ok] > q95), 1), "% above", round(q95, 1), "\n")
re <- k$boot_rounding_errors == 1
cat("Rounding errors:", sum(re), "samples, dOFV from", round(min(d[re]), 1), "to", round(max(d[re]), 1), "\n")
nb <- k$boot_near_boundary == 1
cat("Near boundary:", sum(nb), "samples, median dOFV", round(median(d[nb]), 1),
    "vs", round(median(d[!nb]), 1), "for the others\n")

# ---------------------------------------------------------------------
# 5. Which parameters go with the large dOFV?
#    distance of each sample to run30 = |log(estimate / run30 estimate)|;
#    Spearman correlation between this distance and the dOFV, per parameter
# ---------------------------------------------------------------------
p_boot <- par_boot[-1, ]                                      # the 500 samples
p_run30 <- par_boot[1, ]                                      # run30 estimates
rho <- numeric(23)
names(rho) <- colnames(par_boot)
for (j in 1:23) {
  distance <- abs(log(abs(p_boot[, j] / p_run30[j])))         # abs() inside: a covariance can be negative
  rho[j]   <- cor(distance, d, method = "spearman")
}
cat("\n--- Highest Spearman correlations (distance to run30 vs dOFV) ---\n")
print(round(head(sort(rho, decreasing = TRUE), 4), 2))

om_fpe <- p_boot[, 20]                                        # omega2 of the IIV on FPE
cor_v_clm <- p_boot[, 18] / sqrt(p_boot[, 17] * p_boot[, 19]) # correlation V-CLM = cov / (SD V x SD CLM)
cat("omega2(FPE) < 1e-4:", sum(om_fpe < 1e-4), "samples, of which",
    sum(om_fpe < 1e-4 & d > q95), "above", round(q95, 1), "\n")
cat("V-CLM correlation > 0.99:", sum(cor_v_clm > 0.99), "samples, of which",
    sum(cor_v_clm > 0.99 & d > q95), "above", round(q95, 1), "\n")

# ---------------------------------------------------------------------
# 6. Plot: sorted dOFV against the chi-square(23) quantiles
# ---------------------------------------------------------------------
n    <- length(d)
prob <- (seq_len(n) - 0.5) / n                                # quantile of each sorted sample
plot_df <- rbind(
  data.frame(quantile = prob, dOFV = sort(d),          curve = "Bootstrap dOFV (500 samples)"),
  data.frame(quantile = prob, dOFV = qchisq(prob, df), curve = "Theoretical chi-square (df = 23)"))
p <- ggplot(plot_df, aes(x = quantile, y = dOFV, colour = curve)) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = c("#1f77b4", "black"), name = NULL) +
  coord_cartesian(ylim = c(0, 120)) +                         # zoom: the few largest dOFV are cut
  labs(x = "Quantile", y = "dOFV (original data)",
       title = "dOFV distribution of the run30 bootstrap vs theoretical chi-square",
       subtitle = paste0("Bootstrap above chi-square = uncertainty overestimated (conservative CIs); ",
                         sum(d > 120), " samples with dOFV > 120 not shown (max ", round(max(d)), ")")) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "dofv_vs_chisq23.png"), p, width = 8, height = 5.5, dpi = 150)
cat("\nFiles written in", out_dir, "\n")

# ---------------------------------------------------------------------
# 7. Check: same values as the files in results/ (made by the first version)?
# ---------------------------------------------------------------------
old <- read.csv(file.path(dofv_dir, "dofv_results.csv"))
same_results <- nrow(old) == 501 &&
  all(old$bootstrap == res$bootstrap, old$sample == res$sample,
      old$boot_minimization_successful == res$boot_minimization_successful,
      old$boot_rounding_errors == res$boot_rounding_errors,
      old$boot_near_boundary == res$boot_near_boundary,
      abs(old$dOFV - res$dOFV) < 1e-4)                        # the old file has 4 decimals
cat("Same values as dofv_results.csv:", same_results, "\n")

key <- read.csv(file.path(dofv_dir, "dofv_key.csv"))
same_key <- nrow(key) == 501 &&
  all(key$bootstrap == res$bootstrap, key$sample == res$sample,
      key$minimization_successful == res$boot_minimization_successful,
      key$rounding_errors == res$boot_rounding_errors,
      key$estimate_near_boundary == res$boot_near_boundary)
cat("Same models and samples as dofv_key.csv:", same_key, "\n")

for (s in names(folders)) {
  old <- read.csv(file.path("results", "bootstrap", folders[[s]], "dofv_original_data.csv"))
  x   <- res[res$bootstrap == s, ]
  same <- nrow(old) == nrow(x) && all(old$model == x$sample, abs(old$dofv - x$dOFV) < 1e-4)
  cat("Same values as", folders[[s]], "/ dofv_original_data.csv:", same, "\n")
}
