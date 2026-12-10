# =====================================================================
# IW2 - Tomovicen : dOFV plot of the combined bootstrap (run30)
#
# What dOFV is: PsN (option -dofv) puts the parameter estimates of every
# bootstrap sample back into the ORIGINAL data set and computes the OFV.
# dOFV = that OFV - the OFV of the final model. If the bootstrap uncertainty
# is realistic, the dOFV values follow a chi-square distribution with
# df = number of estimated parameters.
#   - bootstrap curve close to the chi-square: realistic uncertainty
#   - clearly below (to the left): CIs probably too narrow
#   - clearly above (to the right): CIs wider than needed
#
# The dOFV results are NOT in raw_results_run30_combined.csv: PsN writes
# them in a separate file in each bootstrap folder (a .csv with "dofv" in
# its name). This script reads them from both folders and combines them.
# Output: dOFV plot + summary in out_dir.
# =====================================================================

pacman::p_load(dplyr, ggplot2)

# The -dir= folders of the two bootstraps (the same ones as in combine_bootstraps.R)
boot_dirs <- c(file.path("results", "bootstrap", "run30_b1_200"),
               file.path("results", "bootstrap", "run30_b2_300"))
# The combined file: used for the original OFV and the number of estimated parameters
combined_file <- file.path("results", "bootstrap", "bootstrap_run30_combined",
                           "raw_results_run30_combined.csv")
out_dir <- file.path("results", "bootstrap", "bootstrap_run30_combined")

# ---------------------------------------------------------------------
# 1. Original OFV and degrees of freedom (from the combined file)
#    df = number of estimated parameters = parameter columns that vary
#    between samples (a FIXed parameter, such as the urine SIGMA, does not).
# ---------------------------------------------------------------------
if (!file.exists(combined_file)) stop("Not found: ", combined_file, " (working directory: ", getwd(), ")")
comb     <- read.csv(combined_file, check.names = FALSE)
ofv_orig <- comb$ofv[comb$model == 0]
first    <- which(names(comb) == "ofv") + 1
last     <- which(startsWith(names(comb), "se"))[1] - 1
df       <- sum(sapply(comb[comb$model != 0, first:last], function(x) sd(x, na.rm = TRUE) > 0))
cat("Original OFV:", round(ofv_orig, 2), "| estimated parameters (df):", df, "\n")

# ---------------------------------------------------------------------
# 2. Read the dOFV file of each bootstrap
# ---------------------------------------------------------------------
read_dofv <- function(d) {
  f <- list.files(d, pattern = "dofv.*\\.csv$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  if (length(f) == 0) {
    cat("Files in", d, ":\n"); print(list.files(d, recursive = TRUE))
    stop("No .csv with 'dofv' in its name in ", d, ". Was the bootstrap run with -dofv? Send me the file list above.")
  }
  f <- f[which.min(nchar(f))]                               # main file, not one from a subfolder
  x <- read.csv(f, check.names = FALSE)
  cat("Reading:", f, "| columns:", paste(head(names(x), 8), collapse = ", "), "...\n")
  # Either PsN already gives dOFV, or it gives the OFV on the original data (then subtract the original OFV)
  dcol <- grep("^d(elta)?ofv$", names(x), ignore.case = TRUE, value = TRUE)
  if (length(dcol) > 0) {
    v <- x[[dcol[1]]]
  } else if ("ofv" %in% names(x)) {
    v <- x$ofv[if ("model" %in% names(x)) x$model != 0 else TRUE] - ofv_orig
  } else stop("No 'deltaofv' or 'ofv' column in ", f)
  data.frame(bootstrap_set = basename(d), dofv = v)
}
dofv <- bind_rows(lapply(boot_dirs, read_dofv)) |> filter(!is.na(dofv))

# ---------------------------------------------------------------------
# 3. Compare with the chi-square distribution
#    Mean dOFV ~ df and 95th percentile ~ qchisq(0.95, df) if realistic
# ---------------------------------------------------------------------
summ <- data.frame(samples = nrow(dofv),
                   df = df,
                   mean_dofv = mean(dofv$dofv),               # expected: about df
                   p95_dofv = quantile(dofv$dofv, 0.95),      # expected: about qchisq(0.95, df)
                   p95_chisq = qchisq(0.95, df),
                   pct_above_p95_chisq = 100 * mean(dofv$dofv > qchisq(0.95, df)))   # expected: about 5 %
print(signif(summ, 3), row.names = FALSE)
write.csv(summ, file.path(out_dir, "bootstrap_run30_dofv_summary.csv"), row.names = FALSE)

# Plot: dOFV quantiles vs chi-square quantiles over the same probabilities
p   <- seq(0.01, 0.99, by = 0.01)
qq  <- data.frame(prob = rep(p, 2),
                  value = c(quantile(dofv$dofv, p), qchisq(p, df)),
                  curve = rep(c("Bootstrap dOFV", paste0("Chi-square, df = ", df)), each = length(p)))
p_dofv <- ggplot(qq, aes(x = prob, y = value, colour = curve)) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = c("#0072B2", "#D55E00"), name = NULL) +
  theme_bw(base_size = 12) + theme(legend.position = "bottom") +
  labs(x = "Quantile", y = "dOFV",
       title = paste0("run30 - dOFV of the combined bootstrap (", nrow(dofv), " samples)"),
       caption = "Bootstrap curve below the chi-square = CIs probably too narrow; above = wider than needed.")
ggsave(file.path(out_dir, "bootstrap_run30_dofv.png"), p_dofv, width = 8, height = 6, dpi = 150)
cat("Saved in", out_dir, "\n")
