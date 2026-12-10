# =====================================================================
# IW2 - Tomovicen : summary of a PsN bootstrap
#
# PsN command (from the runs/ folder, launched by whoever runs NONMEM): (different bootstraps combined)
#   
#
# How to use: change the run number, run the whole script.
# Output: results/uncertainty/bootstrap_runXX_*.csv/.png
# Theory: lecture 4.4 slides 30-38.
# =====================================================================

pacman::p_load(dplyr, tidyr, ggplot2)

run <- "30"   # only line to change

# The folder where the script looks for the PsN results
boot_dir <- file.path("latest", paste0("bootstrap_run", run))
# The folder where the script saves its results: the CI table and the histograms
out_dir  <- file.path("results", "bootstrap", "bootstrap_run30_combined")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. Read the PsN raw results: one row per bootstrap sample
#    Row with model = 0 is the fit on the ORIGINAL data set.
# ---------------------------------------------------------------------
raw_file <- file.choose()   # a window opens: click raw_results_run02_boot.csv
raw <- read.csv(raw_file, check.names = FALSE)
orig <- raw[raw$model == 0, ]
boot <- raw[raw$model != 0, ]

# Parameter columns: everything between 'ofv' and the first standard-error
# column (names starting with 'se'). Check the printed names once.
first <- which(names(raw) == "ofv") + 1
last  <- which(startsWith(names(raw), "se"))[1] - 1
if (is.na(last)) last <- ncol(raw)
par_cols <- names(raw)[first:last]
par_cols <- par_cols[sapply(boot[par_cols], function(x) is.numeric(x) && sd(x, na.rm = TRUE) > 0)]
cat("Parameter columns found:", paste(par_cols, collapse = ", "), "\n\n")

# ---------------------------------------------------------------------
# 2. How many runs worked? Report this number.
#    Inclusion rule (decide it BEFORE looking at the results):
#    successful minimisation OR only rounding errors.
# ---------------------------------------------------------------------
use <- boot$minimization_successful == 1 | boot$rounding_errors == 1
cat(sprintf("Bootstrap samples: %d | minimisation successful: %d | rounding errors: %d | used: %d (%.0f %%)\n\n",
            nrow(boot), sum(boot$minimization_successful == 1),
            sum(boot$rounding_errors == 1), sum(use), 100 * mean(use)))

# ---------------------------------------------------------------------
# 2b. Extra checks for run30
#     - how many samples count under a strict and a broad rule
#     - how often an IIV (e.g. on FPE) is estimated near zero
#     - do the 95% CIs change with the inclusion rule?
# ---------------------------------------------------------------------
rule_strict <- boot$minimization_successful == 1                    # successful only
rule_broad  <- rule_strict | boot$rounding_errors == 1              # + rounding errors
cat(sprintf("Successful: %d | rounding errors only: %d | near boundary: %d | other failures: %d (of %d)\n",
            sum(rule_strict), sum(boot$rounding_errors == 1 & !rule_strict),
            sum(boot$estimate_near_boundary == 1), sum(!rule_broad), nrow(boot)))

# IIV estimated near zero: below 1 % of its value on the original data
iiv_cols  <- par_cols[grepl("IIV|OMEGA", par_cols)]
near_zero <- sapply(iiv_cols, function(p) sum(boot[rule_broad, p] < 0.01 * orig[[p]]))
cat("Samples with an IIV estimated near zero (< 1 % of original):\n"); print(near_zero)

# Sensitivity of the 95% CIs to the inclusion rule
ci_rule <- function(rule) t(sapply(boot[rule, par_cols], quantile, c(0.025, 0.5, 0.975)))
ci_sens <- cbind(strict = ci_rule(rule_strict), broad = ci_rule(rule_broad))
print(signif(ci_sens, 3))
write.csv(ci_sens, file.path(out_dir, paste0("bootstrap_run", run, "_ci_sensitivity.csv")))


# ---------------------------------------------------------------------
# 3. Percentile confidence intervals (2.5th and 97.5th percentile)
# ---------------------------------------------------------------------
boot_long <- boot[use, par_cols] |>
  pivot_longer(everything(), names_to = "parameter", values_to = "value")

ci <- boot_long |>
  group_by(parameter) |>
  summarise(boot_median  = median(value),
            boot_ci_low  = quantile(value, 0.025),
            boot_ci_high = quantile(value, 0.975), .groups = "drop") |>
  mutate(original = unlist(orig[1, parameter]),
         bias_pct = 100 * (boot_median - original) / original)   # small = good

print(as.data.frame(ci), row.names = FALSE)
write.csv(ci, file.path(out_dir, paste0("bootstrap_run", run, "_ci.csv")), row.names = FALSE)

# Stability of the 95% CI limits with this number of samples.
# The 2.5th percentile of B samples is not one fixed rank: by chance it could
# just as well be the value at another rank nearby (binomial uncertainty).
# Here we look at how far each limit could move because of that.
B    <- sum(use)                                   # number of samples used
k_lo <- qbinom(c(0.025, 0.975), B, 0.025) / B      # plausible range for the 2.5th percentile
k_hi <- qbinom(c(0.025, 0.975), B, 0.975) / B      # plausible range for the 97.5th percentile

ci_stability <- boot_long |>
  group_by(parameter) |>
  summarise(ci_low  = quantile(value, 0.025),
            ci_high = quantile(value, 0.975),
            low_moves_by  = diff(quantile(value, k_lo)) / 2,   # +/- how much the lower limit can shift
            high_moves_by = diff(quantile(value, k_hi)) / 2,   # +/- how much the upper limit can shift
            .groups = "drop") |>
  mutate(mc_noise_pct = round(100 * pmax(low_moves_by, high_moves_by) / (ci_high - ci_low)))
print(as.data.frame(ci_stability), row.names = FALSE)

# ---------------------------------------------------------------------
# 4. Histograms: final estimate (orange) and 95% CI (dashed)
#    Skewed histograms = asymmetric uncertainty, which the $COV
#    method (estimate +/- 1.96 SE) cannot show.
# ---------------------------------------------------------------------
p_boot <- ggplot(boot_long, aes(x = value)) +
  geom_histogram(bins = 30, fill = "#0072B2", colour = "white") +
  geom_vline(data = ci, aes(xintercept = original), colour = "#D55E00", linewidth = 1) +
  geom_vline(data = ci, aes(xintercept = boot_ci_low),  linetype = "dashed") +
  geom_vline(data = ci, aes(xintercept = boot_ci_high), linetype = "dashed") +
  facet_wrap(~parameter, scales = "free") +
  theme_bw() +
  labs(x = "Parameter value", y = "Number of bootstrap samples",
       title = paste0("run", run, " - Bootstrap distributions (", sum(use), " samples)"),
       caption = "Orange = estimate on the original data; dashed = 2.5th and 97.5th percentiles.")

ggsave(file.path(out_dir, paste0("bootstrap_run", run, "_histograms.png")),
       p_boot, width = 12, height = 8, dpi = 150)

# ---------------------------------------------------------------------
# 5. Estimation of run time 
# ---------------------------------------------------------------------
boot <- raw[raw$model != 0, ]
sec_per_fit <- mean(boot$subprob_est_time, na.rm = TRUE)   # seconds per bootstrap fit
hours_1000  <- sec_per_fit * 1000 / 4 / 3600               # 4 = number of threads (-threads=)
round(c(sec_per_fit = sec_per_fit, hours_1000 = hours_1000), 1)
## The model of the real boostrap (1000 samples) of run30 would run for more than 157.5 hours (2267.7 seconds per fit)
