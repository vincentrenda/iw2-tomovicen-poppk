# =====================================================================
# IW2 - Tomovicen : bootstrap results of run30 for the report
#
# Reads the (combined) PsN bootstrap and run30.ext and makes:
#   1. inclusion rule check  : strict (successful only) vs broad (+ rounding errors)
#   2. parameter table       : estimate, bootstrap median + 95% CI, precision,
#                              bias, $COV CI; IIV and residual error also as CV%
#   3. CYP2D6 groups         : do the CIs of neighbouring AS groups overlap?
#   4. IIV on FPE            : how many samples have it near zero?
#   5. CI stability          : how much could the CI limits move with this
#                              number of samples (Monte Carlo noise)?
# Output: results/uncertainty/bootstrap_run30_*.csv
# Theory: lecture 4.4 (bootstrap, percentile CI, RSE).
# =====================================================================

pacman::p_load(dplyr, tidyr)

run      <- "30"
runs_dir <- "runs"                                       # folder with run30.ext
boot_path <- file.path("results", "bootstrap", "bootstrap_run30_combined",
                       "raw_results_run30_combined.csv")  # the combined bootstrap file
out_dir  <- file.path("results", "bootstrap", "bootstrap_run30_combined")   # where the results are saved
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Readable names for the report (order of the $THETA, $OMEGA, $SIGMA in run30.mod)
labels <- c("THETA2" = "V (L)", "THETA3" = "KA (1/h)", "THETA7" = "CLR (L/h)",
            "THETA4" = "CLM (L/h)", "THETA5" = "VM (L)", "THETA13" = "Scale of ETA(V) on VM",
            "THETA1" = "CLNR AS 0.5 (L/h)", "THETA14" = "CLNR AS 1 (L/h)", "THETA15" = "CLNR AS 1.5 (L/h)",
            "THETA16" = "CLNR AS 2 (L/h)", "THETA8" = "CLNR AS 3 (L/h)",
            "THETA6" = "FPE AS 0.5", "THETA9" = "FPE AS 1", "THETA10" = "FPE AS 1.5",
            "THETA11" = "FPE AS 2", "THETA12" = "FPE AS 3",
            "OMEGA(1,1)" = "IIV V (omega2)", "OMEGA(2,2)" = "IIV CLM (omega2)",
            "OMEGA(2,1)" = "Covariance V-CLM", "OMEGA(3,3)" = "IIV FPE (omega2, logit)",
            "OMEGA(4,4)" = "IIV CLR (omega2)",
            "SIGMA(1,1)" = "Residual error parent (sigma2)", "SIGMA(2,2)" = "Residual error metabolite (sigma2)")

# ---------------------------------------------------------------------
# 1. Read run30.ext: final estimates (-1000000000) and $COV standard errors (-1000000001)
# ---------------------------------------------------------------------
ext_file <- file.path(runs_dir, paste0("run", run, ".ext"))
if (!file.exists(ext_file)) stop("Not found: ", ext_file, " (working directory: ", getwd(), "). Set runs_dir to the folder with run30.ext.")
ext_lines <- readLines(ext_file)
last_tab  <- max(grep("^TABLE NO", ext_lines))
ext <- read.table(text = ext_lines[(last_tab + 1):length(ext_lines)], header = TRUE, check.names = FALSE)
est <- unlist(ext[ext$ITERATION == -1000000000, names(labels)])
se  <- unlist(ext[ext$ITERATION == -1000000001, names(labels)])

# ---------------------------------------------------------------------
# 2. Read the bootstrap and give its columns the NONMEM names
#    PsN names the columns after the comments in the .mod (e.g. "2 V/F (L): run30 final").
#    The parameter columns come between "ofv" and the first standard-error
#    column ("se..."), in the order of the .mod: THETA1-16, then the OMEGAs
#    (the BLOCK as (1,1), (2,1), (2,2)), then the SIGMAs.
# ---------------------------------------------------------------------
if (dir.exists(boot_path)) {
  boot_file <- list.files(boot_path, pattern = "\\.csv$", full.names = TRUE)   # the .csv file(s) in that folder
} else {
  boot_file <- boot_path[file.exists(boot_path)]                              # a path to the file itself
}
if (length(boot_file) != 1) {
  # Nothing found (or more than one .csv): show what is there, so boot_path can be corrected
  cat("Working directory:", getwd(), "\n")
  cat("Found:", if (length(boot_file) == 0) "nothing" else paste(boot_file, collapse = ", "), "\n")
  print(list.dirs(".", recursive = TRUE)[grepl("combined", list.dirs(".", recursive = TRUE))])
  stop("Set boot_path to the bootstrap_run30_combined folder (one .csv inside) or to the .csv file itself.")
}
cat("Reading:", boot_file, "\n")
raw <- read.csv(boot_file, check.names = FALSE)

# Names of the parameter columns, in the order PsN writes them (see run30.mod)
nonmem_order <- c(paste0("THETA", 1:16), "OMEGA(1,1)", "OMEGA(2,1)", "OMEGA(2,2)",
                  "OMEGA(3,3)", "OMEGA(4,4)", "SIGMA(1,1)", "SIGMA(2,2)", "SIGMA(3,3)")
first    <- which(names(raw) == "ofv") + 1
last     <- which(startsWith(names(raw), "se"))[1] - 1
par_cols <- names(raw)[first:last]
if (length(par_cols) != length(nonmem_order))
  stop("Expected ", length(nonmem_order), " parameter columns after 'ofv', found ", length(par_cols), ": ",
       paste(par_cols, collapse = " | "))
print(data.frame(nonmem = nonmem_order, bootstrap_column = substr(par_cols, 1, 45)), row.names = FALSE)   # check this once
names(raw)[first:last] <- nonmem_order

# Check: the fit on the original data (model = 0) against run30.ext.
# Small differences are possible when PsN re-estimated the original model;
# the table and bias below use the run30.ext estimates (the model you report).
orig_row <- unlist(raw[raw$model == 0, names(labels)])
diff_pct <- round(100 * (orig_row - est[names(labels)]) / est[names(labels)], 2)
if (any(abs(diff_pct) > 1)) {
  cat("\nNote: original fit in the bootstrap differs > 1 % from run30.ext for:\n")
  print(diff_pct[abs(diff_pct) > 1])
}
boot_all <- raw[raw$model != 0, ]
pars <- boot_all[, names(labels)]                           # THETA1, OMEGA(1,1), ...

# Derived per sample: IIV and residual error as CV%, correlation V-CLM
cv_log  <- function(omega2) 100 * sqrt(exp(omega2) - 1)  # log-normal IIV
pars <- pars |>
  mutate(`CV IIV V (%)`   = cv_log(`OMEGA(1,1)`),
         `CV IIV CLM (%)` = cv_log(`OMEGA(2,2)`),
         `CV IIV CLR (%)` = cv_log(`OMEGA(4,4)`),
         `Correlation V-CLM` = `OMEGA(2,1)` / sqrt(`OMEGA(1,1)` * `OMEGA(2,2)`),
         `CV residual parent (%)`     = 100 * sqrt(`SIGMA(1,1)`),   # proportional error
         `CV residual metabolite (%)` = 100 * sqrt(`SIGMA(2,2)`))

# Same derived values for the original fit (to compare with the bootstrap median)
est_all <- c(est,
             "CV IIV V (%)"   = cv_log(est[["OMEGA(1,1)"]]),
             "CV IIV CLM (%)" = cv_log(est[["OMEGA(2,2)"]]),
             "CV IIV CLR (%)" = cv_log(est[["OMEGA(4,4)"]]),
             "Correlation V-CLM" = est[["OMEGA(2,1)"]] / sqrt(est[["OMEGA(1,1)"]] * est[["OMEGA(2,2)"]]),
             "CV residual parent (%)"     = 100 * sqrt(est[["SIGMA(1,1)"]]),
             "CV residual metabolite (%)" = 100 * sqrt(est[["SIGMA(2,2)"]]))
labels_all <- c(labels, setNames(names(est_all)[-(1:length(est))], names(est_all)[-(1:length(est))]))

# ---------------------------------------------------------------------
# 3. Inclusion rule: strict = successful only, broad = + rounding errors
#    Difference between the CI limits, as % of the CI width. Small = the
#    rule does not matter.
# ---------------------------------------------------------------------
strict <- boot_all$minimization_successful == 1
broad  <- strict | boot_all$rounding_errors == 1
cat(sprintf("Samples: %d | successful: %d | rounding errors only: %d | used (broad rule): %d\n\n",
            nrow(boot_all), sum(strict), sum(broad & !strict), sum(broad)))

ci_of <- function(x) quantile(x, c(0.025, 0.5, 0.975))
rule_check <- sapply(names(pars), function(p) {
  s <- ci_of(pars[strict, p]); b <- ci_of(pars[broad, p])
  as.numeric(100 * max(abs(s - b)) / (b[3] - b[1]))
})
cat(sprintf("Inclusion rule: largest difference = %.1f %% of the CI width (%s)\n\n",
            max(rule_check), labels_all[names(which.max(rule_check))]))

pars <- pars[broad, ]                                      # from here on: broad rule

# ---------------------------------------------------------------------
# 4. Parameter table
#    half_width_pct = half the CI width as % of the median (precision)
#    bias_pct       = (bootstrap median - estimate) / estimate
#    cov_ci         = estimate +/- 1.96 x SE from $COV (THETAs and variances only)
# ---------------------------------------------------------------------
tab <- pars |>
  pivot_longer(everything(), names_to = "nonmem", values_to = "value") |>
  group_by(nonmem) |>
  summarise(boot_median = median(value),
            boot_low    = quantile(value, 0.025),
            boot_high   = quantile(value, 0.975), .groups = "drop") |>
  mutate(parameter      = labels_all[nonmem],
         estimate       = est_all[nonmem],
         half_width_pct = 100 * (boot_high - boot_low) / 2 / boot_median,
         bias_pct       = 100 * (boot_median - estimate) / estimate,
         cov_low        = estimate - 1.96 * se[nonmem],
         cov_high       = estimate + 1.96 * se[nonmem]) |>
  mutate(nonmem = factor(nonmem, levels = names(labels_all))) |>
  arrange(nonmem) |>
  select(parameter, nonmem, estimate, boot_median, boot_low, boot_high,
         half_width_pct, bias_pct, cov_low, cov_high)

print(as.data.frame(tab |> mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
write.csv(tab, file.path(out_dir, paste0("bootstrap_run", run, "_report_table.csv")), row.names = FALSE)

# ---------------------------------------------------------------------
# 5. CYP2D6 groups: do the 95% CIs of neighbouring activity scores overlap?
#    No overlap = the two groups are clearly different.
# ---------------------------------------------------------------------
overlap_check <- function(group_pars) {
  t <- tab |> filter(nonmem %in% group_pars) |> mutate(nonmem = factor(nonmem, levels = group_pars)) |> arrange(nonmem)
  data.frame(pair    = paste(head(t$parameter, -1), "vs", tail(t$parameter, -1)),
             overlap = head(t$boot_high, -1) >= tail(t$boot_low, -1) &
                       tail(t$boot_high, -1) >= head(t$boot_low, -1))
}
overlap <- rbind(overlap_check(c("THETA1", "THETA14", "THETA15", "THETA16", "THETA8")),   # CLNR
                 overlap_check(c("THETA6", "THETA9", "THETA10", "THETA11", "THETA12")))  # FPE
print(overlap, row.names = FALSE)
write.csv(overlap, file.path(out_dir, paste0("bootstrap_run", run, "_cyp_overlap.csv")), row.names = FALSE)

# ---------------------------------------------------------------------
# 6. IIV on FPE near zero: below 1 % of the original estimate
# ---------------------------------------------------------------------
n_zero <- sum(pars$`OMEGA(3,3)` < 0.01 * est[["OMEGA(3,3)"]])
cat(sprintf("\nIIV on FPE near zero in %d of %d samples (%.0f %%)\n",
            n_zero, nrow(pars), 100 * n_zero / nrow(pars)))

# ---------------------------------------------------------------------
# 7. Stability of the CI limits with this number of samples
#    The 2.5th percentile of B samples could just as well have been the
#    value at a nearby rank (binomial uncertainty of the rank). This shows
#    how far each limit could move, as % of the CI width.
# ---------------------------------------------------------------------
B    <- nrow(pars)
k_lo <- qbinom(c(0.025, 0.975), B, 0.025) / B
k_hi <- qbinom(c(0.025, 0.975), B, 0.975) / B
stability <- sapply(names(pars), function(p) {
  x <- pars[[p]]
  moves <- max(diff(quantile(x, k_lo)), diff(quantile(x, k_hi))) / 2
  as.numeric(100 * moves / diff(quantile(x, c(0.025, 0.975))))
})
cat(sprintf("CI limits could move by at most %.0f %% of the CI width (%s); median over parameters %.0f %%\n",
            max(stability), labels_all[names(which.max(stability))], median(stability)))
write.csv(data.frame(parameter = labels_all[names(stability)], mc_noise_pct = round(stability, 1)),
          file.path(out_dir, paste0("bootstrap_run", run, "_ci_stability.csv")), row.names = FALSE)


# Compare the bootstrap 95% CI with the $COV 95% CI (estimate +/- 1.96 x SE)
tab <- read.csv(file.path("results", "bootstrap", "bootstrap_run30_combined",
                          "bootstrap_run30_report_table.csv"))

cmp <- tab |>
  filter(!is.na(cov_low)) |>                                         # only parameters with a $COV SE
  mutate(width_ratio = (boot_high - boot_low) / (cov_high - cov_low),  # > 1 = bootstrap CI wider
         asymmetry   = (boot_high - estimate) / (estimate - boot_low), # 1 = symmetric around the estimate
         remark = paste0(ifelse(cov_low < 0, "$COV CI below 0; ", ""),                  # impossible for a CL or a variance
                         ifelse(width_ratio > 1.25, "bootstrap wider; ",
                                ifelse(width_ratio < 0.8, "bootstrap narrower; ", "")),
                         ifelse(asymmetry > 1.5 | asymmetry < 1 / 1.5, "asymmetric; ", ""))) |>
  select(parameter, estimate, cov_low, cov_high, boot_low, boot_high, width_ratio, asymmetry, remark)

print(cmp |> mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)
write.csv(cmp, file.path("results", "bootstrap", "bootstrap_run30_combined",
                         "bootstrap_run30_vs_cov.csv"), row.names = FALSE)
