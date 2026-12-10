# =====================================================================
# IW2 - Tomovicen : combine several PsN bootstraps of the same model
#
# Why: one long bootstrap can be split into smaller ones that run in
# parallel or on different days (e.g. 2 x 250 samples = 500). Each one
# MUST use a different -seed: the seed decides which patients are drawn,
# so the same seed gives exactly the same samples twice.
#
# Example PsN commands (from the results/bootstrap folder):
#   bootstrap run30.mod -samples=200 -stratify_on=CYP -threads=11 -seed=20261208 -dir=run30_b1_200 -dofv
#   bootstrap run30.mod -samples=300 -stratify_on=CYP -threads=4 -seed=20261209 -dir=run30_b2_300 -dofv
# Everything except -seed and -dir must be identical (model, data,
# -stratify_on, ...), otherwise the samples cannot be pooled.
#
# Output: one PsN-style raw_results file with all samples, in
#   runs/bootstrap_run30_combined/. Read it with bootstrap_summary.R
#   by setting boot_dir <- file.path("runs", "bootstrap_run30_combined").
# =====================================================================

pacman::p_load(dplyr)

run <- "30"

# The -dir= folders of the bootstraps to combine (one per seed)
# To add more than two bootstraps, the only thing you need to do is add below
# ,file.path("","")
boot_dirs <- c(file.path("results", "bootstrap", "run30_b1_200"),
               file.path("results", "bootstrap", "run30_b2_300"))

out_dir <- file.path("results", "bootstrap", paste0("bootstrap_run", run, "_combined"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------
# 1. Read the raw_results file of each bootstrap
#    One row per sample; the row with model = 0 is the fit on the
#    original data set (the same in every bootstrap).
# ---------------------------------------------------------------------
read_raw <- function(d) {
  f <- list.files(d, pattern = "^raw_results.*\\.csv$", full.names = TRUE, recursive = TRUE)
  if (length(f) == 0) stop("No raw_results_*.csv found in ", d)
  f <- f[which.min(nchar(f))]                  # main file, not one from a subfolder
  cat("Reading:", f, "\n")
  read.csv(f, check.names = FALSE)             # keep names such as OMEGA(1,1)
}
raw_list <- lapply(boot_dirs, read_raw)
names(raw_list) <- basename(boot_dirs)

# ---------------------------------------------------------------------
# 2. Checks before combining
# The checks themselves produce no output when everything is fine. 
# The script only prints something when a check fails, and then it stops 
# with a red error message in the R console. So if you see no error, 
# all three checks passed.
# ---------------------------------------------------------------------
# a) Same columns = same model structure (same THETAs, OMEGAs, SIGMAs)
same_cols <- sapply(raw_list, function(r) identical(names(r), names(raw_list[[1]])))
if (!all(same_cols)) stop("Different columns in: ", paste(names(raw_list)[!same_cols], collapse = ", "),
                          ". These bootstraps are not of the same model.")

# b) Same original fit = same model file and data set
orig_ofv <- sapply(raw_list, function(r) r$ofv[r$model == 0])
if (max(orig_ofv) - min(orig_ofv) > 0.01) {
  print(orig_ofv)
  stop("The original OFV differs between bootstraps: not the same model or data set.")
}

# c) Different seeds: with the same seed the samples (and their OFVs) are identical
boot_ofv <- lapply(raw_list, function(r) r$ofv[r$model != 0])
for (i in seq_along(boot_ofv)) for (j in seq_along(boot_ofv)) {
  n <- min(length(boot_ofv[[i]]), length(boot_ofv[[j]]))
  if (i < j && isTRUE(all.equal(boot_ofv[[i]][1:n], boot_ofv[[j]][1:n])))
    stop(names(raw_list)[i], " and ", names(raw_list)[j],
         " contain the same samples: they were run with the same seed.")
}

# ---------------------------------------------------------------------
# 3. Combine
#    - original row (model = 0) only once
#    - bootstrap samples renumbered 1, 2, 3, ... so every sample has its
#      own number; the source folder and the old number are kept in front
#      (before 'ofv', so bootstrap_summary.R does not take them for parameters)
# ---------------------------------------------------------------------
orig <- raw_list[[1]] |> filter(model == 0)

boot <- bind_rows(lapply(names(raw_list), function(s) {
  raw_list[[s]] |>
    filter(model != 0) |>
    mutate(bootstrap_set = s, model_in_set = model)
}))
boot$model <- seq_len(nrow(boot))

combined <- bind_rows(orig, boot) |>
  relocate(bootstrap_set, model_in_set)        # put the two extra columns first

# ---------------------------------------------------------------------
# 4. How many samples, and how many worked, per bootstrap and in total
#    Same inclusion rule as bootstrap_summary.R:
#    successful minimisation OR only rounding errors.
# ---------------------------------------------------------------------
success <- boot |>
  mutate(used = minimization_successful == 1 | rounding_errors == 1) |>
  group_by(bootstrap_set) |>
  summarise(samples = n(),
            successful = sum(minimization_successful == 1),
            rounding_errors = sum(rounding_errors == 1),
            used = sum(used), .groups = "drop") |>
  mutate(used_pct = round(100 * used / samples))

total <- success |>
  summarise(bootstrap_set = "TOTAL", samples = sum(samples), successful = sum(successful),
            rounding_errors = sum(rounding_errors), used = sum(used)) |>
  mutate(used_pct = round(100 * used / samples))

print(as.data.frame(bind_rows(success, total)), row.names = FALSE)

# ---------------------------------------------------------------------
# 5. Save
# ---------------------------------------------------------------------
out_file <- file.path(out_dir, paste0("raw_results_run", run, "_combined.csv"))
write.csv(combined, out_file, row.names = FALSE, na = "")
cat("\nCombined file: ", out_file, "\n",
    "Next: in bootstrap_summary.R set boot_dir <- file.path(\"runs\", \"bootstrap_run",
    run, "_combined\")\n", sep = "")
