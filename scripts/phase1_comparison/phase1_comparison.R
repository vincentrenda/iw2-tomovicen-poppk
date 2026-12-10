# =====================================================================
# IW2 - Tomovicen : Phase 1 (IW1) vs Phase 2 (IW2, run30)
#
# IW1 (500 mg IV + 500 mg oral crossover, 12 participants) gave absolute
# CL, V and F; IW2 (1 mg once daily) is parameterised differently:
#   - clearance split in CLNR (CYP2D6, one THETA per activity score) + CLR
#   - first-pass effect FPE (one THETA per activity score) instead of F
# So the run30 parameters are translated into the IW1 quantities:
#   CL   = CLNR(AS) + CLR          total clearance of the parent
#   F    = 1 - FPE(AS)             fraction reaching the blood as parent
#                                  (assumes complete absorption)
#   CL/F, t1/2 = ln(2) * V / CL
# Both datasets code CYP2D6 the same way (CYP_2D6 1-5 = AS 0.5, 1, 1.5, 2, 3).
#
# Steps:
#   1. IW1 per participant (non-compartmental analysis of the IW1 data):
#      CL = dose / AUC(IV), F = AUC(oral) / AUC(IV), t1/2 = ln(2) / lambda_z
#   2. IW2 per activity score, and for the IW1 genotype mix, with a
#      bootstrap 95% CI (the formulas applied to every bootstrap sample)
#   3. Tables and a plot: IW2 per activity score vs the IW1 participants
# Output: results/phase1_phase2_comparison/phase1_*.csv + phase1_vs_phase2_run30.png
# =====================================================================

pacman::p_load(dplyr, tidyr, ggplot2, readxl)

run       <- "30"
runs_dir  <- "runs"                                                   # folder with run30.ext
boot_file <- file.path("results", "bootstrap", "bootstrap_run30_combined",
                       "raw_results_run30_combined.csv")              # combined bootstrap
iw1_file  <- file.path("reference", "IW1", "datIW1PMX001_CLEAN.xlsx") # IW1 dataset
iw1_dose  <- 500                                                      # mg, IV and oral
out_dir   <- file.path("results", "phase1_phase2_comparison")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

as_labels <- c("1" = "AS 0.5", "2" = "AS 1", "3" = "AS 1.5", "4" = "AS 2", "5" = "AS 3")
gmean     <- function(x, w = rep(1, length(x))) exp(sum(w * log(x)) / sum(w))  # (weighted) geometric mean

for (f in c(file.path(runs_dir, paste0("run", run, ".ext")), boot_file, iw1_file))
  if (!file.exists(f)) stop("Not found: ", f, " (working directory: ", getwd(), ")")

# ---------------------------------------------------------------------
# 1. IW1: non-compartmental analysis per participant
#    AUC: linear trapezoid when the concentration rises, log trapezoid when
#    it falls; extrapolated to infinity with lambda_z (log-linear slope of
#    the last 4 samples): AUCinf = AUClast + Clast / lambda_z
# ---------------------------------------------------------------------
nca <- function(time, conc) {
  o <- order(time); t <- time[o]; c <- conc[o]
  auc <- 0
  for (i in seq_len(length(t) - 1)) {
    if (c[i + 1] < c[i] && c[i + 1] > 0) {
      auc <- auc + (c[i] - c[i + 1]) * (t[i + 1] - t[i]) / log(c[i] / c[i + 1])   # log-down
    } else {
      auc <- auc + (c[i] + c[i + 1]) / 2 * (t[i + 1] - t[i])                      # linear-up
    }
  }
  pos <- which(c > 0)
  last4 <- tail(pos, 4)
  lambda_z <- -unname(coef(lm(log(c[last4]) ~ t[last4]))[2])
  c(auc_inf = auc + c[tail(pos, 1)] / lambda_z, lambda_z = lambda_z)
}

iw1_raw <- read_excel(iw1_file)
iw1_ind <- iw1_raw |>
  filter(EVID == 0) |>
  group_by(ID, CYP_2D6, Administration) |>
  summarise(auc_inf  = nca(TIME, CONC)[["auc_inf"]],
            lambda_z = nca(TIME, CONC)[["lambda_z"]], .groups = "drop") |>
  pivot_wider(names_from = Administration, values_from = c(auc_inf, lambda_z)) |>
  mutate(AS           = as_labels[as.character(CYP_2D6)],
         `CL (L/h)`   = iw1_dose / auc_inf_IV,
         F            = auc_inf_Oral / auc_inf_IV,
         `CL/F (L/h)` = iw1_dose / auc_inf_Oral,
         `t1/2 (h)`   = log(2) / lambda_z_IV)

cat("IW1 check, geometric means (IW1 report: CL 0.941, F 0.679, CL/F 1.39, t1/2 6.41):\n")
print(iw1_ind |> summarise(across(c(`CL (L/h)`, F, `CL/F (L/h)`, `t1/2 (h)`), gmean)) |> round(3))

iw1_by_as <- iw1_ind |>
  group_by(AS) |>
  summarise(n = n(), across(c(`CL (L/h)`, F, `CL/F (L/h)`, `t1/2 (h)`), gmean), .groups = "drop")
print(iw1_by_as, n = Inf)

# Weights for the IW1 genotype mix: number of IW1 participants per activity score
w_iw1 <- sapply(as_labels, function(a) sum(iw1_ind$AS == a))
cat("IW1 participants per activity score:", paste(as_labels, w_iw1, sep = ": ", collapse = ", "), "\n\n")

# ---------------------------------------------------------------------
# 2. IW2: translate a set of THETAs (THETA1..THETA16) into the IW1 quantities
# ---------------------------------------------------------------------
theta_clnr <- c(1, 14, 15, 16, 8)    # CLNR for AS 0.5, 1, 1.5, 2, 3 (run30.mod)
theta_fpe  <- c(6, 9, 10, 11, 12)    # FPE  for AS 0.5, 1, 1.5, 2, 3
theta_v <- 2; theta_clr <- 7

derive <- function(th) {
  cl <- th[theta_clnr] + th[theta_clr]
  f  <- 1 - th[theta_fpe]
  d  <- data.frame(group = unname(as_labels), `CL (L/h)` = cl, F = f, `CL/F (L/h)` = cl / f,
                   `t1/2 (h)` = log(2) * th[theta_v] / cl, `V (L)` = th[theta_v], check.names = FALSE)
  mix <- d |> summarise(across(-group, ~ gmean(.x, w_iw1))) |> mutate(group = "IW1 genotype mix")
  bind_rows(d, mix)
}

# Final estimates (run30.ext, last table)
ext_lines <- readLines(file.path(runs_dir, paste0("run", run, ".ext")))
last_tab  <- max(grep("^TABLE NO", ext_lines))
ext <- read.table(text = ext_lines[(last_tab + 1):length(ext_lines)], header = TRUE, check.names = FALSE)
theta_final <- unlist(ext[ext$ITERATION == -1000000000, paste0("THETA", 1:16)])

# Bootstrap: THETA1..16 are the first 16 columns after "ofv"; same inclusion rule as before
raw  <- read.csv(boot_file, check.names = FALSE)
cols <- names(raw)[which(names(raw) == "ofv") + 1:16]
boot <- raw |> filter(model != 0, minimization_successful == 1 | rounding_errors == 1)

boot_derived <- bind_rows(lapply(seq_len(nrow(boot)), function(i) derive(unlist(boot[i, cols]))))

iw2 <- derive(theta_final) |>
  pivot_longer(-group, names_to = "quantity", values_to = "iw2") |>
  left_join(boot_derived |>
              pivot_longer(-group, names_to = "quantity", values_to = "value") |>
              group_by(group, quantity) |>
              summarise(iw2_low = quantile(value, 0.025), iw2_high = quantile(value, 0.975), .groups = "drop"),
            by = c("group", "quantity"))

# ---------------------------------------------------------------------
# 3. Tables
#    a) IW1 (reported geometric means + 95% CI of the geometric mean)
#       vs IW2 for the IW1 genotype mix
#    b) per activity score: IW1 participants vs IW2
# ---------------------------------------------------------------------
iw1_overall <- data.frame(quantity = c("CL (L/h)", "F", "CL/F (L/h)", "t1/2 (h)", "V (L)"),
                          iw1      = c(0.941, 0.679, 1.39, 6.41, 8.72),   # IW1 report, Table 1 (V = Vss)
                          geo_cv   = c(19, 22, 24, 15, 5)) |>             # geometric CV (%)
  mutate(half     = qt(0.975, 11) * sqrt(log(1 + (geo_cv / 100)^2)) / sqrt(12),
         iw1_low  = iw1 * exp(-half),
         iw1_high = iw1 * exp(half)) |>
  select(-geo_cv, -half)

tab_overall <- iw1_overall |> left_join(iw2 |> filter(group == "IW1 genotype mix") |> select(-group), by = "quantity")
tab_by_as   <- iw2 |> filter(group != "IW1 genotype mix", quantity != "V (L)") |>
  left_join(iw1_by_as |> pivot_longer(-c(AS, n), names_to = "quantity", values_to = "iw1"),
            by = c("group" = "AS", "quantity"))

print(as.data.frame(tab_overall |> mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
print(as.data.frame(tab_by_as   |> mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
write.csv(tab_overall, file.path(out_dir, "phase1_vs_phase2_overall.csv"), row.names = FALSE)
write.csv(tab_by_as,   file.path(out_dir, "phase1_vs_phase2_by_AS.csv"),   row.names = FALSE)

# ---------------------------------------------------------------------
# 4. Plot: IW2 per activity score (blue, bootstrap 95% CI) and the
#    individual IW1 participants (orange), per quantity
# ---------------------------------------------------------------------
iw1_points <- iw1_ind |> select(AS, `CL (L/h)`, F, `CL/F (L/h)`, `t1/2 (h)`) |>
  pivot_longer(-AS, names_to = "quantity", values_to = "value")

p <- ggplot(tab_by_as, aes(x = group)) +
  geom_errorbar(aes(ymin = iw2_low, ymax = iw2_high), width = 0.2, colour = "#0072B2") +
  geom_point(aes(y = iw2, colour = "IW2 (1 mg), typical value + 95% CI"), size = 3) +
  geom_jitter(data = iw1_points, aes(x = AS, y = value, colour = "IW1 (500 mg), individual participants"),
              width = 0.12, height = 0, size = 2) +
  scale_colour_manual(values = c("IW2 (1 mg), typical value + 95% CI" = "#0072B2",
                                 "IW1 (500 mg), individual participants" = "#D55E00"), name = NULL) +
  scale_y_log10() +
  facet_wrap(~quantity, scales = "free_y") +
  theme_bw(base_size = 12) + theme(legend.position = "bottom") +
  labs(x = "CYP2D6 activity score", y = "Value (log scale)",
       title = paste0("Phase 1 (IW1) vs Phase 2 (IW2, run", run, ") per CYP2D6 activity score"))
ggsave(file.path(out_dir, paste0("phase1_vs_phase2_run", run, ".png")), p, width = 11, height = 8, dpi = 150)
cat("Saved in", out_dir, "\n")

