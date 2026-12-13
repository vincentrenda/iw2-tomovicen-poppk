# =====================================================================
# IW2 - Tomovicen : Phase 1 (IW1) vs Phase 2 (IW2, run30), overall comparison
#
# Why there is no comparison per activity score:
#   Both datasets have a column CYP_2D6, but only the IW2 instructions define
#   it (1-5 = activity score 0.5, 1, 1.5, 2, 3). The IW1 variable definitions
#   call it "CYP2D6 genetic subtype" without a coding, IW1 uses the codes
#   1, 2, 3 and 5, and in our IW1 work they were read as star alleles. The IW1
#   participants can therefore not be placed on the IW2 activity-score scale.
#   The studies are compared on their overall parameters, and the CYP2D6
#   effect is described within each study separately.
#
# Starallels are based on haplotype
# Axtivity scores are based on diplotype
#
# run30 parameters translated into the IW1 quantities, per activity score:
#   CL   = CLNR(AS) + CLR       total clearance of the parent
#   F    = 1 - FPE(AS)          fraction reaching the blood as parent
#                               (assumes complete absorption)
#   CL/F, t1/2 = ln(2) * V / CL, V = V (no covariate on V)
# Phase 2 is summarised in two ways:
#   - per activity score (typical values): the range across the scores
#   - the Phase 2 study population: geometric mean of the typical values,
#     weighted by the number of IW2 patients per score (report Table 1)
# Uncertainty:
#   - Phase 1: 95% CI of the geometric mean (t distribution, n = 12)
#   - Phase 2: bootstrap 95% CI (the formulas applied to every bootstrap sample)
#
# Output (results/phase1_phase2_comparison/):
#   phase1_vs_phase2_overall.csv  Phase 1 vs Phase 2, overall
#   cyp2d6_effect_by_study.csv    CYP2D6 groups within each study
#   phase1_vs_phase2_run30.png    figure
# The old per-activity-score table (phase1_vs_phase2_by_AS.csv) is deleted.
# =====================================================================

pacman::p_load(dplyr, tidyr, ggplot2, readxl)

run       <- "30"
runs_dir  <- "runs"                                                   # folder with run30.ext
boot_file <- file.path("results", "bootstrap", "bootstrap_run30_combined",
                       "raw_results_run30_combined.csv")              # combined bootstrap
iw1_file  <- file.path("reference", "IW1", "datIW1PMX001_CLEAN.xlsx") # IW1 dataset
out_dir   <- file.path("results", "phase1_phase2_comparison")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

as_labels <- c("AS 0.5", "AS 1", "AS 1.5", "AS 2", "AS 3")
n_iw2     <- c(16, 11, 21, 20, 12)     # IW2 patients per activity score (report Table 1)
quantities <- c("CL (L/h)", "F", "CL/F (L/h)", "t1/2 (h)", "V (L)")

gmean <- function(x, w = rep(1, length(x))) exp(sum(w * log(x)) / sum(w))  # (weighted) geometric mean
gm_ci <- function(x) {                                                     # 95% CI of the geometric mean
  half <- qt(0.975, length(x) - 1) * sd(log(x)) / sqrt(length(x))
  exp(mean(log(x)) + c(-half, half))
}

for (f in c(file.path(runs_dir, paste0("run", run, ".ext")), boot_file, iw1_file))
  if (!file.exists(f)) stop("Not found: ", f, " (working directory: ", getwd(), ")")

# ---------------------------------------------------------------------
# 1. Phase 1: non-compartmental analysis per participant
#    AUC and AUMC: linear trapezoid when the concentration rises, log
#    trapezoid when it falls; extrapolated to infinity with lambda_z
#    (log-linear slope of the last 4 samples).
#    CL = dose / AUC(IV), F = AUC(oral) / AUC(IV), t1/2 = ln(2) / lambda_z(IV),
#    Vss = CL * (AUMC / AUC - infusion time / 2)   (IV infusion)
# ---------------------------------------------------------------------
nca <- function(time, conc) {
  o <- order(time); t <- time[o]; c <- conc[o]
  auc <- 0; aumc <- 0
  for (i in seq_len(length(t) - 1)) {
    dt <- t[i + 1] - t[i]
    if (c[i + 1] < c[i] && c[i + 1] > 0) {                     # log-down
      k    <- log(c[i] / c[i + 1]) / dt
      auc  <- auc  + (c[i] - c[i + 1]) / k
      aumc <- aumc + (t[i] * c[i] - t[i + 1] * c[i + 1]) / k + (c[i] - c[i + 1]) / k^2
    } else {                                                   # linear-up
      auc  <- auc  + (c[i] + c[i + 1]) / 2 * dt
      aumc <- aumc + (t[i] * c[i] + t[i + 1] * c[i + 1]) / 2 * dt
    }
  }
  pos      <- which(c > 0)
  last4    <- tail(pos, 4)
  lambda_z <- -unname(coef(lm(log(c[last4]) ~ t[last4]))[2])
  t_last   <- t[tail(pos, 1)]; c_last <- c[tail(pos, 1)]
  c(auc_inf  = auc  + c_last / lambda_z,
    aumc_inf = aumc + c_last * t_last / lambda_z + c_last / lambda_z^2,
    lambda_z = lambda_z)
}

iw1_raw  <- read_excel(iw1_file)
iw1_dose <- iw1_raw |> filter(AMT > 0) |>
  group_by(ID, Administration) |>
  summarise(dose = first(AMT), t_inf = ifelse(first(RATE) > 0, first(AMT) / first(RATE), 0),
            .groups = "drop")

iw1_ind <- iw1_raw |>
  filter(EVID == 0) |>
  group_by(ID, CYP_2D6, Administration) |>
  summarise(auc_inf  = nca(TIME, CONC)[["auc_inf"]],
            aumc_inf = nca(TIME, CONC)[["aumc_inf"]],
            lambda_z = nca(TIME, CONC)[["lambda_z"]], .groups = "drop") |>
  left_join(iw1_dose, by = c("ID", "Administration")) |>
  pivot_wider(names_from = Administration, values_from = c(auc_inf, aumc_inf, lambda_z, dose, t_inf)) |>
  mutate(`CL (L/h)`   = dose_IV / auc_inf_IV,
         F            = (auc_inf_Oral / dose_Oral) / (auc_inf_IV / dose_IV),
         `CL/F (L/h)` = dose_Oral / auc_inf_Oral,
         `t1/2 (h)`   = log(2) / lambda_z_IV,
         `V (L)`      = `CL (L/h)` * (aumc_inf_IV / auc_inf_IV - t_inf_IV / 2))

cat("Phase 1 check, geometric means (IW1 report: CL 0.941, F 0.679, CL/F 1.39, t1/2 6.41, Vss 8.72):\n")
print(iw1_ind |> summarise(across(all_of(quantities), gmean)) |> round(3))

phase1 <- iw1_ind |>
  select(ID, all_of(quantities)) |>
  pivot_longer(-ID, names_to = "quantity", values_to = "value") |>
  group_by(quantity) |>
  summarise(phase1 = gmean(value), phase1_low = gm_ci(value)[1], phase1_high = gm_ci(value)[2],
            .groups = "drop")

# ---------------------------------------------------------------------
# 2. Phase 2: translate a set of THETAs (THETA1..THETA16) into the IW1
#    quantities, per activity score and for the study population
# ---------------------------------------------------------------------
theta_clnr <- c(1, 14, 15, 16, 8)    # CLNR for AS 0.5, 1, 1.5, 2, 3 (run30.mod)
theta_fpe  <- c(6, 9, 10, 11, 12)    # FPE  for AS 0.5, 1, 1.5, 2, 3
theta_v <- 2; theta_clr <- 7

derive <- function(th) {
  cl <- th[theta_clnr] + th[theta_clr]
  f  <- 1 - th[theta_fpe]
  d  <- data.frame(group = as_labels, `CL (L/h)` = cl, F = f, `CL/F (L/h)` = cl / f,
                   `t1/2 (h)` = log(2) * th[theta_v] / cl, `V (L)` = th[theta_v], check.names = FALSE)
  pop <- d |> summarise(across(-group, ~ gmean(.x, n_iw2))) |> mutate(group = "Population")
  bind_rows(d, pop) |> pivot_longer(-group, names_to = "quantity", values_to = "value")
}

# Final estimates (run30.ext, last table)
ext_lines <- readLines(file.path(runs_dir, paste0("run", run, ".ext")))
last_tab  <- max(grep("^TABLE NO", ext_lines))
ext <- read.table(text = ext_lines[(last_tab + 1):length(ext_lines)], header = TRUE, check.names = FALSE)
theta_final <- unlist(ext[ext$ITERATION == -1000000000, paste0("THETA", 1:16)])

# Bootstrap: THETA1..16 are the first 16 columns after "ofv"; all successful
# runs and runs with rounding errors only (= all 500 samples)
raw  <- read.csv(boot_file, check.names = FALSE)
cols <- names(raw)[which(names(raw) == "ofv") + 1:16]
boot <- raw |> filter(model != 0, minimization_successful == 1 | rounding_errors == 1)
cat("Bootstrap samples used:", nrow(boot), "\n\n")

boot_ci <- bind_rows(lapply(seq_len(nrow(boot)), function(i) derive(unlist(boot[i, cols])))) |>
  group_by(group, quantity) |>
  summarise(low = quantile(value, 0.025), high = quantile(value, 0.975), .groups = "drop")

phase2 <- derive(theta_final) |> left_join(boot_ci, by = c("group", "quantity"))

# ---------------------------------------------------------------------
# 3. Table 1: overall comparison
#    Phase 1 geometric mean (95% CI) | Phase 2 study population (95% CI) |
#    Phase 2 range of typical values across the activity scores |
#    where the Phase 1 value lies: compared with the Phase 2 range including
#    the bootstrap CIs (lowest lower limit to highest upper limit), and the
#    activity score whose typical value is closest (log scale)
# ---------------------------------------------------------------------
p2_range <- phase2 |> filter(group != "Population") |>
  group_by(quantity) |>
  summarise(phase2_lowest = min(value), lowest_at = group[which.min(value)],
            phase2_highest = max(value), highest_at = group[which.max(value)],
            range_low = min(low), range_high = max(high),
            values = list(setNames(value, group)), .groups = "drop")

tab_overall <- phase1 |>
  left_join(phase2 |> filter(group == "Population") |>
              select(quantity, phase2_pop = value, phase2_pop_low = low, phase2_pop_high = high),
            by = "quantity") |>
  left_join(p2_range, by = "quantity") |>
  rowwise() |>
  mutate(phase1_vs_range = case_when(phase1 < range_low  ~ "below the Phase 2 range",
                                     phase1 > range_high ~ "above the Phase 2 range",
                                     TRUE                ~ "within the Phase 2 range"),
         closest_AS = ifelse(phase2_lowest == phase2_highest, NA,       # V: same for every score
                             names(values)[which.min(abs(log(values) - log(phase1)))])) |>
  ungroup() |>
  select(-values, -range_low, -range_high) |>
  arrange(match(quantity, quantities))

print(as.data.frame(tab_overall |> mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
write.csv(tab_overall, file.path(out_dir, "phase1_vs_phase2_overall.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# 4. Table 2: CYP2D6 groups within each study (no link between the studies)
#    Phase 1: per IW1 CYP_2D6 code, geometric mean and range of the
#             participants, Kruskal-Wallis test across the codes
#    Phase 2: per activity score, typical value and bootstrap 95% CI
# ---------------------------------------------------------------------
iw1_long <- iw1_ind |>
  select(CYP_2D6, all_of(quantities)) |>
  pivot_longer(-CYP_2D6, names_to = "quantity", values_to = "value")

kw <- iw1_long |> group_by(quantity) |>
  summarise(p_kruskal = kruskal.test(value, factor(CYP_2D6))$p.value, .groups = "drop")

by_study <- bind_rows(
  iw1_long |>
    group_by(quantity, CYP_2D6) |>
    summarise(n = n(), interval_low = min(value), interval_high = max(value), value = gmean(value),
              .groups = "drop") |>
    left_join(kw, by = "quantity") |>
    mutate(study = "Phase 1 (500 mg)", group = paste("IW1 code", CYP_2D6),
           interval = "range of participants") |>
    select(-CYP_2D6),
  phase2 |> filter(group != "Population") |>
    mutate(study = "Phase 2 (1 mg, run30)", n = n_iw2[match(group, as_labels)],
           interval_low = low, interval_high = high, interval = "bootstrap 95% CI") |>
    select(-low, -high)
) |>
  select(study, group, n, quantity, value, interval_low, interval_high, interval, p_kruskal) |>
  arrange(match(quantity, quantities), study, group)

print(as.data.frame(by_study |> filter(quantity != "V (L)") |>
                      mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
write.csv(by_study, file.path(out_dir, "cyp2d6_effect_by_study.csv"), row.names = FALSE)

# Remove the old per-activity-score table (it linked the two codings)
old <- file.path(out_dir, "phase1_vs_phase2_by_AS.csv")
if (file.exists(old)) { file.remove(old); cat("Removed", old, "\n") }

# ---------------------------------------------------------------------
# 5. Figure: per quantity, the Phase 1 participants (grey) with their
#    geometric mean and 95% CI (orange), then Phase 2 per activity score and
#    for the study population (blue, bootstrap 95% CI; V only for the
#    population, as it has no covariate). The dashed line is
#    the Phase 1 geometric mean. Phase 1 participants are not placed on the
#    activity-score axis.
# ---------------------------------------------------------------------
plot_q <- c("CL (L/h)", "F", "t1/2 (h)", "V (L)")
x_lev  <- c("Phase 1", as_labels, "Phase 2\npopulation")

fig_p2 <- phase2 |> filter(quantity %in% plot_q) |>
  filter(!(quantity == "V (L)" & group != "Population")) |>     # V does not depend on the score
  mutate(x = factor(ifelse(group == "Population", "Phase 2\npopulation", group), levels = x_lev))
fig_p1 <- phase1 |> filter(quantity %in% plot_q) |> mutate(x = factor("Phase 1", levels = x_lev))
fig_ind <- iw1_long |> filter(quantity %in% plot_q) |> mutate(x = factor("Phase 1", levels = x_lev))

p <- ggplot() +
  geom_hline(data = fig_p1, aes(yintercept = phase1), linetype = "dashed", colour = "#D55E00") +
  geom_jitter(data = fig_ind, aes(x = x, y = value), width = 0.12, height = 0,
              colour = "grey55", size = 1.6) +
  geom_vline(xintercept = 1.5, colour = "grey70") +   # separates Phase 1 from Phase 2
  geom_errorbar(data = fig_p1, aes(x = x, ymin = phase1_low, ymax = phase1_high),
                width = 0.25, colour = "#D55E00", linewidth = 0.8) +
  geom_point(data = fig_p1, aes(x = x, y = phase1, colour = "Phase 1 (500 mg, n = 12): geometric mean + 95% CI"),
             size = 3.2, shape = 18) +
  geom_errorbar(data = fig_p2, aes(x = x, ymin = low, ymax = high), width = 0.2, colour = "#0072B2") +
  geom_point(data = fig_p2, aes(x = x, y = value, colour = "Phase 2 (1 mg, run30): typical value + bootstrap 95% CI"),
             size = 2.6) +
  scale_colour_manual(values = c("Phase 1 (500 mg, n = 12): geometric mean + 95% CI" = "#D55E00",
                                 "Phase 2 (1 mg, run30): typical value + bootstrap 95% CI" = "#0072B2"),
                      name = NULL) +
  scale_x_discrete(drop = FALSE) +
  scale_y_log10() +
  facet_wrap(~ factor(quantity, levels = plot_q), scales = "free_y") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "vertical",
        axis.text.x = element_text(size = 9)) +
  labs(x = "Phase 2 groups: CYP2D6 activity score (Phase 1 participants are not assigned to a score)",
       y = "Value (log scale)",
       title = paste0("Phase 1 (IW1) vs Phase 2 (IW2, run", run, "): overall parameters"))
ggsave(file.path(out_dir, paste0("phase1_vs_phase2_run", run, ".png")), p, width = 10, height = 7.5, dpi = 150)
cat("Saved in", out_dir, "\n")
