# =====================================================================
# IW2 - Tomovicen : goodness-of-fit (GOF) plots for one NONMEM run
#
# How to use:
#   1. Open the R project at the root of the repository
#      (folders runs/, data/, figures/ next to each other).
#   2. Change the run number below.
#   3. Run the whole script: plots are saved in figures/runXX/.
#
# Provisional script (phase 1): the GOF team member will turn it into
# the reference version for the report.
# =====================================================================

pacman::p_load(dplyr, tidyr, ggplot2)

# ---------------------------------------------------------------------
# 0. Settings: the only line to change from one run to another
# ---------------------------------------------------------------------
run <- "02"

runs_dir <- "runs"                                   # where NONMEM tables are
out_dir  <- file.path("figures", paste0("run", run)) # where plots are saved
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

theme_set(theme_bw(base_size = 12))

# Small helper to save each plot with the same size
save_plot <- function(plot, name, width = 8, height = 6) {
  ggsave(file.path(out_dir, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 150)
}

# ---------------------------------------------------------------------
# 1. Read the NONMEM tables
#    Line 1 of a NONMEM table is "TABLE NO. 1" -> skip = 1
#    Line 2 contains the column names (one header thanks to ONEHEADER)
# ---------------------------------------------------------------------
read_nm_table <- function(prefix) {
  read.table(file.path(runs_dir, paste0(prefix, run)), skip = 1, header = TRUE)
}

sd <- read_nm_table("sdtab")   # one line per record (doses + observations)
pa <- read_nm_table("patab")   # one line per patient (parameters, ETAs)

# ---------------------------------------------------------------------
# 2. Prepare the observation data
# ---------------------------------------------------------------------
obs <- sd |>
  filter(MDV == 0) |>                       # observations only (no dose rows)
  mutate(TAD = TIME - 2400)                 # time after the 2400 h dose (0-24 h)

# BLQ colour: only if the BLQ column exists in sdtab (from run02 onwards)
if ("BLQ" %in% names(obs)) {
  obs <- obs |>
    mutate(BLQ = factor(BLQ, levels = c(0, 1),
                        labels = c("Above LOQ", "Below LOQ")))
} else {
  obs$BLQ <- factor("Above LOQ", levels = c("Above LOQ", "Below LOQ"))
}

blq_colours <- c("Above LOQ" = "steelblue", "Below LOQ" = "red")

# Plot elements used several times
pts      <- geom_point(aes(colour = BLQ), alpha = 0.6)
trend    <- geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
                        colour = "black")           # trend on ALL points
identity <- geom_abline(slope = 1, intercept = 0, linetype = "dashed")
zero     <- geom_hline(yintercept = 0)
two_sd   <- geom_hline(yintercept = c(-2, 2), linetype = "dashed",
                       colour = "grey50")
colours  <- scale_colour_manual(values = blq_colours, drop = FALSE)
run_lab  <- paste0("run", run)

# ---------------------------------------------------------------------
# 3. DV vs PRED and DV vs IPRED (linear and log scales)
# ---------------------------------------------------------------------
p_dv_pred <- ggplot(obs, aes(x = PRED, y = DV)) +
  pts + identity + trend + colours +
  labs(x = "Population prediction (ug/L)", y = "Observed (ug/L)",
       colour = NULL, title = paste(run_lab, "- DV vs PRED"))

p_dv_ipred <- ggplot(obs, aes(x = IPRED, y = DV)) +
  pts + identity + trend + colours +
  labs(x = "Individual prediction (ug/L)", y = "Observed (ug/L)",
       colour = NULL, title = paste(run_lab, "- DV vs IPRED"))

save_plot(p_dv_pred,  "01_DV_vs_PRED")
save_plot(p_dv_ipred, "02_DV_vs_IPRED")

# Log scale: same plots, log axes (all values must be > 0)
save_plot(p_dv_pred  + scale_x_log10() + scale_y_log10() +
            labs(title = paste(run_lab, "- DV vs PRED (log)")),
          "03_DV_vs_PRED_log")
save_plot(p_dv_ipred + scale_x_log10() + scale_y_log10() +
            labs(title = paste(run_lab, "- DV vs IPRED (log)")),
          "04_DV_vs_IPRED_log")

# ---------------------------------------------------------------------
# 4. Residual plots
# ---------------------------------------------------------------------
p_cwres_pred <- ggplot(obs, aes(x = PRED, y = CWRES)) +
  pts + zero + two_sd + trend + colours +
  labs(x = "Population prediction (ug/L)", y = "CWRES",
       colour = NULL, title = paste(run_lab, "- CWRES vs PRED"))

p_cwres_tad <- ggplot(obs, aes(x = TAD, y = CWRES)) +
  pts + zero + two_sd + trend + colours +
  scale_x_continuous(breaks = seq(0, 24, by = 4)) +
  labs(x = "Time after dose (h)", y = "CWRES",
       colour = NULL, title = paste(run_lab, "- CWRES vs TAD"))

p_iwres_ipred <- ggplot(obs, aes(x = IPRED, y = abs(IWRES))) +
  pts + trend + colours +
  labs(x = "Individual prediction (ug/L)", y = "|IWRES|",
       colour = NULL, title = paste(run_lab, "- |IWRES| vs IPRED"))

save_plot(p_cwres_pred,  "05_CWRES_vs_PRED")
save_plot(p_cwres_tad,   "06_CWRES_vs_TAD")
save_plot(p_iwres_ipred, "07_absIWRES_vs_IPRED")

# ---------------------------------------------------------------------
# 5. Normality of CWRES: QQ-plot and histogram
# ---------------------------------------------------------------------
p_qq <- ggplot(obs, aes(sample = CWRES)) +
  stat_qq(alpha = 0.6) +
  stat_qq_line(linetype = "dashed") +
  labs(x = "Theoretical quantiles (normal)", y = "CWRES quantiles",
       title = paste(run_lab, "- QQ-plot of CWRES"))

p_hist <- ggplot(obs, aes(x = CWRES)) +
  geom_histogram(bins = 30, fill = "steelblue", colour = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "CWRES", y = "Count", title = paste(run_lab, "- CWRES distribution"))

save_plot(p_qq,   "08_CWRES_QQ")
save_plot(p_hist, "09_CWRES_histogram")

# ---------------------------------------------------------------------
# 6. Individual profiles: DV (points), IPRED (solid), PRED (dashed) vs TAD
#    16 patients per page. Lines only join the sampling times
#    (no simulation between samples), so they are approximate.
# ---------------------------------------------------------------------
ids      <- sort(unique(obs$ID))
pages    <- split(ids, ceiling(seq_along(ids) / 16))   # groups of 16 IDs
blq_ids  <- unique(obs$ID[obs$BLQ == "Below LOQ"])

for (k in seq_along(pages)) {
  d <- obs |> filter(ID %in% pages[[k]]) |> arrange(ID, TAD)
  
  p_ind <- ggplot(d, aes(x = TAD)) +
    geom_line(aes(y = IPRED), colour = "steelblue") +
    geom_line(aes(y = PRED), colour = "grey40", linetype = "dashed") +
    geom_point(aes(y = DV, colour = BLQ)) +
    colours +
    facet_wrap(~ID, ncol = 4, scales = "free_y") +
    labs(x = "Time after dose (h)", y = "Concentration (ug/L)", colour = NULL,
         title = paste0(run_lab, " - individual profiles (page ", k, ")"),
         subtitle = "Points = observed, solid = IPRED, dashed = PRED")
  
  save_plot(p_ind, sprintf("10_individual_page%02d", k), width = 11, height = 9)
}

# Same plot for the patients who have BLQ values only
if (length(blq_ids) > 0) {
  p_blq <- obs |>
    filter(ID %in% blq_ids) |>
    arrange(ID, TAD) |>
    ggplot(aes(x = TAD)) +
    geom_line(aes(y = IPRED), colour = "steelblue") +
    geom_line(aes(y = PRED), colour = "grey40", linetype = "dashed") +
    geom_point(aes(y = DV, colour = BLQ)) +
    geom_hline(yintercept = 1, linetype = "dotted", colour = "red") +  # LOQ parent
    colours +
    facet_wrap(~ID, ncol = 5) +
    scale_y_log10() +
    labs(x = "Time after dose (h)", y = "Concentration (ug/L, log)", colour = NULL,
         title = paste(run_lab, "- patients with BLQ values"),
         subtitle = "Dotted line = LOQ (1 ug/L)")
  
  save_plot(p_blq, "11_individual_BLQ_patients", width = 12, height = 9)
}

# ---------------------------------------------------------------------
# 7. ETA distributions (one histogram per ETA)
# ---------------------------------------------------------------------
eta_long <- pa |>
  select(ID, starts_with("ETA")) |>
  pivot_longer(-ID, names_to = "ETA", values_to = "value")

p_eta <- ggplot(eta_long, aes(x = value)) +
  geom_histogram(bins = 20, fill = "steelblue", colour = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~ETA, scales = "free") +
  labs(x = "ETA value", y = "Count", title = paste(run_lab, "- ETA distributions"))

save_plot(p_eta, "12_ETA_distributions")

cat("Plots saved in:", out_dir, "\n")
