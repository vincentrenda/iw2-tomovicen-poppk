# Exposure-response: goodness-of-fit of the selected model (run36_2)
# Run from the repository root.
# Inputs: runs/sdtab36_2, runs/patab36_2 (with or without .txt), data/IW2_ER_run30.csv
# Outputs: results/exposure_response/gof_run36_2/

library(dplyr)
library(tidyr)
library(ggplot2)
# No setwd(): open iw2-tomovicen-poppk.Rproj so that the working directory is the repository root

run    <- "36_2"
outdir <- file.path("results/exposure_response", paste0("gof_run", run))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

read_nm_table <- function(stem) {
  f <- c(stem, paste0(stem, ".txt"))
  f <- f[file.exists(f)][1]
  if (is.na(f)) stop("Table not found: ", stem)
  read.table(f, skip = 1, header = TRUE)
}

as_labels <- c("1" = "0.5", "2" = "1", "3" = "1.5", "4" = "2", "5" = "3")
ethn_labels <- c("1" = "White", "2" = "Black", "3" = "Asian", "4" = "Other")



st <- read_nm_table(file.path("runs", paste0("sdtab", run)))
pa <- read_nm_table(file.path("runs", paste0("patab", run)))
cov <- read.csv("data/IW2_ER_run30.csv") |>
  distinct(ID, ETHN, BW, AGE, EGFR)

st <- st |>
  left_join(cov, by = "ID") |>
  mutate(AS = factor(as_labels[as.character(CYP)], levels = as_labels),
         ETHN = factor(ethn_labels[as.character(ETHN)], levels = ethn_labels),
         VISIT = factor(ifelse(TIME == 0, "Baseline", "Day 100"), levels = c("Baseline", "Day 100")))
stopifnot(nrow(st) == 160, nrow(pa) == 80)

fu <- filter(st, TIME > 0)

theme_set(theme_bw())
save_plot <- function(p, name, w = 6, h = 4.5) {
  ggsave(file.path(outdir, sprintf("%s_run%s.png", name, run)), p, width = w, height = h, dpi = 300)
}
hline0 <- geom_hline(yintercept = 0, linetype = 2, colour = "grey50")
ref2 <- geom_hline(yintercept = c(-2, 2), linetype = 3, colour = "grey60")

save_plot(
  st |>
    select(VISIT, AS, DV, PRED, IPRED) |>
    pivot_longer(c(PRED, IPRED), names_to = "type", values_to = "pred") |>
    mutate(type = factor(type, levels = c("PRED", "IPRED"))) |>
    ggplot(aes(pred, DV)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(aes(colour = VISIT, shape = VISIT)) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
    facet_wrap(~type) +
    coord_equal() +
    labs(x = "Prediction (mm)", y = "Observed tumour size (mm)", colour = NULL, shape = NULL),
  "gof_dv_vs_pred_ipred", w = 9, h = 4.5
)

save_plot(
  ggplot(st, aes(PRED, CWRES)) +
    hline0 + ref2 +
    geom_point(aes(colour = VISIT, shape = VISIT)) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
    labs(x = "Population prediction (mm)", y = "CWRES", colour = NULL, shape = NULL),
  "gof_cwres_vs_pred"
)

save_plot(
  ggplot(st, aes(VISIT, CWRES)) +
    hline0 + ref2 +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.2) +
    labs(x = NULL, y = "CWRES"),
  "gof_cwres_by_visit", w = 4.5
)

save_plot(
  ggplot(fu, aes(CAVGM, CWRES)) +
    hline0 + ref2 +
    geom_point(aes(colour = AS), size = 2) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
    labs(x = "Steady-state Cavg, active metabolite (ug/L)", y = "CWRES, day 100", colour = "CYP2D6 AS"),
  "gof_cwres_vs_cavgm"
)

save_plot(
  ggplot(fu, aes(AS, CWRES)) +
    hline0 + ref2 +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5) +
    labs(x = "CYP2D6 activity score", y = "CWRES, day 100"),
  "gof_cwres_by_as", w = 5
)

save_plot(
  fu |>
    select(ID, CWRES, BW, AGE, EGFR) |>
    pivot_longer(c(BW, AGE, EGFR), names_to = "covariate", values_to = "value") |>
    ggplot(aes(value, CWRES)) +
    hline0 +
    geom_point(size = 1.2) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
    facet_wrap(~covariate, scales = "free_x") +
    labs(x = NULL, y = "CWRES, day 100"),
  "gof_cwres_vs_continuous_covariates", w = 9, h = 3.5
)

save_plot(
  ggplot(fu, aes(ETHN, CWRES)) +
    hline0 +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5) +
    labs(x = "Ethnicity", y = "CWRES, day 100"),
  "gof_cwres_by_ethn", w = 5
)

save_plot(
  ggplot(st, aes(sample = CWRES)) +
    stat_qq() +
    stat_qq_line(linetype = 2) +
    labs(x = "Theoretical quantiles", y = "CWRES"),
  "gof_cwres_qq", w = 4.5
)

eta <- pa |>
  left_join(distinct(st, ID, AS, CAVGM), by = "ID")

save_plot(
  ggplot(eta, aes(ETA1)) +
    geom_histogram(bins = 20, fill = "grey70", colour = "grey30") +
    geom_vline(xintercept = 0, linetype = 2) +
    labs(x = "ETA1 (baseline tumour size)", y = "Count"),
  "gof_eta1_hist", w = 4.5
)

save_plot(
  ggplot(eta, aes(AS, ETA1)) +
    hline0 +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5) +
    labs(x = "CYP2D6 activity score", y = "ETA1 (baseline tumour size)"),
  "gof_eta1_by_as", w = 5
)

obs_chg <- st |>
  select(ID, TIME, DV) |>
  pivot_wider(names_from = TIME, values_from = DV, names_prefix = "TS") |>
  mutate(OBS_PCHG = 100 * (TS2400 / TS0 - 1)) |>
  left_join(eta |> select(ID, AS, CAVGM, CHG), by = "ID") |>
  mutate(PRED_PCHG = 100 * CHG)

save_plot(
  ggplot(obs_chg, aes(CAVGM)) +
    hline0 +
    geom_point(aes(y = OBS_PCHG, colour = AS), size = 2) +
    geom_line(aes(y = PRED_PCHG), linewidth = 0.8) +
    labs(x = "Steady-state Cavg, active metabolite (ug/L)",
         y = "Tumour size change at day 100 (%)",
         colour = "CYP2D6 AS",
         caption = "Points: observed. Line: typical prediction of run31_2."),
  "gof_pchg_obs_vs_model"
)

by_as <- obs_chg |>
  left_join(fu |> select(ID, CWRES), by = "ID") |>
  group_by(AS) |>
  summarise(n = n(),
            CAVGM_med = median(CAVGM),
            OBS_PCHG_med = median(OBS_PCHG),
            PRED_PCHG_med = median(PRED_PCHG),
            CWRES_mean = mean(CWRES),
            CWRES_med = median(CWRES)) |>
  mutate(across(where(is.double), \(x) round(x, 2)))
print(by_as, width = Inf)
write.csv(by_as, file.path(outdir, sprintf("gof_by_as_run%s.csv", run)), row.names = FALSE)

cat("\nCWRES at day 100 by CYP2D6 AS (residual effect of AS beyond Cavg):\n")
print(anova(lm(CWRES ~ AS, data = fu)))
print(kruskal.test(CWRES ~ AS, data = fu))

cat("\nCWRES at day 100 by ethnicity:\n")
print(kruskal.test(CWRES ~ ETHN, data = fu))

cat("\nSpearman CWRES (day 100) vs continuous covariates:\n")
print(round(sapply(c("CAVGM", "BW", "AGE", "EGFR"),
                   \(v) cor(fu$CWRES, fu[[v]], method = "spearman")), 2))

cat("\nCWRES summary (all records): mean", round(mean(st$CWRES), 3),
    " SD", round(sd(st$CWRES), 3),
    " |CWRES| > 3:", sum(abs(st$CWRES) > 3), "\n")
