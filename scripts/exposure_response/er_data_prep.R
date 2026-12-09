# Exposure-response: dataset preparation and exploratory plots
# Individual steady-state exposure from the final PK model (run30, IPP approach)
# Run from the repository root.
# Outputs: data/IW2_ER_run30.csv (NONMEM $PRED dataset) and results/exposure_response/

library(dplyr)
library(tidyr)
library(ggplot2)

run    <- 30
dose   <- 1000   # ug, once daily
tau    <- 24     # h
outdir <- "results/exposure_response"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

read_nm_table <- function(stem) {
  f <- c(stem, paste0(stem, ".txt"))
  f <- f[file.exists(f)][1]
  if (is.na(f)) stop("Table not found: ", stem)
  read.table(f, skip = 1, header = TRUE)
}

pk <- read_nm_table(file.path("runs", paste0("patab", run))) |>
  select(ID, CLNR, FPE, CLR, CLM) |>
  mutate(
    CAVGP = dose * (1 - FPE) / (CLNR + CLR) / tau,
    CAVGM = dose * (FPE + (1 - FPE) * CLNR / (CLNR + CLR)) / CLM / tau
  )
stopifnot(nrow(pk) == 80, !anyNA(pk))

nm_cols <- c("ID", "TIME", "AMT", "ADDL", "II", "EVID", "MDV", "CMT", "DV", "FLAG",
             "BLQ", "LOQ", "BW", "AGE", "ALB", "CREAT", "EGFR", "CYP", "ETHN")
dat <- read.csv("data/IW2_NONMEM.csv")
stopifnot(ncol(dat) == length(nm_cols))
names(dat) <- nm_cols

as_labels <- c("1" = "0.5", "2" = "1", "3" = "1.5", "4" = "2", "5" = "3")

cov <- dat |>
  distinct(ID, BW, AGE, EGFR, CYP, ETHN)
stopifnot(nrow(cov) == 80)

ts <- dat |>
  filter(FLAG == 4) |>
  select(ID, TIME, DV)
stopifnot(nrow(ts) == 160, all(table(ts$ID) == 2), all(ts$TIME %in% c(0, 2400)))

er_nm <- ts |>
  inner_join(pk |> select(ID, CAVGM, CAVGP), by = "ID") |>
  inner_join(cov, by = "ID") |>
  mutate(MDV = 0,
         CAVGM = signif(CAVGM, 5),
         CAVGP = signif(CAVGP, 5)) |>
  select(ID, TIME, DV, MDV, CAVGM, CAVGP, CYP, ETHN, BW, AGE, EGFR) |>
  arrange(ID, TIME)
stopifnot(nrow(er_nm) == 160)

write.csv(er_nm, sprintf("data/IW2_ER_run%d.csv", run), row.names = FALSE, quote = FALSE)
getwd()

# Check: model-based Cavg vs mean observed concentration over the 0-24 h steady-state interval
obs_mean <- dat |>
  filter(FLAG %in% c(1, 2), TIME >= 2400) |>
  group_by(ID, FLAG) |>
  summarise(CMEAN = mean(DV), .groups = "drop") |>
  pivot_wider(names_from = FLAG, values_from = CMEAN, names_prefix = "OBS")

er <- ts |>
  pivot_wider(names_from = TIME, values_from = DV, names_prefix = "TS") |>
  mutate(CHG = TS2400 - TS0,
         PCHG = 100 * CHG / TS0) |>
  inner_join(pk, by = "ID") |>
  inner_join(cov, by = "ID") |>
  left_join(obs_mean, by = "ID") |>
  mutate(AS = factor(as_labels[as.character(CYP)], levels = as_labels))

summary_as <- er |>
  group_by(AS) |>
  summarise(
    n = n(),
    CAVGM_med = median(CAVGM), OBS_METAB_med = median(OBS2),
    CAVGP_med = median(CAVGP), OBS_PARENT_med = median(OBS1),
    TS0_med = median(TS0), CHG_med = median(CHG), PCHG_med = median(PCHG)
  ) |>
  mutate(across(where(is.numeric) & !n, \(x) round(x, 1)))
print(summary_as, width = Inf)
write.csv(summary_as, file.path(outdir, sprintf("er_summary_by_as_run%d.csv", run)), row.names = FALSE)

spearman <- c(
  CAVGM_CAVGP = cor(er$CAVGM, er$CAVGP, method = "spearman"),
  CHG_CAVGM   = cor(er$CHG, er$CAVGM, method = "spearman"),
  CHG_CAVGP   = cor(er$CHG, er$CAVGP, method = "spearman"),
  CHG_TS0     = cor(er$CHG, er$TS0, method = "spearman")
)
print(round(spearman, 2))

theme_set(theme_bw())
save_plot <- function(p, name, w = 6, h = 4.5) {
  ggsave(file.path(outdir, sprintf("%s_run%d.png", name, run)), p, width = w, height = h, dpi = 300)
}

save_plot(
  ggplot(er, aes(OBS2, CAVGM)) +
    geom_abline(linetype = 2, colour = "grey50") +
    geom_point(aes(colour = AS)) +
    labs(x = "Mean observed metabolite concentration, 0-24 h (ug/L)",
         y = "Model-based Cavg, metabolite (ug/L)", colour = "CYP2D6 AS"),
  "er_check_cavg_metab"
)

save_plot(
  ts |>
    inner_join(er |> select(ID, AS), by = "ID") |>
    ggplot(aes(TIME / 24, DV, group = ID)) +
    geom_line(alpha = 0.5) +
    geom_point(size = 1) +
    facet_wrap(~AS, nrow = 1, labeller = label_both) +
    labs(x = "Time since first dose (days)", y = "Tumour size (mm)"),
  "er_ts_vs_time_by_as", w = 9, h = 3.5
)

save_plot(
  ggplot(er, aes(CAVGM, CHG)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_point(aes(colour = AS), size = 2) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.7) +
    labs(x = "Steady-state Cavg, active metabolite (ug/L)",
         y = "Change in tumour size at day 100 (mm)", colour = "CYP2D6 AS"),
  "er_chg_vs_cavg_metab"
)

save_plot(
  ggplot(er, aes(CAVGP, CHG)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_point(aes(colour = AS), size = 2) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.7) +
    labs(x = "Steady-state Cavg, parent (ug/L)",
         y = "Change in tumour size at day 100 (mm)", colour = "CYP2D6 AS"),
  "er_chg_vs_cavg_parent"
)

save_plot(
  er |>
    select(ID, AS, Metabolite = CAVGM, Parent = CAVGP) |>
    pivot_longer(c(Metabolite, Parent), names_to = "analyte", values_to = "CAVG") |>
    ggplot(aes(AS, CAVG)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.2) +
    facet_wrap(~analyte, scales = "free_y") +
    labs(x = "CYP2D6 activity score", y = "Steady-state Cavg (ug/L)"),
  "er_cavg_by_as", w = 8
)

save_plot(
  ggplot(er, aes(AS, CHG)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 1.5) +
    labs(x = "CYP2D6 activity score", y = "Change in tumour size at day 100 (mm)"),
  "er_chg_by_as", w = 5
)

save_plot(
  ggplot(er, aes(TS0, CHG)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_point(aes(colour = AS), size = 2) +
    labs(x = "Baseline tumour size (mm)", y = "Change in tumour size at day 100 (mm)",
         colour = "CYP2D6 AS"),
  "er_chg_vs_ts0"
)
