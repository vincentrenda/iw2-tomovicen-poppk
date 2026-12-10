# =============================================================================
# 01_explore.R — Exploratory data analysis of the tomovicen Phase 2 dataset
# -----------------------------------------------------------------------------
# Purpose : understand structure, sampling design, data quality, and first
#           signals of PK and PK-covariate / exposure-response relationships.
# Input   : IW2_Dataset_001_2627.txt (raw file, unchanged)
# Output  : figures/eda/eda_*.png, results/eda/eda_*.csv, data/eda/raw_parsed.csv
# Run from: the repository root (open the RStudio project)
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(GGally)

dir.create("figures/eda", recursive = TRUE, showWarnings = FALSE)
dir.create("results/eda", recursive = TRUE, showWarnings = FALSE)
dir.create("data/eda", recursive = TRUE, showWarnings = FALSE)

source("scripts/eda/plot_theme.R")   # shared theme_test() style, colours, save_fig()

# Covariate labels with units (used in facets and pairs plot)
cov_labels <- c(
  BW      = "Body weight (kg)",
  AGE     = "Age (years)",
  ALB     = "Albumin (g/L)",
  CREAT   = "Serum creatinine (mg/dL)",
  eGFR    = "eGFR (mL/min/1.73 m²)",
  CYP_2D6 = "CYP2D6 activity (code)"
)
analyte_labels <- c(Cp_trough = "Parent (Cp)", Cm_trough = "Metabolite (Cm)")

LOQ_CP <- 1   # µg/L, parent
LOQ_CM <- 5   # µg/L, metabolite
T_SS   <- 2400 # h, start of the sampled steady-state interval (dose 101)

# -----------------------------------------------------------------------------
# 1. Read the raw file
# The file is space-delimited, but 'ethnicity' contains spaces
# ("Black or African American"), so read.table() would shift columns.
# We split each line: fields 1-12 are fixed, the last is eGFR, and whatever
# lies between is ethnicity.
# -----------------------------------------------------------------------------
lines <- readLines("data/IW2_Dataset_001_2627.txt")
hdr   <- strsplit(trimws(lines[1]), "\\s+")[[1]]
parts <- strsplit(trimws(lines[-1]), "\\s+")

raw <- do.call(rbind, lapply(parts, function(p) {
  n <- length(p)
  c(p[1:12], paste(p[13:(n - 1)], collapse = " "), p[n])
})) |>
  as.data.frame(stringsAsFactors = FALSE) |>
  setNames(hdr) |>
  mutate(across(-ethnicity, ~ suppressWarnings(as.numeric(.x))))

stopifnot(ncol(raw) == 14, nrow(raw) == length(lines) - 1)
write.csv(raw, "data/eda/raw_parsed.csv", row.names = FALSE)

# Readable labels used throughout
raw <- raw |>
  mutate(
    TYPE = factor(OBSID, levels = 1:4,
                  labels = c("Cp (parent, µg/L)", "Cm (metabolite, µg/L)",
                             "Urine Ae (parent, µg)", "Tumour size (mm)")),
    TAD  = TIME - T_SS,                                  # time after dose 101
    CYP  = factor(CYP_2D6, levels = 0:5,
                  labels = c("AS 0", "AS 0.5", "AS 1", "AS 1.5", "AS 2", "AS 3"))
  )

# -----------------------------------------------------------------------------
# 2. Structure and data quality
# -----------------------------------------------------------------------------
cat("\nRecords:", nrow(raw), " Subjects:", n_distinct(raw$ID), "\n")
cat("\nRecord types:\n");  print(table(raw$TYPE, useNA = "ifany"))
cat("\nMissing values per column:\n"); print(colSums(is.na(raw)))

# Covariates should be constant within a subject (time-invariant)
cov_cols <- c("BW", "SEX", "AGE", "ALB", "CREAT", "CYP_2D6", "ethnicity", "eGFR")
varying <- raw |> group_by(ID) |>
  summarise(across(all_of(cov_cols), ~ n_distinct(.x))) |>
  filter(if_any(-ID, ~ .x > 1))
cat("\nSubjects with time-varying covariates:", nrow(varying), "\n")

# Duplicated records (same ID, TIME, OBSID)
dups <- raw |> filter(!is.na(OBSID)) |> count(ID, TIME, OBSID) |> filter(n > 1)
cat("Duplicated observation records:", nrow(dups), "\n")

# One row per subject
subj <- raw |> group_by(ID) |> slice(1) |> ungroup() |>
  select(ID, all_of(cov_cols), CYP)

# Sampling design per subject
design <- raw |> filter(!is.na(OBSID)) |> count(ID, TYPE) |>
  pivot_wider(names_from = TYPE, values_from = n, values_fill = 0)
cat("\nSamples per subject (distribution):\n"); print(summary(design[-1]))

# BLQ summary (values reported below LOQ)
blq <- raw |> filter(OBSID %in% 1:2) |>
  mutate(LOQ = ifelse(OBSID == 1, LOQ_CP, LOQ_CM), BLQ = OBS < LOQ) |>
  group_by(TYPE) |>
  summarise(n = n(), n_BLQ = sum(BLQ), pct_BLQ = round(100 * mean(BLQ), 1),
            subjects_with_BLQ = n_distinct(ID[BLQ]),
            BLQ_at_trough = sum(BLQ & TAD == 0))
cat("\nBelow-LOQ observations:\n"); print(blq)
write.csv(blq, "results/eda/eda_blq.csv", row.names = FALSE)

# Covariate summary
cov_sum <- subj |>
  summarise(across(c(BW, AGE, ALB, CREAT, eGFR),
                   list(median = median, min = min, max = max))) |>
  pivot_longer(everything(), names_to = c("covariate", "stat"),
               names_pattern = "(.*)_(median|min|max)") |>
  pivot_wider(names_from = stat, values_from = value)
cat("\nContinuous covariates:\n"); print(cov_sum)
cat("\nCYP2D6:\n"); print(table(subj$CYP))
cat("\nEthnicity:\n"); print(table(subj$ethnicity))
write.csv(cov_sum, "results/eda/eda_covariates.csv", row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. PK: concentration–time profiles over the sampled interval
# Log scale: first-order processes become straight lines, so the slope of the
# terminal decline reflects elimination, and curvature hints at distribution.
# -----------------------------------------------------------------------------
pk <- raw |> filter(OBSID %in% 1:2) |>
  mutate(LOQ = ifelse(OBSID == 1, LOQ_CP, LOQ_CM), BLQ = OBS < LOQ)

loq_df <- pk |> distinct(TYPE, LOQ)

p_pk <- ggplot(pk, aes(TAD, OBS, group = ID)) +
  geom_line(colour = COL_IND, linewidth = LW, alpha = 0.6) +
  geom_point(aes(colour = BLQ), size = 0.9, alpha = 0.8) +
  geom_hline(data = loq_df, aes(yintercept = LOQ),
             linetype = "dashed", linewidth = LW, colour = COL_LOQ) +
  geom_smooth(aes(group = 1), method = "loess", formula = y ~ x, se = FALSE,
              colour = COL_FIT, linewidth = LW_FIT) +
  log_y() + logtks() +
  scale_colour_manual(values = c(`FALSE` = COL_PT, `TRUE` = COL_LOQ),
                      labels = c(`FALSE` = "≥ LOQ", `TRUE` = "< LOQ (reported)"),
                      name = "Observation") +
  facet_wrap(~ TYPE, scales = "free_y") +
  labs(x = "Time after dose 101 (h)", y = "Concentration (µg/L, log scale)",
       title = "Steady-state concentration–time profiles of tomovicen",
       subtitle = "Grey lines = individual subjects; blue line = LOESS trend; dashed line = LOQ",
       caption = paste0("LOQ: Cp = ", LOQ_CP, " µg/L, Cm = ", LOQ_CM, " µg/L. ",
                        "Time zero is the dose given at 2400 h (start of the sampled steady-state interval)."))
save_fig("figures/eda/eda_pk_profiles.png", p_pk, width = 10, height = 5)

# Sampling times: where in the interval do we have information?
p_tad <- ggplot(filter(raw, OBSID %in% 1:3), aes(TAD)) +
  geom_histogram(binwidth = 1, boundary = 0, fill = "grey70",
                 colour = "grey20", linewidth = LW) +
  facet_wrap(~ TYPE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Time after dose 101 (h)", y = "Number of samples",
       title = "Sampling design across the dosing interval",
       subtitle = "1-h bins; each bar counts samples of that type collected in the bin")
save_fig("figures/eda/eda_sampling_times.png", p_tad, width = 10, height = 3.8)

# -----------------------------------------------------------------------------
# 4. Metabolite-to-parent ratio: a model-free look at conversion
# At steady state Cm/Cp reflects formation relative to metabolite elimination.
# If CYP2D6 drives conversion, the ratio should rise with activity score.
# -----------------------------------------------------------------------------
ratio <- pk |> select(ID, TIME, OBSID, OBS) |>
  pivot_wider(names_from = OBSID, values_from = OBS, names_prefix = "y") |>
  filter(!is.na(y1), !is.na(y2), y1 >= LOQ_CP) |>
  group_by(ID) |> summarise(MPR = exp(mean(log(y2 / y1)))) |>  # geometric mean
  left_join(subj, by = "ID")

# Group sizes, placed just below the lowest point (log axis cannot take -Inf)
n_lab <- ratio |> count(CYP) |>
  mutate(lab = paste0("n = ", n), y = min(ratio$MPR) / 1.5)

p_ratio <- ggplot(ratio, aes(CYP, MPR)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = LW, fill = "grey95") +
  geom_jitter(width = 0.12, height = 0, size = 1.3, alpha = 0.6, colour = COL_FIT) +
  geom_text(data = n_lab, aes(CYP, y, label = lab),
            inherit.aes = FALSE, size = 3, colour = "grey30") +
  log_y() + logtks() +
  labs(x = "CYP2D6 activity score", y = "Cm / Cp ratio (log scale)",
       title = "Metabolite-to-parent ratio by CYP2D6 activity",
       subtitle = "One point per subject: geometric mean of Cm/Cp over samples with Cp ≥ LOQ")
save_fig("figures/eda/eda_ratio_cyp2d6.png", p_ratio, width = 6.5, height = 4.5)

# -----------------------------------------------------------------------------
# 5. Trough concentrations vs covariates
# Trough (TAD = 0) is the one time point every subject shares, so it is the
# fairest model-free exposure comparison between subjects.
# -----------------------------------------------------------------------------
trough <- pk |> filter(TAD == 0) |>
  select(ID, OBSID, OBS) |>
  pivot_wider(names_from = OBSID, values_from = OBS, names_prefix = "C") |>
  rename(Cp_trough = C1, Cm_trough = C2) |>
  left_join(subj, by = "ID")

trough_long <- trough |>
  pivot_longer(c(Cp_trough, Cm_trough), names_to = "analyte", values_to = "conc") |>
  pivot_longer(c(eGFR, BW, ALB, AGE, CREAT), names_to = "covariate", values_to = "value")

trough_long <- trough_long |>
  mutate(analyte   = factor(analyte, levels = names(analyte_labels), labels = analyte_labels),
         covariate = factor(covariate, levels = c("eGFR", "CREAT", "BW", "ALB", "AGE"),
                            labels = cov_labels[c("eGFR", "CREAT", "BW", "ALB", "AGE")]))

# Covariate strips sit under the panels and act as the x-axis labels
p_trough <- ggplot(trough_long, aes(value, conc)) +
  geom_point(size = 1.1, alpha = 0.55, colour = COL_PT) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = COL_FIT, linewidth = LW_FIT) +
  log_y() + logtks() +
  facet_grid(analyte ~ covariate, scales = "free", switch = "x") +
  labs(x = NULL, y = "Trough concentration (µg/L, log scale)",
       title = "Trough concentrations vs continuous covariates",
       subtitle = "Trough = sample at time after dose 0 h; blue line = LOESS trend") +
  theme(strip.background.x = element_blank(), strip.text.x = element_text(face = "plain"))
save_fig("figures/eda/eda_trough_covariates.png", p_trough, width = 13, height = 6)

trough_cyp <- trough |>
  pivot_longer(c(Cp_trough, Cm_trough), names_to = "analyte", values_to = "conc") |>
  mutate(analyte = factor(analyte, levels = names(analyte_labels), labels = analyte_labels))

p_trough_cyp <- ggplot(trough_cyp, aes(CYP, conc)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = LW, fill = "grey95") +
  geom_jitter(width = 0.12, height = 0, size = 1.2, alpha = 0.6, colour = COL_FIT) +
  log_y() + logtks() +
  facet_wrap(~ analyte, scales = "free_y") +
  labs(x = "CYP2D6 activity score", y = "Trough concentration (µg/L, log scale)",
       title = "Trough concentrations by CYP2D6 activity score",
       subtitle = "Boxes = median and IQR; points = individual subjects")
save_fig("figures/eda/eda_trough_cyp2d6.png", p_trough_cyp, width = 9, height = 4.5)

# -----------------------------------------------------------------------------
# 6. Urine: cumulative parent amount since the 2400 h dose
# Ae should rise with collection time and, if renal excretion is filtration-
# driven, be higher at higher eGFR for the same collection time.
# -----------------------------------------------------------------------------
urine <- raw |> filter(OBSID == 3) |> select(ID, TAD, Ae = OBS) |>
  left_join(subj, by = "ID")

p_urine <- ggplot(urine, aes(TAD, Ae, fill = eGFR)) +
  geom_point(shape = 21, size = 2.2, stroke = 0.25, colour = "grey20", alpha = 0.9) +
  scale_fill_viridis_c(name = "eGFR\n(mL/min/1.73 m²)", option = "D") +
  guides(fill = guide_legend()) +
  scale_y_continuous(labels = label_comma()) +
  labs(x = "Urine collection time after dose 101 (h)",
       y = "Cumulative parent excreted, Ae (µg)",
       title = "Urinary excretion of parent drug",
       subtitle = "One point per collection; colour = renal function (eGFR)") +
  theme(legend.position = "right",
        legend.key.height = unit(1.2, "cm"), legend.key.width = unit(0.35, "cm"))
save_fig("figures/eda/eda_urine.png", p_urine, width = 7, height = 4.5)

# -----------------------------------------------------------------------------
# 7. Covariate correlations (collinearity matters for the covariate search)
# -----------------------------------------------------------------------------
cor_mat <- subj |> select(BW, AGE, ALB, CREAT, eGFR, CYP_2D6) |>
  cor(method = "spearman") |> round(2)
cat("\nSpearman correlations between covariates:\n"); print(cor_mat)
write.csv(cor_mat, "results/eda/eda_covariate_correlation.csv")

pair_vars <- c("BW", "AGE", "ALB", "CREAT", "eGFR", "CYP_2D6")
p_pairs <- ggpairs(
  select(subj, all_of(pair_vars)),
  columnLabels = sub(" \\(", "\n(", unname(cov_labels[pair_vars])),
  lower = list(continuous = wrap("points", size = 0.8, alpha = 0.5, colour = COL_PT)),
  diag  = list(continuous = wrap("densityDiag", linewidth = LW, colour = COL_FIT)),
  upper = list(continuous = wrap("cor", method = "spearman", size = 3.3,
                                 colour = "black", title = "Spearman ρ"))
) +
  labs(title = "Pairwise relationships between baseline covariates",
       subtitle = "Lower: scatter; diagonal: density; upper: Spearman correlation") +
  theme(axis.text = element_text(size = rel(0.7)),
        panel.grid = element_blank())
save_fig("figures/eda/eda_covariate_pairs.png", p_pairs, width = 10, height = 10)

# -----------------------------------------------------------------------------
# 8. Tumour size: baseline, end of treatment, change
# The crude exposure here (metabolite trough) is only a placeholder until the
# PK model gives individual steady-state exposures.
# -----------------------------------------------------------------------------
ts <- raw |> filter(OBSID == 4) |>
  mutate(visit = ifelse(TIME == 0, "TS0", "TS_end")) |>
  select(ID, visit, OBS) |>
  pivot_wider(names_from = visit, values_from = OBS) |>
  mutate(dTS = TS_end - TS0, rTS = TS_end / TS0) |>
  left_join(select(trough, ID, Cm_trough, Cp_trough), by = "ID") |>
  left_join(subj, by = "ID")

cat("\nTumour size:\n")
print(summary(select(ts, TS0, TS_end, dTS, rTS)))
cat("Subjects with shrinkage:", sum(ts$dTS < 0), "of", nrow(ts), "\n")

p_ts1 <- ts |>
  pivot_longer(c(TS0, TS_end), names_to = "visit", values_to = "TS") |>
  mutate(visit = factor(visit, levels = c("TS0", "TS_end"),
                        labels = c("Baseline", "End of treatment"))) |>
  ggplot(aes(visit, TS, group = ID)) +
  geom_line(colour = COL_IND, linewidth = LW, alpha = 0.7) +
  geom_point(size = 1, colour = COL_PT, alpha = 0.7) +
  scale_x_discrete(expand = expansion(add = 0.25)) +
  labs(x = NULL, y = "Tumour size (mm)", title = "Individual tumour size change")

p_ts2 <- ggplot(ts, aes(TS0, dTS)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = LW, colour = "grey40") +
  geom_point(size = 1.2, alpha = 0.6, colour = COL_PT) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              colour = COL_FIT, fill = COL_FIT, alpha = 0.15, linewidth = LW_FIT) +
  labs(x = "Baseline tumour size (mm)", y = "Change in tumour size (mm)",
       title = "Change vs baseline size")

p_ts3 <- ggplot(ts, aes(Cm_trough, rTS)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = LW, colour = "grey40") +
  geom_point(size = 1.2, alpha = 0.6, colour = COL_PT) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = COL_FIT, linewidth = LW_FIT) +
  labs(x = "Metabolite trough, Cm (µg/L)",
       y = "Tumour size ratio (end / baseline)",
       title = "Crude exposure–response")

p_ts <- (p_ts1 + p_ts2 + p_ts3) +
  plot_annotation(
    title    = "Tumour size: baseline, end of treatment and relationship to exposure",
    subtitle = "Dashed lines = no change; blue = linear fit with 95% CI (B) or LOESS trend (C)",
    caption  = "Metabolite trough is a placeholder exposure metric until model-based individual exposures are available.",
    tag_levels = "A"
  )
save_fig("figures/eda/eda_tumour.png", p_ts, width = 14, height = 5)

cat("\nDone. Figures in figures/, tables in results/eda/.\n")
