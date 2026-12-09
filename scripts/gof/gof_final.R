# =====================================================================
# IW2 - Tomovicen : goodness-of-fit (GOF) plots for one NONMEM run
#
# How to use:
#   1. Open the R project at the root of the repository
#      (folders runs/, data/, figures/ next to each other).
#   2. Change the run number below.
#   3. Run the whole script: plots are saved in figures/runXX/.
#
# Version 2 (GOF Stan): plots split by analyte, BLQ records coloured
# (kept or left out of the residuals, see blq_method), ETA labels, ETA vs covariates,
# correlation between ETAs and NPDE plots (README_gof sections 3.1-3.4, 3.6).
# =====================================================================

pacman::p_load(dplyr, tidyr, ggplot2)

# ---------------------------------------------------------------------
# 0. Settings: the only line to change from one run to another
# ---------------------------------------------------------------------
run <- "30"  # only line to change: the rest of the script adapts to the chosen run

# How the BLQ records were handled in this run (see section 5):
#   "all" = all data method: the reported value below the LOQ is used as a
#           normal observation (run30), so its residuals are valid.
#   "M3"  = NONMEM uses the probability of being below the LOQ instead of
#           the value, so the residuals of these records have no meaning.
blq_method <- "all"

runs_dir <- "runs"                                   # where NONMEM tables are
out_dir  <- file.path("figures", paste0("run", run)) # where plots are saved

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
run_lab  <- paste0("run", run)

# Readable default style for all plots
theme_set(
  theme_bw(base_size = 13) +
    theme(legend.position = "bottom",          # legends under the plot
          legend.box      = "vertical",        # one legend per line
          plot.title      = element_text(face = "bold"),
          plot.caption    = element_text(hjust = 0, colour = "grey30"),
          strip.text      = element_text(face = "bold"))
)

# Small helper to save each plot with the same size
save_plot <- function(plot, name, width = 9, height = 7) {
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

sdtab <- read_nm_table("sdtab") # one line per record (doses + observations)
pa <- read_nm_table("patab")   # one line per patient (parameters, ETAs)

# ---------------------------------------------------------------------
# 2. Prepare the observation data
# ---------------------------------------------------------------------
obs <- sdtab |>
  filter(MDV == 0) |>                       # observations only (no dose rows)
  mutate(TAD = TIME - 2400)                 # time after the 2400 h dose (0-24 h)

blq_levels <- c("Observed (>= LOQ)", "Observed (< LOQ)")

# BLQ colour: only if the BLQ column exists in sdtab (from run02 onwards)
if ("BLQ" %in% names(obs)) {
  obs <- obs |>
    mutate(BLQ = factor(BLQ, levels = c(0, 1), labels = blq_levels))
} else {
  obs$BLQ <- factor(blq_levels[1], levels = blq_levels)
}

# ---------------------------------------------------------------------
# 2b. Analyte (FLAG): one panel per analyte, each with its own unit
#     FLAG 1 = parent, 2 = metabolite, 3 = urine. Tumour size (FLAG 4)
#     belongs to the exposure-response part, so it is left out here.
#     droplevels() keeps only the analytes present in this run: a
#     parent-only run gives a single panel, a later run gives three.
# ---------------------------------------------------------------------
analyte_labels <- c("1" = "Parent (ug/L)", "2" = "Metabolite (ug/L)", "3" = "Urine (ug)")

obs <- obs |>
  filter(FLAG %in% 1:3) |>                                   # PK observations only
  mutate(ANALYTE = factor(analyte_labels[as.character(FLAG)],
                          levels = analyte_labels)) |>
  droplevels()

# Added to every observation plot: one panel per analyte, own axis ranges
by_analyte <- facet_wrap(~ANALYTE, scales = "free")

# Short description of the data, shown under the title of several plots
data_info <- paste0(length(unique(obs$ID)), " patients, ", nrow(obs),
                    " observations (", sum(obs$BLQ == blq_levels[2]),
                    " below LOQ)")

# ---------------------------------------------------------------------
# 3. Legends for points and lines
#
#    - Points: colour = BLQ status (one legend).
#    - Lines : each line type gets a NAME. Writing a text inside aes()
#      (for example aes(linetype = "LOESS trend")) creates an entry in
#      the legend with that text. Its look (solid, dashed...) and its
#      colour are defined once, in the two vectors below.
# ---------------------------------------------------------------------
point_colours <- c("Observed (>= LOQ)" = "#0072B2",   # blue
                   "Observed (< LOQ)"  = "#D55E00")   # orange (colour-blind friendly)

point_scale <- scale_colour_manual(name = NULL, values = point_colours,
                                   drop = FALSE)

line_style <- c("Identity line (y = x)"         = "dashed",
                "LOESS trend (all points)"      = "solid",
                "Zero"                          = "solid",
                "-2 / +2"                       = "dashed",
                "IPRED (individual prediction)" = "solid",
                "PRED (population prediction)"  = "dashed",
                "LOQ (1 ug/L)"                  = "dotted")

line_colour <- c("Identity line (y = x)"         = "grey40",
                 "LOESS trend (all points)"      = "black",
                 "Zero"                          = "grey40",
                 "-2 / +2"                       = "grey60",
                 "IPRED (individual prediction)" = "#0072B2",
                 "PRED (population prediction)"  = "grey40",
                 "LOQ (1 ug/L)"                  = "#D55E00")

# Legend of the lines used in one plot.
# override.aes gives each legend key the same colour as its line.
line_scale <- function(lines) {
  scale_linetype_manual(
    name   = NULL,
    values = line_style[lines],
    breaks = lines,
    guide  = guide_legend(override.aes = list(colour = unname(line_colour[lines])))
  )
}

# Plot elements used several times.
# key_glyph = "path": every line appears as a short horizontal line
# in the legend, whatever its type.
pts <- geom_point(aes(colour = BLQ), alpha = 0.6, size = 1.8)

trend <- geom_smooth(aes(linetype = "LOESS trend (all points)"),
                     method = "loess", formula = y ~ x, se = FALSE,
                     colour = "black", linewidth = 1, key_glyph = "path")

identity <- geom_abline(data = data.frame(slope = 1, intercept = 0),
                        aes(slope = slope, intercept = intercept,
                            linetype = "Identity line (y = x)"),
                        colour = "grey40", key_glyph = "path")

zero <- geom_hline(data = data.frame(y = 0),
                   aes(yintercept = y, linetype = "Zero"),
                   colour = "grey40", key_glyph = "path")

two_sd <- geom_hline(data = data.frame(y = c(-2, 2)),
                     aes(yintercept = y, linetype = "-2 / +2"),
                     colour = "grey60", key_glyph = "path")

# ---------------------------------------------------------------------
# 4. DV vs PRED and DV vs IPRED (linear and log scales)
# ---------------------------------------------------------------------
dv_lines   <- c("Identity line (y = x)", "LOESS trend (all points)")
dv_caption <- paste("Points should be spread evenly around the identity line.",
                    "A LOESS trend away from it shows a systematic bias.")

p_dv_pred <- ggplot(obs, aes(x = PRED, y = DV)) +
  pts + identity + trend + point_scale + line_scale(dv_lines) + by_analyte +
  labs(x = "Population prediction, PRED", y = "Observed, DV",
       title = paste(run_lab, "- Observed vs population prediction"),
       subtitle = data_info, caption = dv_caption)

p_dv_ipred <- ggplot(obs, aes(x = IPRED, y = DV)) +
  pts + identity + trend + point_scale + line_scale(dv_lines) + by_analyte +
  labs(x = "Individual prediction, IPRED", y = "Observed, DV",
       title = paste(run_lab, "- Observed vs individual prediction"),
       subtitle = data_info, caption = dv_caption)

save_plot(p_dv_pred,  "01_DV_vs_PRED")
save_plot(p_dv_ipred, "02_DV_vs_IPRED")

# Log scale: same plots, log axes (all values must be > 0)
save_plot(p_dv_pred + scale_x_log10() + scale_y_log10() +
            labs(title = paste(run_lab, "- Observed vs population prediction (log scale)")),
          "03_DV_vs_PRED_log")
save_plot(p_dv_ipred + scale_x_log10() + scale_y_log10() +
            labs(title = paste(run_lab, "- Observed vs individual prediction (log scale)")),
          "04_DV_vs_IPRED_log")

# ---------------------------------------------------------------------
# 5. Residual plots
#
#    All data method (blq_method = "all"): the reported BLQ values are
#    normal observations in the estimation, so their CWRES, IWRES and
#    NPDE are valid. They stay in every residual plot and summary and
#    are only coloured orange.
#    M3 method (blq_method = "M3"): NONMEM uses the probability of being
#    below the LOQ, not the value, so the residuals of these records have
#    no meaning and are left out (README_gof 3.6).
# ---------------------------------------------------------------------
n_blq <- sum(obs$BLQ == blq_levels[2])                  # number of BLQ records

if (blq_method == "M3") {
  res_obs  <- obs |> filter(BLQ != blq_levels[2])       # residual data set without BLQ
  blq_note <- if (n_blq > 0) paste0(n_blq, " BLQ records (M3) not shown: their residuals have no meaning.") else ""
} else {
  res_obs  <- obs                                       # all data method: keep every record
  blq_note <- if (n_blq > 0) paste0(n_blq, " values below the LOQ (all data method) included, shown in orange.") else ""
}

# Summary of the CWRES, shown under the title:
# expected mean ~0, SD ~1 and about 5 % of values outside -2/+2
cwres_info <- sprintf("CWRES: mean = %.2f, SD = %.2f, %.1f %% outside -2/+2 (about 5 %% expected)",
                      mean(res_obs$CWRES), sd(res_obs$CWRES),
                      100 * mean(abs(res_obs$CWRES) > 2))

res_lines   <- c("Zero", "-2 / +2", "LOESS trend (all points)")
res_caption <- paste("Points should be spread evenly around zero, without trend",
                     "or funnel shape, with about 95 % of them between -2 and +2.",
                     blq_note)

p_cwres_pred <- ggplot(res_obs, aes(x = PRED, y = CWRES)) +
  pts + zero + two_sd + trend + point_scale + line_scale(res_lines) + by_analyte +
  labs(x = "Population prediction, PRED", y = "CWRES",
       title = paste(run_lab, "- CWRES vs population prediction"),
       subtitle = cwres_info, caption = res_caption)

p_cwres_tad <- ggplot(res_obs, aes(x = TAD, y = CWRES)) +
  pts + zero + two_sd + trend + point_scale + line_scale(res_lines) + by_analyte +
  scale_x_continuous(breaks = seq(0, 24, by = 4)) +
  labs(x = "Time after dose, TAD (h)", y = "CWRES",
       title = paste(run_lab, "- CWRES vs time after dose"),
       subtitle = cwres_info, caption = res_caption)

p_iwres_ipred <- ggplot(res_obs, aes(x = IPRED, y = abs(IWRES))) +
  pts + trend + point_scale + line_scale("LOESS trend (all points)") + by_analyte +
  labs(x = "Individual prediction, IPRED", y = "|IWRES|",
       title = paste(run_lab, "- Absolute individual residuals vs IPRED"),
       subtitle = data_info,
       caption = paste("A flat LOESS trend means the residual error model fits",
                       "equally well at low and high concentrations.", blq_note))

save_plot(p_cwres_pred,  "05_CWRES_vs_PRED")
save_plot(p_cwres_tad,   "06_CWRES_vs_TAD")
save_plot(p_iwres_ipred, "07_absIWRES_vs_IPRED")

# ---------------------------------------------------------------------
# 6. Normality of CWRES: QQ-plot and histogram
# ---------------------------------------------------------------------
p_qq <- ggplot(res_obs, aes(sample = CWRES)) +
  stat_qq(alpha = 0.6, colour = "#0072B2") +
  stat_qq_line(linetype = "dashed") + by_analyte +
  labs(x = "Theoretical quantiles (normal distribution)", y = "CWRES quantiles",
       title = paste(run_lab, "- QQ-plot of CWRES"),
       subtitle = cwres_info,
       caption = paste("Points on the dashed line = normally distributed CWRES.", blq_note))

p_hist <- ggplot(res_obs, aes(x = CWRES)) +
  geom_histogram(bins = 30, fill = "#0072B2", colour = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") + by_analyte +
  labs(x = "CWRES", y = "Number of observations",
       title = paste(run_lab, "- Distribution of CWRES"),
       subtitle = cwres_info,
       caption = paste("Expected: symmetric, bell-shaped, centred on 0.", blq_note))

save_plot(p_qq,   "08_CWRES_QQ")
save_plot(p_hist, "09_CWRES_histogram")

# ---------------------------------------------------------------------
# 7. Individual profiles: DV (points), IPRED and PRED (lines) vs TAD
#    16 patients per page. Lines only join the sampling times
#    (no prediction between samples), so they are approximate.
# ---------------------------------------------------------------------
ind_lines   <- c("IPRED (individual prediction)", "PRED (population prediction)")
ind_caption <- paste("Lines only join the sampling times (no prediction between samples).",
                     "Panel title = patient ID.")

# One set of pages per analyte: parent and metabolite have very different
# concentration ranges, so in one panel the parent would be squeezed flat.
# Urine is left out: one cumulative amount per patient is not a profile
# (its fit is shown in plots 01-04 and in fit_by_cyp.R).
blq_ids <- unique(obs$ID[obs$BLQ == blq_levels[2]])
profile_analytes <- intersect(levels(obs$ANALYTE), c("Parent (ug/L)", "Metabolite (ug/L)"))

for (a in profile_analytes) {
  obs_a <- obs |> filter(ANALYTE == a)
  a_tag <- ifelse(startsWith(a, "Parent"), "parent", "metabolite")   # for the file name
  ids   <- sort(unique(obs_a$ID))
  pages <- split(ids, ceiling(seq_along(ids) / 16))                 # groups of 16 IDs

  for (k in seq_along(pages)) {
    d <- obs_a |> filter(ID %in% pages[[k]]) |> arrange(ID, TAD)

    p_ind <- ggplot(d, aes(x = TAD)) +
      geom_line(aes(y = IPRED, linetype = "IPRED (individual prediction)"),
                colour = "#0072B2", key_glyph = "path") +
      geom_line(aes(y = PRED, linetype = "PRED (population prediction)"),
                colour = "grey40", key_glyph = "path") +
      geom_point(aes(y = DV, colour = BLQ), size = 2) +
      point_scale + line_scale(ind_lines) +
      scale_x_continuous(breaks = seq(0, 24, by = 6)) +
      facet_wrap(~ID, ncol = 4, scales = "free_y", labeller = label_both) +
      labs(x = "Time after dose, TAD (h)", y = a,
           title = paste0(run_lab, " - Individual profiles, ", a_tag,
                          " (page ", k, "/", length(pages), ")"),
           caption = ind_caption)

    save_plot(p_ind, sprintf("10_individual_%s_page%02d", a_tag, k), width = 12, height = 11)
  }
}

# Same plot for the patients who have BLQ values only (log scale + LOQ line)
if (length(blq_ids) > 0) {
  p_blq <- obs |>
    filter(ID %in% blq_ids, ANALYTE == "Parent (ug/L)") |>   # BLQ and LOQ 1 ug/L = parent
    arrange(ID, TAD) |>
    ggplot(aes(x = TAD)) +
    geom_line(aes(y = IPRED, linetype = "IPRED (individual prediction)"),
              colour = "#0072B2", key_glyph = "path") +
    geom_line(aes(y = PRED, linetype = "PRED (population prediction)"),
              colour = "grey40", key_glyph = "path") +
    geom_hline(data = data.frame(y = 1),
               aes(yintercept = y, linetype = "LOQ (1 ug/L)"),
               colour = "#D55E00", key_glyph = "path") +
    geom_point(aes(y = DV, colour = BLQ), size = 2) +
    point_scale + line_scale(c(ind_lines, "LOQ (1 ug/L)")) +
    scale_x_continuous(breaks = seq(0, 24, by = 6)) +
    scale_y_log10() +
    facet_wrap(~ID, ncol = 5, labeller = label_both) +
    labs(x = "Time after dose, TAD (h)", y = "Parent concentration (ug/L, log scale)",
         title = paste(run_lab, "- Patients with parent values below the LOQ"),
         subtitle = paste(length(blq_ids), "patients"),
         caption = ind_caption)
  
  save_plot(p_blq, "11_individual_BLQ_patients", width = 13, height = 11)
}

# ---------------------------------------------------------------------
# 8. ETA distributions (one histogram per ETA) + approximate shrinkage
#    Shrinkage = 1 - SD(individual ETAs) / sqrt(OMEGA)
#    OMEGA is read from the .ext file (final estimates line).
# ---------------------------------------------------------------------
eta_names <- grep("^ETA", names(pa), value = TRUE)
eta_info  <- NULL

ext_file <- file.path(runs_dir, paste0("run", run, ".ext"))
if (file.exists(ext_file)) {
  ext_lines <- readLines(ext_file)
  last_tab  <- max(grep("^TABLE NO", ext_lines))        # last $EST step = final estimates
  ext   <- read.table(text = ext_lines[(last_tab + 1):length(ext_lines)],
                      header = TRUE, check.names = FALSE)
  final <- ext[ext$ITERATION == -1000000000, ]          # final estimates line
  
  shrink <- sapply(eta_names, function(e) {
    i     <- sub("ETA", "", e)                           # "ETA1" -> "1"
    omega <- final[[paste0("OMEGA(", i, ",", i, ")")]]   # e.g. OMEGA(1,1)
    100 * (1 - sd(pa[[e]]) / sqrt(omega))
  })
  eta_info <- paste0(eta_names, ": shrinkage ~", round(shrink), " %",
                     collapse = "   ")
}

# ---------------------------------------------------------------------
# 8b. Which parameter belongs to which ETA?
#     For CL = THETA * EXP(ETA1), log(CL) moves one-to-one with ETA1
#     (r = 1 as long as there are no covariates on CL). For each ETA we
#     take the patab column whose log correlates best with it, and only
#     accept it when r > 0.9; otherwise the label shows "?".
# ---------------------------------------------------------------------
par_cols  <- setdiff(names(pa), c("ID", eta_names))
eta_param <- sapply(eta_names, function(e) {
  r <- sapply(par_cols, function(p) {
    x <- pa[[p]]
    if (all(x > 0) && sd(x) > 0) cor(pa[[e]], log(x)) else NA
  })
  if (any(r > 0.9, na.rm = TRUE)) names(which.max(r)) else "?"
})

# Manual labels for ETAs the automatic match cannot find ("?"), e.g. a
# parameter with strong covariate effects or a logit-transformed FPE.
# Check plot 12 once; if a label is "?" or wrong, set it here.
eta_manual <- c(ETA3 = "FPE")   # run30: ETA3 = FPE (logit scale), not found automatically
eta_param[names(eta_manual)] <- eta_manual

# Panel labels such as "ETA1 = CL (shrinkage 0 %)"
eta_lab <- paste0(eta_names, " = ", eta_param)
if (exists("shrink")) eta_lab <- paste0(eta_lab, " (shrinkage ", round(shrink), " %)")
names(eta_lab) <- eta_names

eta_long <- pa |>
  select(ID, all_of(eta_names)) |>
  pivot_longer(-ID, names_to = "ETA", values_to = "value")

p_eta <- ggplot(eta_long, aes(x = value)) +
  geom_histogram(bins = 20, fill = "#0072B2", colour = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~ETA, scales = "free", labeller = as_labeller(eta_lab)) +
  labs(x = "Individual ETA estimate", y = "Number of patients",
       title = paste(run_lab, "- Distribution of the individual ETAs"),
       subtitle = eta_info,
       caption = paste("Expected: centred on 0 and roughly symmetric.",
                       "Shrinkage above 20-30 % makes ETA-based plots less reliable",
                       "(compare with ETASHRINKSD in the .lst)."))

save_plot(p_eta, "12_ETA_distributions")

# ---------------------------------------------------------------------
# 9. ETA vs covariates (README_gof 3.1; lecture 4.2 slides 32-35)
#    An ETA is the part of a parameter the model cannot explain. If it
#    still changes with a covariate, that covariate explains part of the
#    variability -> candidate for the SCM. Once the covariate is in the
#    model, the trend should disappear. Unreliable if shrinkage > 20-30 %.
# ---------------------------------------------------------------------
eta_wide    <- pa |> select(ID, all_of(eta_names))
cov_caption <- paste("Expected without missing covariates: no trend, points around 0.",
                     "Shrinkage above 20-30 % can hide or create trends (see panel labels).")

# 9a. Continuous covariates (cotab): scatter + LOESS, one panel per ETA x covariate
cov_names <- c(BW = "Body weight (kg)", AGE = "Age (years)", ALB = "Albumin (g/L)",
               CREAT = "Creatinine (mg/dL)", EGFR = "eGFR (mL/min)")

cotab_file <- file.path(runs_dir, paste0("cotab", run))
if (file.exists(cotab_file)) {
  co <- read_nm_table("cotab")
  
  eta_cont <- eta_wide |>
    left_join(co |> select(ID, any_of(names(cov_names))), by = "ID") |>
    pivot_longer(all_of(eta_names), names_to = "ETA", values_to = "eta") |>
    pivot_longer(-c(ID, ETA, eta), names_to = "COV", values_to = "value")
  
  p_eta_cont <- ggplot(eta_cont, aes(x = value, y = eta)) +
    geom_point(alpha = 0.6, colour = "#0072B2") +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#D55E00") +
    facet_grid(ETA ~ COV, scales = "free",
               labeller = labeller(ETA = eta_lab, COV = cov_names)) +
    labs(x = "Covariate value", y = "Individual ETA",
         title = paste(run_lab, "- ETA vs continuous covariates"),
         subtitle = "Orange line = LOESS trend",
         caption = cov_caption)
  
  save_plot(p_eta_cont, "13_ETA_vs_continuous_covariates",
            width = 14, height = 3 + 2.5 * length(eta_names))
}

# 9b. Categorical covariates (catab): one boxplot per category, one plot per covariate
catab_file <- file.path(runs_dir, paste0("catab", run))
if (file.exists(catab_file)) {
  ca <- read_nm_table("catab") |>
    mutate(CYP  = factor(CYP,  levels = 0:5,
                         labels = c("AS 0", "AS 0.5", "AS 1", "AS 1.5", "AS 2", "AS 3")),
           ETHN = factor(ETHN, levels = 1:4,
                         labels = c("White", "Black", "Asian", "Other")))
  
  eta_cat <- eta_wide |>
    left_join(ca, by = "ID") |>
    pivot_longer(all_of(eta_names), names_to = "ETA", values_to = "eta")
  
  cat_titles <- c(CYP = "CYP2D6 activity score", ETHN = "Ethnicity")
  
  for (cov in intersect(names(cat_titles), names(ca))) {
    # number of patients per category under each box: small groups are less reliable
    n_per_cat <- table(ca[[cov]])
    x_labels  <- setNames(paste0(names(n_per_cat), "\n(n = ", n_per_cat, ")"), names(n_per_cat))
    
    p_cat <- ggplot(eta_cat, aes(x = .data[[cov]], y = eta)) +
      geom_boxplot(outlier.shape = NA, fill = "grey90") +
      geom_jitter(width = 0.15, height = 0, alpha = 0.6, colour = "#0072B2") +
      geom_hline(yintercept = 0, linetype = "dashed") +
      scale_x_discrete(labels = x_labels, drop = FALSE) +
      facet_wrap(~ETA, scales = "free_y", labeller = as_labeller(eta_lab)) +
      labs(x = cat_titles[[cov]], y = "Individual ETA",
           title = paste(run_lab, "- ETA vs", cat_titles[[cov]]),
           caption = cov_caption)
    
    save_plot(p_cat, paste0("14_ETA_vs_", cov), width = 11, height = 6)
  }
}

# ---------------------------------------------------------------------
# 10. Correlation between ETAs (README_gof 3.3; lecture 4.2 slides 53-55)
#     The usual diagonal $OMEGA assumes the ETAs are independent (r = 0).
#     A clear trend with low shrinkage -> test an $OMEGA BLOCK or look
#     for a covariate that affects both parameters.
#     NB: this is NOT the correlation between parameter ESTIMATES in the
#     .cor file (lecture 4.4 slide 15): that one is about identifiability.
# ---------------------------------------------------------------------
if (length(eta_names) >= 2) {
  eta_pairs <- bind_rows(lapply(combn(eta_names, 2, simplify = FALSE), function(pr) {
    data.frame(x = pa[[pr[1]]], y = pa[[pr[2]]],
               pair = sprintf("%s (%s) vs %s (%s): r = %.2f",
                              pr[1], eta_param[[pr[1]]], pr[2], eta_param[[pr[2]]],
                              cor(pa[[pr[1]]], pa[[pr[2]]])))
  }))
  
  p_eta_pairs <- ggplot(eta_pairs, aes(x = x, y = y)) +
    geom_point(alpha = 0.6, colour = "#0072B2") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#D55E00") +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    facet_wrap(~pair, scales = "free") +
    labs(x = "First ETA of the pair", y = "Second ETA of the pair",
         title = paste(run_lab, "- Correlation between ETAs"),
         subtitle = "Diagonal $OMEGA assumes r = 0 for every pair",
         caption = paste("A clear trend (low shrinkage) -> test an $OMEGA BLOCK or a shared covariate.",
                         "Not the same as the correlation between estimates in the .cor file."))
  
  save_plot(p_eta_pairs, "15_ETA_correlations", width = 10, height = 7)
}

# ---------------------------------------------------------------------
# 11. NPDE (README_gof 3.4; lecture 4.3 slides 82-88)
#     Same reading as the CWRES plots, but computed by simulation instead
#     of a linear approximation. Expected: N(0, 1), no trend.
#     BLQ records are kept or left out as in section 5 (blq_method).
# ---------------------------------------------------------------------
if ("NPDE" %in% names(res_obs)) {
  npde_info <- sprintf("NPDE: mean = %.2f, SD = %.2f, %.1f %% outside -2/+2 (about 5 %% expected)",
                       mean(res_obs$NPDE), sd(res_obs$NPDE),
                       100 * mean(abs(res_obs$NPDE) > 2))
  
  p_npde_pred <- ggplot(res_obs, aes(x = PRED, y = NPDE)) +
    pts + zero + two_sd + trend + point_scale + line_scale(res_lines) + by_analyte +
    labs(x = "Population prediction, PRED", y = "NPDE",
         title = paste(run_lab, "- NPDE vs population prediction"),
         subtitle = npde_info, caption = res_caption)
  
  p_npde_tad <- ggplot(res_obs, aes(x = TAD, y = NPDE)) +
    pts + zero + two_sd + trend + point_scale + line_scale(res_lines) + by_analyte +
    scale_x_continuous(breaks = seq(0, 24, by = 4)) +
    labs(x = "Time after dose, TAD (h)", y = "NPDE",
         title = paste(run_lab, "- NPDE vs time after dose"),
         subtitle = npde_info, caption = res_caption)
  
  p_npde_qq <- ggplot(res_obs, aes(sample = NPDE)) +
    stat_qq(alpha = 0.6, colour = "#0072B2") +
    stat_qq_line(linetype = "dashed") + by_analyte +
    labs(x = "Theoretical quantiles (normal distribution)", y = "NPDE quantiles",
         title = paste(run_lab, "- QQ-plot of NPDE"),
         subtitle = npde_info,
         caption = paste("Points on the dashed line = NPDE follow N(0, 1).", blq_note))
  
  save_plot(p_npde_pred, "16_NPDE_vs_PRED")
  save_plot(p_npde_tad,  "17_NPDE_vs_TAD")
  save_plot(p_npde_qq,   "18_NPDE_QQ")
  
  # Formal tests per analyte (lecture 4.3 slide 84):
  #   mean = 0 (t-test), variance = 1 (chi-square test), normality (Shapiro-Wilk).
  #   With hundreds of observations even small deviations give p < 0.05,
  #   so read them together with the plots.
  npde_tests <- res_obs |>
    group_by(ANALYTE) |>
    summarise(n          = n(),
              mean       = mean(NPDE),
              variance   = var(NPDE),
              p_mean     = t.test(NPDE, mu = 0)$p.value,
              p_variance = 2 * min(pchisq((n - 1) * variance, n - 1),
                                   1 - pchisq((n - 1) * variance, n - 1)),
              p_normal   = if (n >= 3 && n <= 5000) shapiro.test(NPDE)$p.value else NA,
              .groups    = "drop")
  print(npde_tests)
  write.csv(npde_tests, file.path(out_dir, "18_NPDE_tests.csv"), row.names = FALSE)
}

cat("Plots saved in:", out_dir, "\n")

# =====================================================================
# Fit per analyte and CYP2D6 group (DV / IPRED)
# Is the urine over-prediction in AS 3 specific to urine, or does the
# same group also misfit parent or metabolite?
# run30 uses the all data method: values below the LOQ are
# normal observations and stay in this table (no BLQ filter).
# =====================================================================
pacman::p_load(dplyr, ggplot2)

run      <- "30"
runs_dir <- "runs"
out_dir  <- file.path("figures", paste0("run", run))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_nm_table <- function(prefix) {
  read.table(file.path(runs_dir, paste0(prefix, run)), skip = 1, header = TRUE)
}

obs <- read_nm_table("sdtab") |>
  filter(MDV == 0, FLAG %in% 1:3) |>
  left_join(read_nm_table("catab") |> select(ID, CYP), by = "ID") |>
  mutate(ANALYTE = factor(FLAG, levels = 1:3, labels = c("Parent", "Metabolite", "Urine")),
         AS      = factor(CYP, levels = 0:5,
                          labels = c("AS 0", "AS 0.5", "AS 1", "AS 1.5", "AS 2", "AS 3")),
         ratio   = DV / IPRED)                        # 1 = perfect individual fit

# Median DV/IPRED per analyte and CYP2D6 group (< 1 = model over-predicts)
fit_tab <- obs |>
  group_by(ANALYTE, AS) |>
  summarise(n = n(), n_patients = n_distinct(ID),
            median_ratio = round(median(ratio), 2),
            q25 = round(quantile(ratio, 0.25), 2), q75 = round(quantile(ratio, 0.75), 2),
            .groups = "drop")
print(as.data.frame(fit_tab), row.names = FALSE)
write.csv(fit_tab, file.path(out_dir, "fit_by_cyp.csv"), row.names = FALSE)

p_fit <- ggplot(obs, aes(x = AS, y = ratio)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(width = 0.15, height = 0, alpha = 0.5, colour = "#0072B2") +
  scale_y_log10() +
  facet_wrap(~ANALYTE, scales = "free_y") +
  theme_bw(base_size = 12) +
  labs(x = "CYP2D6 activity score", y = "DV / IPRED (log scale)",
       title = paste0("run", run, " - Individual fit per analyte and CYP2D6 group"),
       caption = "Below 1 = model over-predicts; above 1 = under-predicts. Values below the LOQ included (all data method).")
ggsave(file.path(out_dir, "fit_by_cyp.png"), p_fit, width = 11, height = 5, dpi = 150)

# Median eGFR by CYP2D6 group: do AS 3 patients really have better kidney function?
egfr_check <- read_nm_table("cotab") |>                       # leest cotab30 (bevat EGFR)
  left_join(read_nm_table("catab") |> select(ID, CYP), by = "ID") |>  # voegt CYP-groep toe
  group_by(CYP) |>                                            # per activity-score-groep
  summarise(n = n(), median_eGFR = round(median(EGFR)))       # aantal patienten + mediane eGFR
print(egfr_check)
