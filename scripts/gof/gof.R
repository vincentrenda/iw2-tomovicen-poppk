# =====================================================================
# IW2 - Tomovicen : goodness-of-fit (GOF) plots for one NONMEM run
#
# How to use:
#   1. Open the R project at the root of the repository
#      (folders runs/, data/, figures/ next to each other).
#   2. Change the run number below.
#   3. Run the whole script: plots are saved in figures/runXX/.
#
# Observation plots are split by analyte (one panel per analyte, from
# the FLAG column): parent only up to run10, parent + metabolite from
# run11, urine later. With the parent only, each plot has one panel,
# so the script also works on the early runs.
#
# Provisional script (phase 1): the GOF team member will turn it into
# the reference version for the report.
# =====================================================================

pacman::p_load(dplyr, tidyr, ggplot2)

# ---------------------------------------------------------------------
# 0. Settings: the only line to change from one run to another
# ---------------------------------------------------------------------
run <- "11"  # only line to change: the rest of the script adapts to the chosen run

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

# Analyte of each observation, from the FLAG column (see the data dictionary).
# The unit is written in the label, because it differs between analytes.
# If FLAG is missing from sdtab, all observations are treated as parent.
if (!"FLAG" %in% names(obs)) obs$FLAG <- 1

obs <- obs |>
  mutate(ANALYTE = factor(FLAG, levels = 1:4,
                          labels = c("Parent (ug/L)", "Metabolite (ug/L)",
                                     "Urine (ug)", "Tumour size (mm)")),
         ANALYTE = droplevels(ANALYTE))     # keep only the analytes of this run

n_analytes <- nlevels(obs$ANALYTE)           # number of panels in the plots

# One panel per analyte, each with its own axes ("free" scales),
# because parent and metabolite do not have the same concentration range
by_analyte <- facet_wrap(~ANALYTE, scales = "free")

# Wider plots when there are several panels side by side
plot_width  <- if (n_analytes > 1) 13 else 9
plot_height <- if (n_analytes > 1) 6.5 else 7

# Short description of the data, shown under the title of several plots:
# number of observations and of BLQ values for each analyte
info_by_analyte <- obs |>
  group_by(ANALYTE) |>
  summarise(n_obs = n(),
            n_blq = sum(BLQ == blq_levels[2]))

data_info <- paste0(length(unique(obs$ID)), " patients - ",
                    paste0(info_by_analyte$ANALYTE, ": ",
                           info_by_analyte$n_obs, " observations (",
                           info_by_analyte$n_blq, " below LOQ)",
                           collapse = "; "))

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
# 4. DV vs PRED and DV vs IPRED (linear and log scales), one panel per analyte
#    The unit of each panel is given in the panel title (ANALYTE label).
# ---------------------------------------------------------------------
dv_lines   <- c("Identity line (y = x)", "LOESS trend (all points)")
dv_caption <- paste("Points should be spread evenly around the identity line.",
                    "A LOESS trend away from it shows a systematic bias.")

p_dv_pred <- ggplot(obs, aes(x = PRED, y = DV)) +
  pts + identity + trend + by_analyte + point_scale + line_scale(dv_lines) +
  labs(x = "Population prediction, PRED", y = "Observed, DV",
       title = paste(run_lab, "- Observed vs population prediction"),
       subtitle = data_info, caption = dv_caption)

p_dv_ipred <- ggplot(obs, aes(x = IPRED, y = DV)) +
  pts + identity + trend + by_analyte + point_scale + line_scale(dv_lines) +
  labs(x = "Individual prediction, IPRED", y = "Observed, DV",
       title = paste(run_lab, "- Observed vs individual prediction"),
       subtitle = data_info, caption = dv_caption)

save_plot(p_dv_pred,  "01_DV_vs_PRED",  width = plot_width, height = plot_height)
save_plot(p_dv_ipred, "02_DV_vs_IPRED", width = plot_width, height = plot_height)

# Log scale: same plots, log axes (all values must be > 0)
save_plot(p_dv_pred + scale_x_log10() + scale_y_log10() +
            labs(title = paste(run_lab, "- Observed vs population prediction (log scale)")),
          "03_DV_vs_PRED_log", width = plot_width, height = plot_height)
save_plot(p_dv_ipred + scale_x_log10() + scale_y_log10() +
            labs(title = paste(run_lab, "- Observed vs individual prediction (log scale)")),
          "04_DV_vs_IPRED_log", width = plot_width, height = plot_height)

# ---------------------------------------------------------------------
# 5. Residual plots, one panel per analyte
# ---------------------------------------------------------------------
# Summary of the CWRES for each analyte, shown under the title:
# expected mean ~0, SD ~1 and about 5 % of values outside -2/+2
cwres_stats <- obs |>
  group_by(ANALYTE) |>
  summarise(mean_cw = mean(CWRES),
            sd_cw   = sd(CWRES),
            out_cw  = 100 * mean(abs(CWRES) > 2))   # % of |CWRES| > 2

cwres_info <- paste0(cwres_stats$ANALYTE, " - CWRES: mean = ",
                     sprintf("%.2f", cwres_stats$mean_cw), ", SD = ",
                     sprintf("%.2f", cwres_stats$sd_cw), ", ",
                     sprintf("%.1f", cwres_stats$out_cw),
                     " % outside -2/+2 (about 5 % expected)",
                     collapse = "\n")                # one line per analyte

res_lines   <- c("Zero", "-2 / +2", "LOESS trend (all points)")
res_caption <- paste("Points should be spread evenly around zero, without trend",
                     "or funnel shape, with about 95 % of them between -2 and +2.")

p_cwres_pred <- ggplot(obs, aes(x = PRED, y = CWRES)) +
  pts + zero + two_sd + trend + by_analyte + point_scale + line_scale(res_lines) +
  labs(x = "Population prediction, PRED", y = "CWRES",
       title = paste(run_lab, "- CWRES vs population prediction"),
       subtitle = cwres_info, caption = res_caption)

p_cwres_tad <- ggplot(obs, aes(x = TAD, y = CWRES)) +
  pts + zero + two_sd + trend + by_analyte + point_scale + line_scale(res_lines) +
  scale_x_continuous(breaks = seq(0, 24, by = 4)) +
  labs(x = "Time after dose, TAD (h)", y = "CWRES",
       title = paste(run_lab, "- CWRES vs time after dose"),
       subtitle = cwres_info, caption = res_caption)

p_iwres_ipred <- ggplot(obs, aes(x = IPRED, y = abs(IWRES))) +
  pts + trend + by_analyte + point_scale + line_scale("LOESS trend (all points)") +
  labs(x = "Individual prediction, IPRED", y = "|IWRES|",
       title = paste(run_lab, "- Absolute individual residuals vs IPRED"),
       subtitle = data_info,
       caption = paste("A flat LOESS trend means the residual error model fits",
                       "equally well at low and high concentrations."))

save_plot(p_cwres_pred,  "05_CWRES_vs_PRED",     width = plot_width, height = plot_height)
save_plot(p_cwres_tad,   "06_CWRES_vs_TAD",      width = plot_width, height = plot_height)
save_plot(p_iwres_ipred, "07_absIWRES_vs_IPRED", width = plot_width, height = plot_height)

# ---------------------------------------------------------------------
# 6. Normality of CWRES: QQ-plot and histogram, one panel per analyte
# ---------------------------------------------------------------------
p_qq <- ggplot(obs, aes(sample = CWRES)) +
  stat_qq(alpha = 0.6, colour = "#0072B2") +
  stat_qq_line(linetype = "dashed") +
  by_analyte +
  labs(x = "Theoretical quantiles (normal distribution)", y = "CWRES quantiles",
       title = paste(run_lab, "- QQ-plot of CWRES"),
       subtitle = cwres_info,
       caption = "Points on the dashed line = normally distributed CWRES.")

p_hist <- ggplot(obs, aes(x = CWRES)) +
  geom_histogram(bins = 30, fill = "#0072B2", colour = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  by_analyte +
  labs(x = "CWRES", y = "Number of observations",
       title = paste(run_lab, "- Distribution of CWRES"),
       subtitle = cwres_info,
       caption = "Expected: symmetric, bell-shaped, centred on 0.")

save_plot(p_qq,   "08_CWRES_QQ",        width = plot_width, height = plot_height)
save_plot(p_hist, "09_CWRES_histogram", width = plot_width, height = plot_height)

# ---------------------------------------------------------------------
# 7. Individual profiles: DV (points), IPRED and PRED (lines) vs TAD
#    One series of pages per concentration analyte (parent, metabolite),
#    16 patients per page. Urine (one value per patient) is not plotted here.
#    Lines only join the sampling times (no prediction between samples),
#    so they are approximate.
# ---------------------------------------------------------------------
ind_lines   <- c("IPRED (individual prediction)", "PRED (population prediction)")
ind_caption <- paste("Lines only join the sampling times (no prediction between samples).",
                     "Panel title = patient ID.")

# Short name of each analyte, used in the file names of the pages
file_tags <- c("Parent (ug/L)" = "parent", "Metabolite (ug/L)" = "metabolite")
conc_analytes <- intersect(levels(obs$ANALYTE), names(file_tags))

for (a in conc_analytes) {
  obs_a <- obs |> filter(ANALYTE == a)                   # one analyte only
  ids   <- sort(unique(obs_a$ID))
  pages <- split(ids, ceiling(seq_along(ids) / 16))      # groups of 16 IDs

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
           title = paste0(run_lab, " - ", a, ": individual profiles (page ",
                          k, "/", length(pages), ")"),
           caption = ind_caption)

    save_plot(p_ind, sprintf("10_individual_%s_page%02d", file_tags[[a]], k),
              width = 12, height = 11)
  }
}

# Patients with parent values below the LOQ (log scale + LOQ line at 1 ug/L).
# Parent only: the LOQ line is the parent LOQ (no metabolite value is below its LOQ).
obs_parent <- obs |> filter(ANALYTE == "Parent (ug/L)")
blq_ids    <- unique(obs_parent$ID[obs_parent$BLQ == blq_levels[2]])

if (length(blq_ids) > 0) {
  p_blq <- obs_parent |>
    filter(ID %in% blq_ids) |>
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
  ext   <- read.table(ext_file, skip = 1, header = TRUE, check.names = FALSE)
  final <- ext[ext$ITERATION == -1000000000, ]          # final estimates line

  shrink <- sapply(eta_names, function(e) {
    i     <- sub("ETA", "", e)                           # "ETA1" -> "1"
    omega <- final[[paste0("OMEGA(", i, ",", i, ")")]]   # e.g. OMEGA(1,1)
    100 * (1 - sd(pa[[e]]) / sqrt(omega))
  })
  eta_info <- paste0(eta_names, ": shrinkage ~", round(shrink), " %",
                     collapse = "   ")
}

eta_long <- pa |>
  select(ID, all_of(eta_names)) |>
  pivot_longer(-ID, names_to = "ETA", values_to = "value")

p_eta <- ggplot(eta_long, aes(x = value)) +
  geom_histogram(bins = 20, fill = "#0072B2", colour = "white") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_wrap(~ETA, scales = "free") +
  labs(x = "Individual ETA estimate", y = "Number of patients",
       title = paste(run_lab, "- Distribution of the individual ETAs"),
       subtitle = eta_info,
       caption = paste("Expected: centred on 0 and roughly symmetric.",
                       "Shrinkage above 20-30 % makes ETA-based plots less reliable",
                       "(compare with ETASHRINKSD in the .lst)."))

save_plot(p_eta, "12_ETA_distributions")

cat("Plots saved in:", out_dir, "\n")
