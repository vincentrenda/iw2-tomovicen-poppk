# =============================================================================
# plot_theme.R — Shared plot style for all project figures
# -----------------------------------------------------------------------------
# Sourced by 01_explore.R and 03_gof.R so every figure looks the same:
# theme_test(), thin lines, clear labels, colour-blind-safe colours, 300 dpi.
# =============================================================================

library(ggplot2)
library(scales)

LW      <- 0.3     # default thin line width
LW_FIT  <- 0.6     # smoother / reference fits, slightly heavier so they read
COL_IND <- "grey55"                 # individual profiles
COL_FIT <- "#0072B2"                # smoothers / IPRED (Okabe-Ito blue)
COL_LOQ <- "#D55E00"                # LOQ line + BLQ points (Okabe-Ito vermilion)
COL_PT  <- "grey15"

theme_set(
  theme_test(base_size = 12) +
    theme(
      plot.title       = element_text(face = "bold", size = rel(1.05)),
      plot.subtitle    = element_text(colour = "grey30", size = rel(0.85)),
      plot.caption     = element_text(colour = "grey40", size = rel(0.75), hjust = 0),
      axis.title       = element_text(size = rel(0.95)),
      axis.text        = element_text(colour = "black", size = rel(0.85)),
      axis.ticks       = element_line(linewidth = LW),
      panel.border     = element_rect(fill = NA, colour = "black", linewidth = 0.4),
      strip.background = element_rect(fill = "grey92", colour = "black", linewidth = 0.4),
      strip.text       = element_text(face = "bold", size = rel(0.85)),
      strip.placement  = "outside",
      legend.position  = "bottom",
      legend.title     = element_text(size = rel(0.85)),
      legend.text      = element_text(size = rel(0.8)),
      legend.key       = element_rect(fill = NA, colour = NA),
      plot.tag         = element_text(face = "bold")
    )
)

# Log-axis helpers: plain numbers (0.01, 1, 100) instead of 1e+02, with minor ticks.
# Each break is formatted on its own so small values never round to "0".
plain_num <- function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else
  format(v, scientific = FALSE, drop0trailing = TRUE, trim = TRUE), character(1))
log_y  <- function(...) scale_y_log10(labels = plain_num, ...)
log_x  <- function(...) scale_x_log10(labels = plain_num, ...)
logtks <- function(sides = "l") annotation_logticks(sides = sides, linewidth = 0.2,
                                                    short = unit(0.05, "cm"),
                                                    mid = unit(0.1, "cm"),
                                                    long = unit(0.15, "cm"))

save_fig <- function(file, plot, width, height) {
  ggsave(file, plot, width = width, height = height, dpi = 300, bg = "white")
}
