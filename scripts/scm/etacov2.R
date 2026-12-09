# ETA vs covariate plots (SCM preparation and final model check) - Selma
# Run from the repository root (open iw2-tomovicen-poppk.Rproj).
# Change `run` AND `eta_labels` below: the ETA numbering changed in run26.
# Used on run21 (base model), run26 (base model of the SCM) and run30 (final model).

pacman::p_load(tidyverse, patchwork)

run <- 21

# ETA names of the run (copy the right line):
# run20 to run25: c(ETA1 = "ETA V", ETA2 = "ETA CLM", ETA3 = "ETA VM", ETA4 = "ETA FPE (logit)", ETA5 = "ETA CLR")
# run26 to run31: c(ETA1 = "ETA V (and VM)", ETA2 = "ETA CLM", ETA3 = "ETA FPE (logit)", ETA4 = "ETA CLR")
eta_labels <- c(ETA1 = "ETA V", ETA2 = "ETA CLM", ETA3 = "ETA VM",
                ETA4 = "ETA FPE (logit)", ETA5 = "ETA CLR")

tab_dir <- "runs"
out_dir <- "results/scm/eta_vs_covariates"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_nm <- function(name) {
  f <- file.path(tab_dir, paste0(name, run))
  if (!file.exists(f)) f <- paste0(f, ".txt")
  read.table(f, skip = 1, header = TRUE)
}


pa <- read_nm("patab")
co <- read_nm("cotab")
ca <- read_nm("catab")

# Safety check: stops if eta_labels does not match the number of ETAs of the run
stopifnot(length(eta_labels) == sum(startsWith(names(pa), "ETA")))

cont_covs  <- c("BW", "AGE", "ALB", "CREAT", "EGFR")

d <- pa |>
  select(ID, starts_with("ETA")) |>
  left_join(co, by = "ID") |>
  left_join(ca, by = "ID") |>
  mutate(CYP  = factor(CYP,  levels = 1:5, labels = c("0.5", "1", "1.5", "2", "3")),
         ETHN = factor(ETHN, levels = 1:4, labels = c("White", "Black", "Asian", "Other")))

eta_long <- d |>
  pivot_longer(starts_with("ETA"), names_to = "ETA", values_to = "eta") |>
  mutate(ETA = factor(eta_labels[ETA], levels = eta_labels))

# Continuous covariates ---------------------------------------------------------
cont <- eta_long |>
  pivot_longer(all_of(cont_covs), names_to = "COV", values_to = "cov") |>
  mutate(COV = factor(COV, levels = cont_covs))

rho <- cont |>
  group_by(ETA, COV) |>
  summarise(rho = cor(eta, cov, method = "spearman"), .groups = "drop") |>
  mutate(lab = sprintf("rho = %.2f", rho))

p_cont <- ggplot(cont, aes(cov, eta)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red", linewidth = 0.7) +
  geom_text(data = rho, aes(x = -Inf, y = Inf, label = lab),
            hjust = -0.1, vjust = 1.4, size = 2.8, inherit.aes = FALSE) +
  facet_grid(ETA ~ COV, scales = "free") +
  labs(x = "Covariate value", y = "ETA (EBE)",
       title = paste0("ETA vs continuous covariates, run", run)) +
  theme_bw()

# Categorical covariates --------------------------------------------------------
box_plot <- function(var, xlab) {
  ggplot(eta_long, aes(.data[[var]], eta)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.5, size = 1) +
    facet_wrap(~ETA, nrow = 1, scales = "free_y") +
    labs(x = xlab, y = "ETA (EBE)") +
    theme_bw()
}

p_cat <- box_plot("CYP", "CYP2D6 activity score") /
  box_plot("ETHN", "Ethnicity") +
  plot_annotation(title = paste0("ETA vs categorical covariates, run", run))

# Output ------------------------------------------------------------------------
ggsave(file.path(out_dir, paste0("eta_vs_cont_run", run, ".png")), p_cont, width = 12, height = 10, dpi = 300)
ggsave(file.path(out_dir, paste0("eta_vs_cat_run",  run, ".png")), p_cat,  width = 12, height = 7,  dpi = 300)

rho |>
  select(ETA, COV, rho) |>
  pivot_wider(names_from = ETA, values_from = rho) |>
  mutate(across(where(is.numeric), \(x) round(x, 2))) |>
  write_csv(file.path(out_dir, paste0("eta_cov_spearman_run", run, ".csv")))

p_cont
p_cat
