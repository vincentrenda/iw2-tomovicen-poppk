# Run30 visual predictive checks (VPC and pcVPC).
# Rscript VPC_Tom.R <repo> <output-folder> [replicates=1000] [seed=3026]
# RStudio: set the working directory to the repo root, then source this file.
# Dependencies: install.packages(c("expm", "ggplot2"))

library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
repo <- if (length(args) >= 1L) args[1] else "."
out <- if (length(args) >= 2L) args[2] else file.path(repo, "results", "vpc")
nrep <- if (length(args) >= 3L) as.integer(args[3]) else 1000L
seed <- if (length(args) >= 4L) as.integer(args[4]) else 3026L
stopifnot(nrep >= 20L, is.finite(seed))
set.seed(seed)

# Read the final parameter row, including the fixed urine residual variance.
read_nm <- function(name) {
  read.table(file.path(repo, "latest", name), skip = 1, header = TRUE,
             check.names = FALSE)
}
ext <- read_nm("run30.ext")
fit <- ext[ext$ITERATION == -1000000000, ]
stopifnot(nrow(fit) == 1L, abs(fit$OBJ - 3665.443) < 0.02)
theta <- as.numeric(fit[1, paste0("THETA", 1:16)])

cov_mat <- function(name, n) {
  mat <- matrix(0, n, n)
  for (i in seq_len(n)) {
    for (j in seq_len(i)) {
      mat[i, j] <- mat[j, i] <- fit[[sprintf("%s(%d,%d)", name, i, j)]]
    }
  }
  mat
}
omega <- chol(cov_mat("OMEGA", 4))
sigma <- chol(cov_mat("SIGMA", 3))

# Keep the records used by run30, including measured parent values flagged BLQ.
# Verify the dosing/reset sequence before using the study-specific solver.
dat <- read.csv(file.path(repo, "data", "IW2_NONMEM.csv"))
dat <- subset(dat, FLAG != 4)
obs <- subset(dat, EVID == 0 & MDV == 0)
obs$t <- obs$TIME - 2400
ids <- unique(obs$ID)
rows <- split(seq_len(nrow(obs)), factor(obs$ID, levels = ids))
for (id in ids) {
  d <- dat[dat$ID == id, ]
  ev <- d[d$EVID != 0, ]
  stopifnot(all(diff(d$TIME) >= 0), length(unique(d$CYP)) == 1L,
            identical(as.integer(ev$EVID), c(1L, 2L, 2L, 1L)),
            all(ev$TIME == c(0, 2400, 2400, 2400)),
            all(ev$CMT == c(1, -4, 4, 1)),
            all(ev$ADDL == c(99, 0, 0, 0)), all(ev$II == c(24, 0, 0, 0)),
            all(ev$AMT == c(1000, 0, 0, 1000)),
            all(which(d$EVID == 0 & d$TIME == 2400) < which(d$CMT == -4)))
}
cyp <- vapply(rows, function(i) obs$CYP[i[1]], numeric(1))
stopifnot(all(cyp %in% 1:5), all(obs$CMT %in% 2:4),
          all(obs$t >= 0 & obs$t <= 24), all(obs$t[obs$CMT == 4] > 0),
          all(is.finite(obs$DV)))

# Predict one subject with the same four compartments as run30.
# Multiplying the amounts by expm(rate * hours) advances them without a dose.
predict_id <- function(t, cmt, cyp, eta) {
  clnr <- theta[c(1, 14, 15, 16, 8)[cyp]]
  v <- theta[2] * exp(eta[1])
  ka <- theta[3]
  clm <- theta[4] * exp(eta[2])
  vm <- theta[5] * exp(theta[13] * eta[1])
  fpe <- plogis(qlogis(theta[c(6, 9, 10, 11, 12)[cyp]]) + eta[3])
  clr <- theta[7] * exp(eta[4])
  k23 <- clnr / v
  k24 <- clr / v

  # Rows and columns follow depot, parent, metabolite and urine.
  rate <- rbind(c(-ka, 0, 0, 0),
                c(ka * (1 - fpe), -k23 - k24, 0, 0),
                c(ka * fpe, k23, -clm / vm, 0),
                c(0, k24, 0, 0))
  dose <- c(1000, 0, 0, 0)

  # Give 100 daily doses. Only the first three compartments carry over
  # into the visit because the urine compartment is emptied at 2400 h.
  step <- expm::expm(rate[1:3, 1:3] * 24)
  pre <- c(0, 0, 0)
  for (day in 1:100) {
    pre <- drop(step %*% (pre + dose[1:3]))
  }
  pre <- c(pre, 0)
  after_dose <- pre + dose

  # Parent and metabolite often share a sampling time. Solve each time once.
  times <- unique(t)
  amounts <- matrix(0, nrow = 4, ncol = length(times))
  for (j in seq_along(times)) {
    if (times[j] == 0) {
      amounts[, j] <- pre
    } else {
      amounts[, j] <- expm::expm(rate * times[j]) %*% after_dose
    }
  }
  amounts[cbind(cmt, match(t, times))] / c(1, v, vm, 1)[cmt]
}

predict_all <- function(eta) {
  pred <- numeric(nrow(obs))
  for (j in seq_along(rows)) {
    i <- rows[[j]]
    pred[i] <- predict_id(obs$t[i], obs$CMT[i], cyp[j], eta[j, ])
  }
  pred
}

# Check row alignment and reproduce NONMEM PRED and IPRED before simulating.
sd <- subset(read_nm("sdtab30"), EVID == 0 & MDV == 0)
pa <- read_nm("patab30")
stopifnot(nrow(sd) == nrow(obs), all(sd$ID == obs$ID),
          all(sd$CMT == obs$CMT), max(abs(sd$TIME - obs$TIME)) <= 0.051,
          max(abs(sd$DV - obs$DV) / pmax(1, abs(obs$DV))) < 0.001)
eta_nm <- as.matrix(pa[match(ids, pa$ID), paste0("ETA", 1:4)])
pred <- predict_all(matrix(0, length(ids), 4))
ipred <- predict_all(eta_nm)
check <- function(x, y) max(abs(x - y) / pmax(abs(y), 1e-6))
err <- c(PRED = check(pred, sd$PRED), IPRED = check(ipred, sd$IPRED))
stopifnot(all(is.finite(err)), all(err < 0.001), all(pred > 0))
print(err)

# One new correlated ETA vector per subject and replicate. One residual
# draw per observation, using the proportional variance for its analyte.
sim <- replicate(nrep, {
  eta <- matrix(rnorm(length(ids) * 4), ncol = 4) %*% omega
  eps <- matrix(rnorm(nrow(obs) * 3), ncol = 3) %*% sigma
  predict_all(eta) * (1 + eps[cbind(seq_len(nrow(obs)), obs$CMT - 1L)])
})
stopifnot(all(is.finite(sim)))

dir.create(out, recursive = TRUE, showWarnings = FALSE)
labels <- c("Parent (µg/L)", "Metabolite (µg/L)", "Urine (µg)")
obs$analyte <- factor(labels[obs$CMT - 1L], levels = labels)
obs$score <- factor(c(0.5, 1, 1.5, 2, 3)[obs$CYP])
obs$bin <- cut(obs$t, c(-Inf, 0, 4, 8, 12, 18, 24),
               labels = c("Pre", "0–4", "4–8", "8–12", "12–18", "18–24"))
# Urine has one collection per patient. Pool it into three eight-hour windows.
urine <- obs$CMT == 4
obs$bin <- as.character(obs$bin)
obs$bin[urine] <- as.character(cut(obs$t[urine], c(0, 8, 16, 24),
                                   labels = c("0–8", "8–16", "16–24")))
obs$bin_as <- cut(obs$t, c(-Inf, 0, 4, 12, 24),
                  labels = c("Pre", "0–4", "4–12", "12–24"))

# Calculate each percentile within each replicate, then take the
# 2.5th, 50th and 97.5th percentiles across those replicate statistics.
summarize <- function(groups, x, probs, correction = rep(1, nrow(obs)), blq = FALSE) {
  pieces <- lapply(groups, function(i) {
    y <- obs$DV[i] * correction[i]
    s <- sim[i, , drop = FALSE] * correction[i]
    n <- length(i)
    if (blq) {
      observed <- mean(obs$BLQ[i] == 1)
      qsim <- colMeans(s < obs$LOQ[i])
    } else {
      observed <- quantile(y, probs, names = FALSE)
      qsim <- apply(s, 2, quantile, probs = probs, names = FALSE)
    }
    if (length(probs) == 1L) qsim <- matrix(qsim, nrow = 1)
    band <- apply(qsim, 1, quantile, probs = c(.025, .5, .975), names = FALSE)
    data.frame(analyte = obs$analyte[i[1]], score = if (length(unique(obs$score[i])) == 1L)
                 as.character(obs$score[i[1]]) else "All",
               bin = x[i[1]], n = n, patients = length(unique(obs$ID[i])),
               percentile = if (blq) "BLQ" else paste0(100 * probs, "th"),
               observed = observed, low = band[1, ], sim_median = band[2, ],
               high = band[3, ])
  })
  do.call(rbind, pieces)
}

# Match the reference figures with observed lines and shaded simulation bands.
# Use the centre of each post-dose bin for the summary and actual times for DV.
vpc_theme <- theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"),
        plot.caption = element_text(hjust = 0),
        legend.position = "bottom")

save_plot <- function(plot, tab, name, width, height) {
  ggsave(file.path(out, paste0(name, ".png")), plot, width = width,
         height = height, dpi = 300, bg = "white")
  write.csv(tab, file.path(out, paste0(name, ".csv")), row.names = FALSE)
}

plot_time <- function(tab, centres, title, ylab, points, ticks = c(0, 4, 8, 12, 18, 24)) {
  tab$x <- centres[as.character(tab$bin)]
  pre <- subset(tab, bin == "Pre")
  post <- subset(tab, bin != "Pre")
  colours <- c("10th" = "#315C84", "50th" = "#A62121", "90th" = "#315C84")
  ggplot(tab, aes(x, group = percentile)) +
    geom_ribbon(data = post, aes(ymin = low, ymax = high, fill = percentile),
                alpha = 0.22, colour = NA) +
    geom_point(data = points, aes(t, value), inherit.aes = FALSE,
               colour = "grey30", alpha = 0.22, size = 0.8) +
    geom_line(data = post, aes(y = observed, colour = percentile,
                              linetype = percentile), linewidth = 0.65) +
    geom_linerange(data = pre, aes(ymin = low, ymax = high, colour = percentile),
                   alpha = 0.6, linewidth = 1.1) +
    geom_point(aes(y = observed, colour = percentile), size = 1.4) +
    scale_colour_manual(values = colours, name = "Observed percentile") +
    scale_fill_manual(values = colours, guide = "none") +
    scale_linetype_manual(values = c("10th" = "dashed", "50th" = "solid",
                                    "90th" = "dashed"), name = "Observed percentile") +
    scale_x_continuous(breaks = ticks, labels = c("Pre", ticks[-1])) +
    labs(title = title, subtitle = sprintf("%d simulated datasets", nrep),
         x = "Time after the 2400 h dose (h)", y = ylab,
         caption = "Grey points are individual observations. Shading and pre-dose bars show 95% simulation intervals.") +
    vpc_theme
}

groups <- split(seq_len(nrow(obs)), list(obs$analyte, obs$bin), drop = TRUE)
probs <- c(.10, .50, .90)
centres <- c("Pre" = 0, "0–4" = 2, "4–8" = 6, "8–12" = 10, "12–18" = 15,
             "18–24" = 21, "0–8" = 4, "8–16" = 12, "16–24" = 20)
raw <- transform(obs, value = DV)
tab <- summarize(groups, obs$bin, probs)
p <- plot_time(tab, centres, "Plasma concentrations and urinary recovery over time", "Observed value", raw) +
  facet_wrap(~ analyte, scales = "free_y", nrow = 1) +
  geom_hline(data = data.frame(analyte = factor(labels[1], levels = labels), loq = 1),
             aes(yintercept = loq),
             linetype = "dotted", colour = "grey35")
save_plot(p, tab, "profiles_over_time", 11, 4.7)

# Apply the same bin-specific correction to points and simulated values.
correction <- numeric(nrow(obs))
for (i in groups) {
  correction[i] <- median(pred[i]) / pred[i]
}
corrected <- transform(raw, value = DV * correction)
tab <- summarize(groups, obs$bin, probs, correction = correction)
p <- plot_time(tab, centres, "Prediction-corrected plasma concentrations and urinary recovery",
               "Prediction-corrected value", corrected) +
  facet_wrap(~ analyte, scales = "free_y", nrow = 1)
save_plot(p, tab, "prediction_corrected_profiles", 11, 4.7)

# Use medians in the smaller activity-score groups.
plasma <- which(obs$CMT %in% 2:3)
as_groups <- split(plasma, list(obs$analyte[plasma], obs$score[plasma],
                              obs$bin_as[plasma]), drop = TRUE)
tab <- summarize(as_groups, obs$bin_as, .50)
centres_as <- setNames(c(0, 2, 8, 18), levels(obs$bin_as))
p <- plot_time(tab, centres_as, "Plasma concentrations by CYP2D6 activity score",
               "Observed concentration", raw[plasma, ], ticks = c(0, 8, 16, 24)) +
  facet_grid(analyte ~ score, scales = "free_y",
             labeller = labeller(score = function(value) paste("AS", value)))
save_plot(p, tab, "plasma_by_activity_score", 13, 6)

# Compare activity-score groups at the observed urine collection times.
urine <- which(obs$CMT == 4)
tab <- summarize(split(urine, obs$score[urine]), obs$score, .50)
p <- ggplot(tab, aes(bin)) +
  geom_errorbar(aes(ymin = low, ymax = high), width = 0.12, colour = "#315C84") +
  geom_point(aes(y = sim_median), shape = 1, colour = "#315C84", size = 2.4) +
  geom_point(aes(y = observed), colour = "#A62121", size = 2.4) +
  geom_text(aes(y = Inf, label = paste0("n = ", patients)), vjust = 1.6, size = 3.2) +
  scale_y_continuous(expand = expansion(mult = c(.05, .16))) +
  labs(title = "Median urinary recovery by CYP2D6 activity score",
       x = "CYP2D6 activity score", y = "Median cumulative amount (µg)",
       caption = "Red dots are observed medians. Blue markers show simulated medians and 95% intervals.") +
  vpc_theme
save_plot(p, tab, "urine_by_activity_score", 8, 4.7)

# BLQ fractions are calculated at the original parent assay limit.
parent <- which(obs$CMT == 2)
tab <- summarize(split(parent, obs$score[parent]), obs$score, .50, blq = TRUE)
p <- ggplot(tab, aes(bin, group = 1)) +
  geom_ribbon(aes(ymin = low, ymax = high), fill = "grey75") +
  geom_line(aes(y = sim_median), colour = "grey30", linetype = "dashed") +
  geom_line(aes(y = observed), colour = "#A62121") +
  geom_point(aes(y = observed), colour = "#A62121", size = 2.4) +
  geom_text(aes(y = Inf, label = paste0("n = ", patients)), vjust = 1.6, size = 3.2) +
  scale_y_continuous(labels = scales::label_percent(),
                     expand = expansion(mult = c(.05, .16))) +
  labs(title = "Parent samples below the quantification limit by CYP2D6 activity score",
       x = "CYP2D6 activity score", y = "Samples below 1 µg/L",
       caption = "Red is observed. Dashed grey is the simulated median. Shading shows the 95% simulation interval.") +
  vpc_theme
save_plot(p, tab, "blq_by_activity_score", 8, 4.7)

writeLines(c(sprintf("Replicates: %d | Seed: %d | Subjects: %d", nrep, seed, length(ids)),
             sprintf("Rows: parent %d | metabolite %d | urine %d | BLQ %d",
                     sum(obs$CMT == 2), sum(obs$CMT == 3), sum(obs$CMT == 4),
                     sum(obs$BLQ == 1)),
             sprintf("Maximum relative deviation vs NONMEM: PRED %.6g | IPRED %.6g",
                     err[1], err[2]), capture.output(sessionInfo())),
           file.path(out, "run_info.txt"))
