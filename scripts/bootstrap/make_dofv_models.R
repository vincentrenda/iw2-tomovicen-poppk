# =====================================================================
# IW2 - Tomovicen : create the 501 models of the dOFV evaluation (run30)
#
# Why: the bootstrap was run without the PsN option -dofv. The dOFV only
# needs the OFV of the ORIGINAL data for each bootstrap parameter vector
# (no re-estimation), so it can be done afterwards (Dosne et al. 2016).
#
# What this script does:
#   for every bootstrap sample (200 of boot1 + 300 of boot2), it writes a
#   copy of runs/run30_boot.mod in which
#     - $THETA, $OMEGA and $SIGMA contain the estimates of that sample
#       (one line of raw_results_run30_boot.csv),
#     - $ESTIMATION has MAXEVAL=0 (NONMEM only computes the OFV),
#     - $DATA points to ../../data (the models are one folder deeper).
#   dofv_000.mod gets the run30 final estimates (reference OFV, should be
#   3665.443). The models are then run with PsN execute (run_dofv.bat):
#     execute dofv_000.mod dofv_001.mod ... -threads=11
#
# This is the R version of the Python script that created the models
# actually used (results/bootstrap/dofv_run30/dofv_models.zip). Section 4
# checks that both give exactly the same files.
# Run from the repository root (open iw2-tomovicen-poppk.Rproj).
# =====================================================================

out_dir <- file.path("runs", "dofv_run30_R")        # new folder, ignored by Git
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------
# 1. Template: the model part of run30_boot.mod (from the line after
#    $PROBLEM to the line before "; Initial estimates")
# ---------------------------------------------------------------------
tpl <- readLines(file.path("runs", "run30_boot.mod"))   # readLines removes the line endings
i0  <- grep("^\\$PROBLEM", tpl)[1]
i1  <- grep("^; Initial estimates", tpl)[1]
body <- paste(tpl[(i0 + 1):(i1 - 1)], collapse = "\n")
body <- sub("\\s+$", "", body)                            # drop the empty lines at the end
body <- strsplit(body, "\n", fixed = TRUE)[[1]]           # back to one element per line
body <- sub("$DATA ../data/IW2_NONMEM.csv", "$DATA ../../data/IW2_NONMEM.csv", body, fixed = TRUE)

# ---------------------------------------------------------------------
# 2. Parameter estimates: the 23 columns after "ofv" in raw_results
#    (16 THETAs, 5 OMEGA elements, 2 SIGMAs; the urine SIGMA is fixed)
# ---------------------------------------------------------------------
read_boot <- function(dir) {
  x <- read.csv(file.path("results", "bootstrap", dir, "raw_results_run30_boot.csv"), check.names = FALSE)
  first <- which(names(x) == "ofv") + 1
  list(model = x$model, par = as.matrix(x[, first:(first + 22)]))
}
b1 <- read_boot("run30_b1_200")
b2 <- read_boot("run30_b2_300")

# one line per model to write: run30 itself, then boot1 1-200, then boot2 1-300
labels <- c("run30 itself (final estimates, reference OFV)",
            paste("boot1 sample", b1$model[b1$model > 0]),
            paste("boot2 sample", b2$model[b2$model > 0]))
pars <- rbind(b1$par[b1$model == 0, , drop = FALSE],
              b1$par[b1$model > 0, , drop = FALSE][order(b1$model[b1$model > 0]), ],
              b2$par[b2$model > 0, , drop = FALSE][order(b2$model[b2$model > 0]), ])
stopifnot(nrow(pars) == 501)

g <- function(v) sprintf("%.8G", v)          # 8 significant digits, e.g. 0.0918375 or 5.09714E-07
bounded <- c(6, 9, 10, 11, 12)               # the 5 FPE THETAs are bounded between 0 and 1

# ---------------------------------------------------------------------
# 3. Write one .mod file per line
# ---------------------------------------------------------------------
for (i in seq_len(nrow(pars))) {
  p     <- pars[i, ]
  id    <- i - 1                              # dofv_000 ... dofv_500
  label <- labels[i]
  theta <- ifelse(seq_len(16) %in% bounded,
                  sprintf("(0, %s, 1)   ; THETA(%d)", g(p[1:16]), 1:16),
                  sprintf("(0, %s)   ; THETA(%d)", g(p[1:16]), 1:16))
  txt <- c(
    ";; 1. Based on: run30_boot",
    paste0(";; 2. Description: dOFV evaluation (Dosne et al. 2016): run30 on the original data with the parameter estimates of ",
           label, ", MAXEVAL=0 (no estimation)"),
    sprintf("$PROBLEM dOFV %03d: run30 evaluated on the original data with the estimates of %s", id, label),
    body,
    "",
    paste0("; Parameters = estimates of ", label, " (from raw_results_run30_boot.csv), not re-estimated"),
    "$THETA", theta,
    "",
    "$OMEGA BLOCK(2)",
    paste0(" ", g(p[17]), "   ; ETA(1) IIV V (and VM)"),
    paste0(" ", g(p[18]), " ", g(p[19]), "   ; cov V-CLM, IIV CLM"),
    "",
    "$OMEGA",
    paste0(" ", g(p[20]), "   ; ETA(3) IIV FPE (logit)"),
    paste0(" ", g(p[21]), "   ; ETA(4) IIV CLR"),
    "",
    "$SIGMA",
    paste0(" ", g(p[22]), "   ; parent"),
    paste0(" ", g(p[23]), "   ; metabolite"),
    " 0.04 FIX   ; urine (fixed as in run30)",
    "",
    "; MAXEVAL=0: no minimisation, NONMEM only computes the OFV of the original data with these parameters",
    "$ESTIMATION METHOD=1 INTERACTION MAXEVAL=0 NOABORT")
  # Windows line endings (CRLF), written byte by byte so that R does not change them
  writeBin(charToRaw(paste0(paste(txt, collapse = "\r\n"), "\r\n")),
           file.path(out_dir, sprintf("dofv_%03d.mod", id)))
}
cat("Written:", nrow(pars), "models in", out_dir, "\n")

# ---------------------------------------------------------------------
# 4. Check: same files as the ones actually run (dofv_models.zip)?
# ---------------------------------------------------------------------
zip_file <- file.path("results", "bootstrap", "dofv_run30", "dofv_models.zip")
if (file.exists(zip_file)) {
  tmp <- file.path(tempdir(), "dofv_zip")
  unzip(zip_file, exdir = tmp)
  f   <- sprintf("dofv_%03d.mod", 0:500)
  same <- unname(tools::md5sum(file.path(out_dir, f)) == tools::md5sum(file.path(tmp, f)))
  cat("Identical to the models in dofv_models.zip:", sum(same), "of", length(f), "\n")
  if (!all(same)) print(head(f[!same]))
}
