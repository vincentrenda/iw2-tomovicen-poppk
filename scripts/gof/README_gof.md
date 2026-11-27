# GOF script – guidelines for the GOF team member

Folder: `scripts/gof/`
Main file: `gof.R` (provisional version written with AI help in phase 1; to be reviewed, understood and turned into the reference version for the report).

> **Rule for the whole group:** every line of code we submit must be understood and explainable by the person who submits it. Do not only "clean up" the provisional script: rewrite whatever you do not fully understand. Check the course rules on AI use and mention it in the code appendix if required.

---

## 1. How the script works today

### Usage
1. Open the RStudio project **at the root of the repository** (`iw2-tomovicen-poppk/`). Check with `getwd()`: it must return the repository root, not `scripts/gof/`.
2. Change one line at the top of `gof.R`: `run <- "02"`.
3. Run the whole script. Plots are saved in `figures/runXX/`, numbered in the order of the checklist.

**One script for all runs.** Never copy the script per run (`gof_run02.R`, `gof_run03.R`…): a fix would have to be repeated everywhere and the plots would stop being comparable between runs. What is specific to each run is the *output* (the figures), not the code.

### Input files (written by NONMEM in `runs/`)

| Table | One line per | Content |
|---|---|---|
| `sdtabXX` | record (doses + observations) | ID, TIME, MDV, EVID, CMT, FLAG, IPRED, CWRES, IWRES, NPDE, BLQ (from run02), then DV, PRED, RES, WRES added automatically by NONMEM |
| `patabXX` | patient (`FIRSTONLY`) | individual parameters (CL, V, KA…) and ETAs |
| `cotabXX` | patient | continuous covariates: BW, AGE, ALB, CREAT, EGFR |
| `catabXX` | patient | categorical covariates: CYP, ETHN |

Things to know about these tables:
- The first line of a NONMEM table is `TABLE NO. 1`, so they are read with `read.table(..., skip = 1, header = TRUE)`.
- `sdtab` contains the **dose rows** too: always keep only `MDV == 0` for plots.
- `patab`, `cotab` and `catab` are written with `NOAPPEND`, so they do not contain DV/PRED/RES/WRES. This matters when joining them by ID (no duplicated columns).
- Codes: `FLAG` 1 = parent, 2 = metabolite, 3 = urine, 4 = tumour size; `CYP` 0–5 = activity score 0, 0.5, 1, 1.5, 2, 3; `ETHN` 1 = White, 2 = Black or African American, 3 = Asian, 4 = Other. See `IW2_NONMEM_data_dictionary.pdf`.
- **All PK samples are at steady state, between 2400 and 2424 h.** The x-axis is therefore the time after dose, `TAD = TIME - 2400` (0–24 h), never TIME.
- **DV units depend on the analyte:** µg/L for parent and metabolite, µg for urine (cumulative amount), mm for tumour size.

### Plots currently produced

| File | Plot | What to look for |
|---|---|---|
| 01–04 | DV vs PRED, DV vs IPRED (linear and log) | population / individual fit, bias, low concentrations |
| 05 | CWRES vs PRED | trend or funnel shape |
| 06 | CWRES vs TAD | trend during the dosing interval (absorption, elimination) |
| 07 | \|IWRES\| vs IPRED | residual error model |
| 08–09 | QQ-plot, histogram of CWRES | normality |
| 10 | individual profiles (16 per page) | patient-by-patient fit |
| 11 | patients with BLQ values (log scale, LOQ line) | fit at low concentrations |
| 12 | ETA distributions | centred on 0, symmetric, outliers |

BLQ observations are in colour on every plot (from run02, when the `BLQ` column is in `sdtab`).

---

## 2. The key principle: the script must never crash on earlier runs

New plots will need information that early runs do not have (a third ETA, the metabolite, the urine…). The script must **adapt to what exists** instead of crashing. Three kinds of checks cover almost all cases.

### a) Does the column exist?
Already used for BLQ:
```r
if ("BLQ" %in% names(obs)) {
  # colour by BLQ status
} else {
  # all points in the same colour
}
```

### b) Does the file exist?
```r
cotab_file <- file.path(runs_dir, paste0("cotab", run))
if (file.exists(cotab_file)) {
  co <- read_nm_table("cotab")
  # ... plots that need the covariates ...
}
```

### c) Is there more than one group?
```r
n_analytes <- length(unique(obs$FLAG))
if (n_analytes > 1) {
  # plots stratified by analyte
}
```

### And never hard-code names that will change
- ETAs: use `starts_with("ETA")` instead of `c(ETA1, ETA2)`, so ETA3, ETA4… are included automatically.
- Covariates: use `any_of(c("BW", "AGE", "ALB", "CREAT", "EGFR"))`, which does not fail if a column is missing.

**Test every change on at least two runs** (for example run01 and the most recent one) before committing.

---

## 3. Plots to add later

### 3.1 ETA vs covariates (needed to prepare the SCM)

Purpose: see which covariates could explain the variability of a parameter (for example EGFR on CL, CYP on the metabolite formation). Works from run01 (`cotab` and `catab` exist since the beginning).

**Continuous covariates** – scatter plot + LOESS, one panel per ETA × covariate:
```r
cotab_file <- file.path(runs_dir, paste0("cotab", run))
if (file.exists(cotab_file)) {
  co <- read_nm_table("cotab")

  eta_cov <- pa |>
    select(ID, starts_with("ETA")) |>
    left_join(co |> select(ID, any_of(c("BW", "AGE", "ALB", "CREAT", "EGFR"))),
              by = "ID") |>
    pivot_longer(starts_with("ETA"), names_to = "ETA", values_to = "eta") |>
    pivot_longer(-c(ID, ETA, eta), names_to = "COV", values_to = "value")

  p_eta_cont <- ggplot(eta_cov, aes(x = value, y = eta)) +
    geom_point(alpha = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "red") +
    facet_grid(ETA ~ COV, scales = "free_x") +
    labs(x = "Covariate value", y = "ETA")

  save_plot(p_eta_cont, "13_ETA_vs_continuous_covariates", width = 12, height = 7)
}
```

**Categorical covariates** – boxplots, one plot per covariate (a loop is simpler than combining factors with different levels):
```r
catab_file <- file.path(runs_dir, paste0("catab", run))
if (file.exists(catab_file)) {
  ca <- read_nm_table("catab") |>
    mutate(CYP  = factor(CYP,  levels = 0:5,
                         labels = c("AS 0", "AS 0.5", "AS 1", "AS 1.5", "AS 2", "AS 3")),
           ETHN = factor(ETHN, levels = 1:4,
                         labels = c("White", "Black", "Asian", "Other")))

  eta_cat <- pa |>
    select(ID, starts_with("ETA")) |>
    left_join(ca, by = "ID") |>
    pivot_longer(starts_with("ETA"), names_to = "ETA", values_to = "eta")

  for (cov in c("CYP", "ETHN")) {
    p_cat <- ggplot(eta_cat, aes(x = .data[[cov]], y = eta)) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.15, alpha = 0.5) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      facet_wrap(~ETA, scales = "free_y") +
      labs(x = cov, y = "ETA")
    save_plot(p_cat, paste0("14_ETA_vs_", cov))
  }
}
```
`.data[[cov]]` means "the column whose name is stored in `cov`". It is needed because the column changes at each turn of the loop.

**Caution:** these plots use individual estimates (EBEs). If the **ETA shrinkage is above 20–30 %** (shown in the `.lst`), they become unreliable: relationships can be hidden or artificial. Write the shrinkage on the plot (subtitle) or next to it.

### 3.2 Stratification by analyte (when the metabolite and the urine enter the model)

All observation plots should then be split by analyte, because units and error models differ:
```r
obs <- obs |>
  mutate(ANALYTE = factor(FLAG, levels = 1:4,
                          labels = c("Parent (ug/L)", "Metabolite (ug/L)",
                                     "Urine (ug)", "Tumour size (mm)"))) |>
  droplevels()   # keeps only the analytes present in this run

# then add to each plot:
#   + facet_wrap(~ANALYTE, scales = "free")
```
With the parent only, there is a single panel, so this also works on early runs.

Points of attention:
- **Urine** = one cumulative amount per patient, collected at a different time for each patient. Few points: do not over-interpret trends.
- The **LOQ line** of plot 11 is fixed at 1 µg/L (parent). With several analytes, use the `LOQ` column instead (add `LOQ` to the `sdtab` list in the `.mod` – ask Vincent).
- **Tumour size** belongs to the exposure–response part: probably separate plots.

### 3.3 Correlation between ETAs

In run01, the estimates of ω(CL) and ω(V) were strongly correlated (0.93 in the `.cor`). A simple plot of ETA1 vs ETA2 (and later all pairs) shows whether a correlation between ETAs should be tested (`$OMEGA BLOCK`):
```r
p_eta_pairs <- ggplot(pa, aes(x = ETA1, y = ETA2)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE)
```
With more ETAs, a loop over the pairs, or `GGally::ggpairs()` if the group agrees to use it.

### 3.4 NPDE plots

`NPDE` is already in `sdtab`. NPDE vs TAD and NPDE vs PRED complement the CWRES plots (same reading: centred on 0, no trend, mostly between −2 and 2). Simply copy plots 05 and 06 with `y = NPDE`.

### 3.5 VPC (separate script)

The VPC is produced by PsN (`vpc` command, launched by Vincent), not by the tables above. Make a **separate script** (`scripts/vpc/`) that reads the PsN output folder. Points to prepare:
- x-axis = TAD, stratified by analyte (`-stratify_on=FLAG`);
- a panel with the **observed vs simulated fraction of BLQ**;
- consider a **prediction-corrected VPC (pcVPC)** once covariates are in the model (predictions then differ a lot between patients at the same TAD).

### 3.6 If the final model uses the M3 method

With M3, the DV of BLQ observations is not used as a value: NONMEM uses the probability of being below the LOQ. Their CWRES/IWRES **must not be interpreted** like the others. In that case, exclude BLQ observations from the residual plots (or show them in a separate panel) and say so in the figure legend.

---

## 4. Possible improvements

1. **Smooth individual curves.** Today, the IPRED/PRED lines of plots 10–11 only join the sampling times, so they are approximate. Proper curves need predictions on a dense time grid: add records with `EVID = 2`, `MDV = 1` every 0.25 h between 2400 and 2424 h for each patient in a copy of the dataset, run the final model with `$ESTIMATION MAXEVAL=0` (parameters fixed at their final values, individual ETAs re-estimated), and plot IPRED from that table. To organise with Vincent (only NONMEM user).
2. **Parameter table** read from the `.ext` file: estimates (`ITERATION == -1000000000`), standard errors (`-1000000001`), RSE %, CV % of the ω (`100 * sqrt(exp(omega) - 1)`), shrinkage. Useful for every run and for the report.
3. **Run record table**: OFV, ΔOFV, number of parameters, minimisation and covariance status for all runs, read automatically from the `.lst`/`.ext` files.
4. **Comparison of two runs** on the same plot (for example run02 vs run04 residuals) to support the choice of the error model.
5. **Quarto report with parameters**: turn `gof.R` into a `.qmd` with `params: run: "02"` to render one HTML report per run from the same file.
6. **Colour-blind friendly palette**, for example `"#0072B2"` (blue) and `"#D55E00"` (orange) instead of blue/red.
7. **Consistent figure style for the report**: same theme, units on every axis, English labels, model name in the title, explanatory legend under each figure.

---

## 5. Before committing a new version of the script

- [ ] Tested on run01 and on the latest run, without error.
- [ ] Plot numbering still follows the checklist; new plots get new numbers (13, 14…).
- [ ] Every new section starts with the appropriate check (column / file / number of groups).
- [ ] Comments in English, explaining *why*, not only *what*.
- [ ] You can explain every line.
- [ ] Commit message describes the change (for example `gof.R: add ETA vs covariate plots`).
