# Goodness of fit – run30 (final model)

**Bottom line:** run30 describes the parent and the metabolite well, with no trend in CWRES or NPDE and NPDE consistent with N(0, 1). Three points need discussion in the report:

1.  The **residual error model for urine** (proportional, fixed at CV 20 %) does not fit well.
2.  **Urine is over-predicted in CYP2D6 AS 3 patients.**
3.  The ETAs of **V and CLM are almost perfectly correlated (r = 0.98)**. The model already estimates this correlation (OMEGA BLOCK).

## 1. What was done

| Item | Detail |
|------------------------------------|------------------------------------|
| Script | `scripts/gof/gof_final.R`, `run <- "30"`, figures in `figures/run30/` |
| Data | 80 patients, 1256 observations: 588 parent, 588 metabolite, 80 urine (one cumulative amount per patient) |
| BLQ | 40 parent observations below the LOQ (1 µg/L), handled with M3. They are shown in the DV-vs-prediction plots (orange) but **left out of all residual plots and summaries**, because with M3 their residuals have no meaning. Their fit is checked in plot 11 and in the BLQ-VPC. |
| Stratification | Every observation plot is split by analyte, because units and residual error models differ |
| Changes compared with the first version of gof.R | Plots split by analyte; BLQ excluded from residuals; individual profiles per analyte (parent and metabolite on separate pages); BLQ plot restricted to the parent; ETA labels and shrinkage on the panels; new plots 13–18 (ETA vs covariates, ETA correlations, NPDE + tests); `.ext` read from the last estimation table |
| Theory | Lecture 4.1 (residual-based diagnostics), 4.2 (EBE-based diagnostics), 4.3 (NPDE) |

### Plots produced

| Plot | Question it answers |
|------------------------------------|------------------------------------|
| 01–04 DV vs PRED / IPRED (linear, log) | Is there a systematic bias at population level (PRED) or individual level (IPRED)? |
| 05 CWRES vs PRED, 06 CWRES vs TAD | Is the structural model adequate over the concentration range and over the dosing interval? |
| 07 \|IWRES\| vs IPRED | Is the residual error model adequate? |
| 08 QQ-plot, 09 histogram of CWRES | Are the residuals normally distributed? |
| 10 Individual profiles (parent, metabolite) | Does the model fit each patient? |
| 11 Patients with parent BLQ values | Are the BLQ observations consistent with the predictions? |
| 12 ETA distributions + shrinkage | Are the EBEs reliable and centred on 0? |
| 13 ETA vs continuous covariates, 14 ETA vs CYP2D6 / ethnicity | Is any covariate effect left unexplained? |
| 15 Correlation between ETAs | Do the ETAs move together, and is that in line with the OMEGA structure? |
| 16–18 NPDE vs PRED, vs TAD, QQ + `18_NPDE_tests.csv` | Same as CWRES, but simulation-based, and formally tested |

## 2. Results and interpretation

### 2.1 Observed vs predicted (plots 01–04)

- **Parent:** points are spread evenly around the identity line versus both PRED and IPRED. On the log scale, the BLQ points lie in the region where the model predicts values below 1 µg/L. The LOESS line lies slightly above the identity line at the highest PRED (\> 35 µg/L), so the highest concentrations are slightly under-predicted at population level.
- **Metabolite:** the spread around PRED is wider than for the parent (large IIV), with a slight over-prediction of the highest concentrations (LOESS below the identity line above ≈ 50 µg/L). Versus IPRED the fit is tight.
- **Urine:** close to the identity line at both levels.
- DV vs IPRED is much tighter than DV vs PRED for all three analytes. The individual ETAs explain most of the remaining spread, as expected.

### 2.2 Residuals: CWRES (plots 05, 06, 08, 09)

- Overall CWRES (BLQ excluded): **mean 0.04, SD 0.99, 4.2 % outside ±2** (≈ 5 % expected).
- **Parent and metabolite:** no trend versus PRED or time after dose; the QQ-plot is on the line and the histograms are symmetric. The structural model (absorption, elimination, metabolite formation) is adequate over the whole dosing interval.
- **Urine:** CWRES are slightly positive on average (LOESS ≈ +0.1 to +0.2), with a negative trend at the lowest amounts. Only 80 observations, so trends are uncertain.

### 2.3 Residual error model (plot 07)

- **Parent and metabolite:** \|IWRES\| is flat (≈ 0.7) over the whole IPRED range, so the residual error model fits.
- **Urine:** the model uses a proportional error **fixed** at CV 20 % (`$SIGMA 0.04 FIX`, one urine sample per patient). \|IWRES\| **decreases clearly**, from ≈ 1.3 at small amounts to ≈ 0.35 at large amounts. The relative error is larger for small urine amounts (short collection intervals) than the model assumes, and smaller for large amounts. A combined (additive + proportional) error model for urine would probably fit better.

### 2.4 NPDE (plots 16–18 and tests)

Overall: mean 0.04, SD 0.99, 4.1 % outside ±2.

| Analyte    | n   | Mean | Variance | p (mean = 0) | p (variance = 1) | p (normality) |
|-----------|-----------|-----------|-----------|-----------|-----------|-----------|
| Parent     | 548 | 0.06 | 1.01     | 0.20         | 0.90             | 0.84          |
| Metabolite | 588 | 0.01 | 1.01     | 0.85         | 0.83             | 0.75          |
| Urine      | 80  | 0.12 | 0.68     | 0.21         | **0.026**        | 0.20          |

- **Parent and metabolite:** NPDE are consistent with N(0, 1). No test is significant, there is no trend versus PRED or TAD, and the QQ-plot is on the line.
- **Urine:** the **variance is significantly below 1** (0.68, p = 0.026). The model's predicted variability for urine is too large overall: the fixed CV of 20 % is probably too large on average. This matches the \|IWRES\| pattern in 2.3. The two lowest NPDE (\< −2) are early, short collections with small amounts, which the model over-predicts.

### 2.5 Individual fits (plots 10 and 11)

- **Plot 10:** IPRED follows the observed profiles well for both parent and metabolite, with no systematic misfit in the absorption or elimination phase. For several patients PRED lies far from the data (e.g. parent ID 15, 25, 66, 68, 72, 77; metabolite ID 36, 72, 77): these patients have large ETAs. A few patients have only early samples (ID 8, 14, 21), so their individual parameters rely more on the population values.
- **Plot 11:** 17 patients have parent values below the LOQ, mainly at the trough (TAD 0) and late in the interval (\> 18 h). In every patient, IPRED passes through or close to the BLQ observations and falls below the LOQ where they were measured. The M3 handling is consistent with the data.

### 2.6 EBE diagnostics (plots 12–15)

**Shrinkage (plot 12):**

| ETA  | Parameter                               | Shrinkage |
|------|-----------------------------------------|-----------|
| ETA1 | V (also drives VM, scaled by THETA(13)) | 4 %       |
| ETA2 | CLM (clearance of the metabolite)       | 2 %       |
| ETA3 | FPE (logit scale)                       | **43 %**  |
| ETA4 | CLR (renal clearance of the parent)     | 1 %       |

CLNR (the CYP2D6 route, parent → metabolite) and KA have **no ETA** in run30.

ETA1, ETA2 and ETA4 have very low shrinkage, so their EBE-based plots are reliable. **ETA3 has 43 % shrinkage:** its EBEs are pulled towards 0, so trends for ETA3 in plots 13–15 cannot be interpreted. This matches its small and imprecise ω² (RSE 67 %).

**ETA vs covariates (plots 13 and 14):**

- **Continuous covariates:** no clear monotonic trend for age, albumin, creatinine or eGFR. For **eGFR vs ETA(CLR)** there is no trend, so the data do not suggest that eGFR is missing on CLR. For body weight, the LOESS of ETA(V) and ETA(CLM) rises at the highest weights (\> 75 kg), but this rests on a few patients. It can be checked formally with the optional SCM re-test of body weight on CLM.
- **CYP2D6:** in run30, CYP2D6 acts on CLNR and FPE (one THETA per activity score), which have no ETA of their own. ETA(V) and ETA(CLM) show no trend over the activity score groups. **ETA(CLR) is higher in AS 2 and especially AS 3** (median ≈ +0.2 in AS 3) than in the lower groups.
- **Ethnicity:** no difference between groups.
- **No patients with AS 0** (poor metabolisers): conclusions do not extend to them.

**Correlation between ETAs (plot 15):**

- **ETA(V) and ETA(CLM): r = 0.98.** run30 has `$OMEGA BLOCK(2)` for V and CLM, so the model already estimates this correlation (estimated correlation in run30: **0.951**, from the OMEGA correlation matrix in run30.lst). The EBE correlation is therefore expected, not a misspecification. Because ETA(1) also drives VM (run26), V, VM and CLM effectively vary as one random effect. A likely explanation: with oral data only, these are apparent parameters (V/F, etc.), so variability in absorbed fraction scales them together. Possible simplification, as was done for VM in run26: let CLM share ETA(1) with a scale THETA. This removes one parameter and may lower the condition number.
- Other pairs: r = 0.22–0.40 (ETA3–ETA4 = 0.40, but ETA3 has 43 % shrinkage).

## 3. Points for the report

1.  **Parent and metabolite are well described.** No structural bias, residual error model adequate, CWRES and NPDE consistent with N(0, 1).
2.  **Urine residual error model** (proportional, CV fixed at 20 %). \|IWRES\| decreases with the amount and the NPDE variance is 0.68 (p = 0.026). The relative error of small (short-interval) urine amounts is under-estimated, and that of large amounts over-estimated. Limited impact (80 of 1256 observations), but a combined error model for urine is a possible improvement.
3.  **Urine over-prediction in AS 3** (median DV/IPRED 0.73, n = 12), together with the **higher ETA(CLR) in AS 2–3.** Hypothesis: the parent leaves the body through CLNR (CYP2D6, to the metabolite) and CLR (kidney, to urine). CLNR has one fixed value per AS group and no ETA, so if AS 3 patients differ in their CYP2D6 elimination, the only random effect on parent elimination that can absorb it is ETA(CLR). To fit the parent concentrations, the model then gives these patients a higher CLR, which raises the predicted urinary excretion above what was measured. Kidney function does not explain the higher CLR: median eGFR is 92 in AS 3 versus 97–102 in AS 0.5–2 (n = 16, 11, 21, 20, 12 for AS 0.5, 1, 1.5, 2, 3). `fit_by_cyp.R` confirms that in AS 3 only urine is below 1; parent and metabolite fit well in this group. Caveat: only 12 patients and one urine sample each.
4.  **ETA(V)–ETA(CLM) correlation of 0.98.** Already estimated through the OMEGA BLOCK (see 2.6). A near-1 correlation between two random effects may contribute to the condition number of ≈ 2070. A shared ETA (as for VM) is a possible simplification.
5.  **ETA3 (FPE) is poorly informed** (shrinkage 43 %, RSE of ω² 67 %). EBE-based statements about it should be avoided.
6.  **No remaining covariate signal** except a weak, uncertain body-weight trend. eGFR on CLR is not supported by the ETA plots.
