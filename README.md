# IW2 – Tomovicen Phase 2 PopPK / exposure–response (PMX001)

Integrative Work 2 – UCLouvain / KU Leuven Advanced Master in Pharmacometrics, 2026–2027.

Population PK analysis of tomovicen (oral prodrug) and its active metabolite in women with HR+ breast cancer (Phase 2, 1 mg PO once daily for ~100 days, 80 patients), followed by covariate analysis, model evaluation, exposure–response on tumour size and a Phase 3 dosing discussion.

> **Private repository** – contains course data. Do not make it public and do not share the data outside the group.

---

## 👉 Just want the current model?

Open the **[`latest/`](latest/)** folder. It always contains **only** the current reference model (`.mod`) and its results. You don't need to look anywhere else.

The full history of all runs is in [`runs/`](runs/), and the run log below tells you what each run changed.

Short overview of the base model development (final base model, one paragraph per run, notes for reproducing the model in another software): [`report/IW2_base_model_run_summary.pdf`](report/IW2_base_model_run_summary.pdf).

---

## Repository structure

```
iw2-tomovicen-poppk/
├── README.md            <- this file (overview + run log)
├── .gitignore           <- files Git ignores (NONMEM/PsN temporary files...)
│
├── latest/              <- current reference model ONLY (replaced at each new best run)
│
├── runs/                <- ALL runs together in one folder (Pirana working folder)
│   ├── run01.mod, run01.lst, run01.ext, ..., sdtab01, patab01, ...
│   ├── run02.mod, run02.lst, run02.ext, ..., sdtab02, patab02, ...
│   └── ...
│
├── data/                <- NONMEM dataset + data dictionary
├── scripts/             <- R / Quarto scripts, one subfolder per task
│   ├── eda/
│   ├── gof/
│   ├── vpc/
│   ├── scm/
│   ├── bootstrap/
│   └── exposure_response/
├── results/             <- final figures/tables for the report (VPC, SCM, bootstrap, E–R)
├── reference/IW1/       <- Phase 1 (IW1) NCA results: html report, qmd source (data not included), individual parameters (csv)
└── report/              <- report drafts
```

### What is in `runs/` (for each run XX)

All runs are in the same folder, as Pirana expects: the files of one run are recognised by the run number in their name.

| File | Content |
|---|---|
| `runXX.mod` | NONMEM control stream (with the PsN/Pirana header `;; 1. Based on:` / `;; 2. Description:`) |
| `runXX.lst` | NONMEM output (estimates, OFV, messages) |
| `runXX.ext` | Parameter estimates per iteration (final line = final estimates) |
| `runXX.cov`, `runXX.cor`, `runXX.coi` | Covariance, correlation and inverse covariance matrices (if `$COV` ran) |
| `runXX.phi` | Individual ETA estimates and individual OFV |
| `sdtabXX`, `patabXX`, `cotabXX`, `catabXX` | Output tables (table number = run number) |
| `runXX_*.pdf` / `.png` | GOF plots of the run |
| `raw_results_runXX.csv` | PsN summary of the run (OFV, estimates, SE, shrinkage) |

> **Note on `$DATA`:** the `.mod` files use `$DATA ../data/IW2_NONMEM.csv`, so they run directly from `runs/` (or `latest/`).

### Data (`data/`)

| File | Content |
|---|---|
| `IW2_Dataset_001_2627.txt` | Original dataset as provided for the course |
| `IW2_Dataset_clean.csv` | Cleaned original dataset (input of the preparation script) |
| `IW2_NONMEM.csv` | NONMEM-ready dataset, created by `scripts/data_preparation/prepare_nonmem_dataset.R` |
| `IW2_NONMEM_data_dictionary.pdf` | Description of every column and code (CMT, FLAG, EVID, ETHN...) |

The big PsN working folders (`modelfit_dir`, `vpc_dir`, `scm_dir`, `bootstrap_dir`...) are **not** uploaded (see `.gitignore`). Copy only the useful outputs (plots, `results.csv`) into `runs/` (named with the run number) or into `results/`.

---

## Workflow

**Vincent (models):** for each new run
1. In Pirana, open `runs/`, *Duplicate* the previous model and run it there (all outputs stay in `runs/`). Runs are launched with NONMEM parallelization (PsN execute options `-parafile=C:\nm76g64\run\mpiwini8.pnm -nodes=8`): identical results, about 3–4 times faster.
2. Add one line to the run log below.
3. If the run becomes the new reference model: empty `latest/`, copy all the `runXX` files (`.mod`, `.lst`, `.ext`, `.phi`, `.cov`, `.cor`, `.coi`, tables, plots) into it, and update the "Current model" line.
4. Commit with a short message, e.g. `run03: add metabolite compartment (dOFV -245)`.

**Everyone:**
- Always **Pull** before starting to work (RStudio → Git tab → Pull), and **Push** when done.
- Work mainly in your own folders to avoid conflicts: models in `runs/` + `latest/`, analysis scripts in `scripts/<task>/`, final outputs in `results/`.
- Scripts read the model outputs from `latest/` (or from `runs/` for a specific run) with relative paths.

---

## Team

| Member | Tasks |
|---|---|
| Vincent | Base and final models (NONMEM/PsN/Pirana), launches all runs |
| Tom | EDA, then VPC / pcVPC |
| Selma | SCM preparation, final SCM, then exposure–response |
| Stan | Bootstrap, GOF scripts, comparison with Phase 1 parameters |
| All | Phase 3 dosing discussion and report |

---

## Run log

**Current model (`latest/`):** run21 (parent + active metabolite + urine, ADVAN7; presystemic conversion of the absorbed dose to the metabolite (FPE, IIV on the logit scale); parent cleared renally (CLR, to urine, IIV; urine residual error fixed) and non-renally (CLNR, forming the metabolite; one value for CYP2D6 AS 0.5–2 and one for AS 3); no IIV on CLNR and KA; correlated IIV on V, CLM and VM (`$OMEGA BLOCK(3)`); independent IIV on FPE and CLR; all data for BLQ; proportional error per analyte)

| Run | Based on | Description (one change per run) | OFV | ΔOFV | Notes / decision |
|---|---|---|---|---|---|
| run01 | – | Parent only, 1-cmt + depot (ADVAN13), first-order absorption, IIV on CL and V, proportional error, BLQ excluded (M1) | 1379.645 | – | Minimization successful, covariance step successful. CL/F 3.34 L/h, V/F 15.1 L, KA 0.184 h⁻¹; ω²(CL) 0.517, ω²(V) 0.293; σ²(prop) 0.0111.|
| run02 | run01 | run01 + all data method for BLQ (40 parent values < LOQ kept) | 1206.141 | n.a. (different data: 588 vs 548 obs) | Minimization successful (3.1 sig. digits), covariance step successful, condition number ≈ 59. CL/F 3.41 L/h, V/F 20.2 L, KA 0.251 h⁻¹; ω²(CL) 0.561, ω²(V) 0.280; σ²(prop) 0.0105. New reference dataset for run03–run04. Same fit quality as run01 (CWRES centred, SD 1.0, no funnel). Peaks slightly under-predicted (absorption?). PRED strongly over-predicts BLQ patients (mostly CYP2D6 AS 3): CYP2D6 effect expected. KA and k swapped compared with run01 (flip-flop investigated: excluded, see run05 and Key modelling decisions). |
| run03 | run02 | run02 + additive error model (instead of proportional) | 1804.080 | +597.9 vs run02 (not nested, same number of parameters) | Minimization successful (3.9 sig. digits), covariance step successful, condition number ≈ 36. CL/F 3.39 L/h, V/F 10.2 L, KA 0.153 h⁻¹; ω²(CL) 0.580, ω²(V) 0.160; σ²(add) 2.85 (SD ≈ 1.7 µg/L for all concentrations); ε-shrinkage 12 %. \|IWRES\| increases with IPRED, low concentrations over-predicted (DV vs IPRED log), 6.5 % of CWRES outside ±2. KA and k swapped back compared with run02 (KA < k): flip-flop sensitivity. **Rejected**: run02 (proportional) remains the reference |
| run04 | run02 | run02 + combined error model (proportional + additive) | 1206.174 | +0.03 vs run02 (nested, +1 parameter) | Minimization terminated due to rounding errors; additive σ² near its boundary (4E-06, i.e. SD ≈ 0.002 µg/L); no covariance step. All other estimates identical to run02 (CL/F 3.41 L/h, V/F 20.2 L, KA 0.251 h⁻¹; ω²(CL) 0.561, ω²(V) 0.280; σ²(prop) 0.0105). The additive component collapses to 0: not supported by the data, the rounding errors come from this non-identifiable parameter. **Rejected**: proportional error model (run02) selected |
| run05 | run02 | Flip-flop control run (not a candidate model): run02 with typical KA constrained below typical K (KA = K × θ, 0 < θ < 1) | 1215.604 | +9.5 vs run02 (same number of parameters) | Minimization successful (3.3 sig. digits); KA/K ratio at its upper bound (0.998, i.e. KA ≈ K); no covariance step. CL/F 4.07 L/h, V/F 17.5 L; ω²(CL) 0.595 (ETABAR significantly different from 0), ω²(V) 0.277; σ²(prop) 0.0109. No acceptable solution on the flip-flop side: the data favour KA > K (run02 solution). run02 remains the reference |
| run06 | run02 | run02 + absorption lag time (ALAG1) | 1206.162 | +0.02 vs run02 (nested, +1 parameter) | Minimization successful (3.5 sig. digits); ALAG1 estimated at its lower bound (0.004 h); no covariance step. All other estimates identical to run02; GOF unchanged. Some patients show rising concentrations from 0.4–0.6 h after the dose, so a common lag time is not supported. **Rejected** |
| run07 | run02 | run02 + peripheral compartment (2-cmt disposition, Q and V3) | 1203.049 | −3.09 vs run02 (nested, +2 parameters, critical value 5.99) | First attempt (single core) stopped after 50 iterations (~2 h 20) without convergence; restarted from the iteration-50 estimates with 8 cores (MPI). Minimization successful (3.2 sig. digits) but "problems occurred"; covariance step aborted (R matrix non-positive semidefinite). CL/F 3.41 L/h, V2/F 17.5 L, KA 0.245 h⁻¹, Q/F 4.70 L/h, V3/F 1.99 L; ω²(CL) 0.564, ω²(V2) 0.346; σ²(prop) 0.0106. Small, rapidly equilibrating peripheral compartment (V3 ≈ 10 % of total volume, Q/V3 ≈ 2.4 h⁻¹); V2 + V3 (19.5 L) ≈ V/F of run02 (20.2 L). GOF unchanged vs run02 (peak under-prediction in DV vs IPRED persists). **Rejected**: run02 remains the reference |
| run08 | run02 | run02 + IIV on KA (exponential) | 1200.903 | −5.24 vs run02 (nested, +1 parameter, critical value 3.84) | Minimization successful (3.2 sig. digits) but "problems occurred"; covariance step aborted (R matrix non-positive semidefinite). CL/F 3.42 L/h, V/F 19.5 L, KA 0.244 h⁻¹; ω²(CL) 0.569, ω²(V) 0.251, ω²(KA) 0.029 (CV ≈ 17 %); σ²(prop) 0.0102. η-shrinkage KA 52 % (CL 0 %, V 6 %). GOF almost unchanged vs run02 (CWRES bump 4–8 h after dose only slightly reduced; under-prediction of the highest concentrations in DV vs IPRED persists). Statistically significant but poorly supported (high shrinkage, no covariance step, no visible GOF gain). **Not retained for now**: run02 remains the reference; IIV on KA to be re-tested on the final structural model |
| run09 | run02 | run02 rewritten with ADVAN7 (general linear model, rate constants K12 = KA, K20 = CL/V); control run, same model | 1206.142 | +0.0001 vs run02 (same model) | Minimization successful (3.1 sig. digits), covariance step successful. Estimates identical to run02 (5 significant digits); standard errors differ by up to ~10 % (e.g. SE of CL/F 0.289 vs 0.327), reflecting the numerical precision of the ADVAN13 ODE solver (TOL=6). Run time: estimation 71 s and covariance 58 s on 1 core (run02: 159 s and 109 s), 24 s and 18 s with 8 cores (MPI). **ADVAN7 used from now on** |
| run10 | run09 | run09 + IIV on KA (exponential); same model and initial estimates as run08, with ADVAN7 | 1200.903 | −5.24 vs run09 (nested, +1 parameter, critical value 3.84) | Minimization successful (3.5 sig. digits), **covariance step successful**, condition number ≈ 46. CL/F 3.42 L/h (RSE 8.5 %), V/F 19.5 L (6.9 %), KA 0.244 h⁻¹ (5.1 %); ω²(CL) 0.568 (15.5 %), ω²(V) 0.251 (17.4 %), ω²(KA) 0.029 (34.1 %; CV ≈ 17 %); σ²(prop) 0.0102 (6.9 %). η-shrinkage KA 52 % (CL 0 %, V 6 %): individual KA estimates poorly informed, ETA3-based diagnostics unreliable. Same OFV and estimates as run08: the covariance failure of run08 was numerical (ADVAN13 ODE solver, TOL=6). Run time with 8 cores: 40 s + 37 s (run08: 200 s + 163 s). **New reference model** |
| run11 | run10 | run10 + active metabolite (compartment 3, ADVAN7): all parent elimination forms the metabolite (fm = 1, apparent CLM/F and VM/F), IIV on CLM, separate proportional error per analyte | 4521.660 | n.a. (metabolite data added: 1176 vs 588 obs) | Minimization successful (3.0 sig. digits), covariance step successful, condition number ≈ 100. CL/F 3.40 L/h, V/F 22.4 L, KA 0.298 h⁻¹, CLM/F 1.11 L/h (RSE 3.8 %), VM/F 6.20 L (6.5 %); ω²(CL) 0.561, ω²(V) 0.274, ω²(KA) 0.025 (RSE 56 %), ω²(CLM) 0.101 (16 %); σ²(parent) 0.0103, σ²(metabolite) 0.058. η-shrinkage KA 53 %. Parent fit unchanged. **Metabolite structurally misspecified**: under-predicted 0–4 h after the dose (median DV/IPRED 1.3–1.45, mean CWRES up to +2.2) and over-predicted 8–20 h; the metabolite reaches 45 µg/L at 1–2 h while the parent is still at 13 µg/L, which systemic formation cannot reproduce. Compensations: short metabolite half-life (≈ 3.9 h vs ≈ 17 h expected from the observed fluctuation), higher KA and V/F than run10, large metabolite residual error, ETA(CLM) related to CYP2D6. Suggests presystemic (first-pass) conversion of the prodrug. Base for run12 |
| run12 | run11 | run11 + presystemic (first-pass) conversion of the prodrug: a fraction FPE of the absorbed dose goes directly from the depot to the metabolite (K12 = KA·(1−FPE), K13 = KA·FPE) | 3858.961 | −662.70 vs run11 (nested, +1 parameter, critical value 3.84) | Minimization successful (3.4 sig. digits) but "problems occurred"; **FPE estimated at its upper bound (0.986)**, covariance step not performed. Since only 1 − FPE ≈ 1.4 % of the dose reaches the parent compartment, CL/F (0.047 L/h) and V/F (0.224 L) are scaled down accordingly (CL/F/(1 − FPE) ≈ 3.4 L/h and V/F/(1 − FPE) ≈ 16 L, as in run11), which NONMEM also flags as close to their lower bound. KA 0.198 h⁻¹, CLM/F 1.13 L/h, VM/F 13.1 L (metabolite half-life ≈ 8 h); ω²(CL) 0.565, ω²(V) 0.526, ω²(KA) 0.120, ω²(CLM) 0.077; σ²(parent) 0.0108, σ²(metabolite) 0.0131 (CV ≈ 11 %, vs 24 % in run11). η-shrinkage KA 12 % (53 % in run11). Metabolite now well described (mean CWRES 0–4 h between 0.1 and 0.7, vs up to 2.2 in run11; median DV/IPRED 0.97–1.05 over the dosing interval); parent fit unchanged. **Presystemic conversion retained, but FPE is not identifiable with fm = 1**: the systemic parent has no other elimination route, so the model pushes FPE to 1 to limit the late metabolite formation. Urine data (median 21 % and up to 65 % of the dose excreted as unchanged parent) are incompatible with FPE ≈ 1: urine to be added next (run13) |
| run13 | run12 | run12 + urine: cumulative urinary excretion of the parent (compartment 4, reset at the 2400 h dose); parent clearance split into renal (CLR, to urine) and non-renal (CLNR, to the metabolite; all non-renal clearance assumed to form the metabolite); IIV moved from CL to CLNR; proportional error for urine | 4538.322 | n.a. (urine data added: 1256 vs 1176 obs) | Minimization successful (3.2 sig. digits), **covariance step successful**, condition number ≈ 284, no boundary problem. **FPE 0.353 (RSE 9.3 %)**, CLNR/F 0.940 L/h (17.7 %), CLR 0.822 L/h (8.7 %), V/F 14.9 L (7.9 %), KA 0.323 h⁻¹ (3.4 %), CLM/F 0.753 L/h (4.7 %), VM/F 7.97 L (6.3 %); total parent clearance 1.76 L/h (47 % renal), parent half-life ≈ 5.9 h, metabolite half-life ≈ 7.3 h. ω²(CLNR) 2.06 (RSE 15 %, CV ≈ 260 %; median ETA1 from −1.63 at CYP2D6 AS 0.5 to +2.30 at AS 3), ω²(V) 0.306, ω²(KA) 0.004 (RSE 196 %, η-shrinkage 72 %), ω²(CLM) 0.033; σ²(parent) 0.0116, σ²(metabolite) 0.0173, σ²(urine) 0.138 (CV ≈ 37 %, RSE 62 %). Parent and metabolite fits as in run12 (median DV/IPRED 1.00 and 1.01; mild CWRES trends 0–4 h after the dose: −0.3 parent, +0.3 metabolite). **Urine under-predicted** (median DV/IPRED 1.21, mean CWRES +0.26, at all times after the dose): without IIV on CLR, the between-patient variability of renal excretion goes into the urine residual error (estimates of CLR and σ²(urine) correlated, r = −0.93). ETA(CLNR)–ETA(V) correlation 0.84; ETA(KA)–ETA(CLM) −0.15 (−0.85 in run12). NM-TRAN warning on IPRED/W/Y defined in IF blocks without ELSE: expected (dose and reset records only). **New reference model** |
| run14 | run13 | run13 + IIV on FPE (logit scale, so that each individual FPE stays between 0 and 1) | 4328.682 | −209.64 vs run13 (nested, +1 parameter, critical value 3.84) | Minimization successful (3.4 sig. digits) but "problems occurred" (no parameter at a boundary); covariance step successful, condition number ≈ 540. FPE 0.619 (RSE 7.3 %), CLNR/F 0.282 L/h (26.7 %), CLR 0.821 L/h (11.9 %), V/F 7.67 L (10.6 %), KA 0.290 h⁻¹ (3.7 %), CLM/F 0.757 L/h (6.1 %), VM/F 10.1 L (6.5 %). ω²(FPE) 0.755 on the logit scale (RSE 16 %, η-shrinkage 4 %): individual FPE 0.22–0.92, median 0.36 at CYP2D6 AS 0.5 to 0.87 at AS 3. ω²(CLNR) 1.10 (RSE 24 %, vs 2.06 in run13), ω²(V) 0.045 (vs 0.306; η-shrinkage 30 %), ω²(KA) 0.012 (RSE 58 %, η-shrinkage 51 %), ω²(CLM) 0.035; σ²(parent) 0.0110, σ²(metabolite) 0.0133, σ²(urine) 0.152 (RSE 84 %). **ETA(V) no longer related to CYP2D6 and ETA(CLNR)–ETA(V) correlation gone (−0.26, vs 0.84)**: the CL–V correlation of the earlier runs reflected between-patient variability in the fraction of the dose reaching the circulation. New ETA(CLNR)–ETA(FPE) correlation 0.75 (both increase with CYP2D6 activity score). Parent and metabolite fits good (median DV/IPRED 1.00 and 1.01; slight under-prediction of the highest values, about 2 %). Urine still under-predicted (median DV/IPRED 1.23, mean IWRES +0.5 to +0.8 at all times after the dose); estimates of CLR, CLM and σ²(urine) strongly correlated (\|r\| 0.90–0.96). **Retained; new reference model** |
| run15 | run14 | run14 + IIV on CLR (exponential); urine residual error fixed (σ² 0.04, CV 20 %: with one urine sample per patient, ω²(CLR) and σ²(urine) cannot both be estimated) | 4171.850 | −156.83 vs run14 (same number of estimated parameters: no likelihood ratio test; minimization not successful) | **Minimization terminated due to rounding errors** (2.7 sig. digits), no covariance step. **Urine now centred** (median DV/IPRED 1.05, mean CWRES −0.04, vs 1.23 and +0.28 in run14): CLR 0.985 L/h, ω²(CLR) 0.055 (CV ≈ 24 %, η-shrinkage 11 %). Parent and metabolite fits unchanged (median DV/IPRED 1.00). **CLNR degenerate**: typical CLNR/F 0.006 L/h, ω² 13.8, ETABAR(CLNR) 0.69 (p < 0.001), η-shrinkage 51 %. Individual CLNR about 0.005 L/h in CYP2D6 AS 0.5–2 but median 0.81 L/h in AS 3: systemic non-renal clearance of the parent essentially present only in AS 3 patients, which a log-normal IIV cannot describe. Individual FPE median 0.40 (AS 0.5) to 0.88 (AS 3). ETA(CLR) not related to eGFR (r ≈ 0). **Not retained as such; IIV on CLR with fixed urine error kept, CYP2D6 effect on CLNR to be added (run16)** |
| run16 | run15 | run15 + CYP2D6 effect on CLNR (categorical, one typical CLNR for AS 0.5–2 and one for AS 3), mechanism-based, added before the SCM | 4111.381 | −60.47 vs run15 (+1 parameter; indicative, run15 did not converge) | Minimization successful (3.7 sig. digits) but **ω²(CLNR) near its boundary (5E-05, η-shrinkage 99 %)**: covariance step not performed. CLNR/F 0.070 L/h for AS 0.5–2 vs 1.12 L/h for AS 3 (16-fold); FPE 0.629, CLR 0.979 L/h, V/F 7.31 L, KA 0.272 h⁻¹, CLM/F 0.707 L/h, VM/F 9.66 L; ω²(V) 0.042, ω²(KA) 0.018 (η-shrinkage 39 %), ω²(CLM) 0.017, ω²(FPE) 0.651, ω²(CLR) 0.057; σ²(parent) 0.0104, σ²(metabolite) 0.0116, σ²(urine) 0.04 FIX. All analytes well described (mean CWRES 0.01–0.02; median DV/IPRED 1.00, 1.00 and 1.04 for parent, metabolite and urine; no trend with time after dose); ETABAR back to normal (all p > 0.3). The two CYP2D6 groups explain all the between-patient variability of CLNR: **IIV on CLNR to be removed (run17)**. PRED still biased by CYP2D6 (median DV/PRED of the parent 1.88 at AS 0.5 to 0.39 at AS 3; median ETA(FPE) −1.09 to +1.41): CYP2D6 on FPE expected at the SCM |
| run17 | run16 | run16 without IIV on CLNR (ω² fixed to 0, ETA numbering kept) | 4111.380 | −0.001 vs run16 (one parameter less) | Minimization successful (3.1 sig. digits), **covariance step successful**, condition number ≈ 125. CLNR/F 0.070 L/h for AS 0.5–2 (RSE 8 %) vs 1.13 L/h for AS 3 (11 %); CLR 0.979 L/h (3 %); FPE 0.629 (3 %); V/F 7.31 L (4 %); KA 0.272 h⁻¹ (5 %); CLM/F 0.707 L/h (2 %); VM/F 9.66 L (4 %). Total parent clearance 1.05 L/h in AS 0.5–2 (93 % renal, half-life ≈ 4.8 h) and 2.10 L/h in AS 3 (47 % renal, half-life ≈ 2.4 h); metabolite half-life ≈ 9.5 h. ω²(V) 0.042 (RSE 27 %, η-shrinkage 20 %), ω²(KA) 0.018 (RSE 67 %, η-shrinkage 39 %), ω²(CLM) 0.016 (27 %, 10 %), ω²(FPE) 0.651 on the logit scale (13 %, 2 %; 90 % of individual FPE between 0.31 and 0.86), ω²(CLR) 0.057 (22 %, 11 %); σ²(parent) 0.0104 (7 %), σ²(metabolite) 0.0116 (8 %), σ²(urine) 0.04 FIX. GOF as in run16 (mean CWRES 0.01–0.02; median DV/IPRED 1.00, 1.00 and 1.04 for parent, metabolite and urine). PRED still biased by CYP2D6 through FPE (median ETA(FPE) −1.09 at AS 0.5 to +1.41 at AS 3). No clear trend of the ETAs with the continuous covariates (\|r\| ≤ 0.25; ETA(CLR) vs eGFR r = −0.02). **New reference model** |
| run18 | run17 | run17 + IIV on VM (exponential, ETA(7)) | 4092.354 | −19.03 vs run17 (nested, +1 parameter, critical value 3.84) | Minimization successful (3.5 sig. digits), covariance step successful, condition number ≈ 153. ω²(VM) 0.024 (CV ≈ 16 %, RSE 35 %, η-shrinkage 27 %); ω²(CLM) 0.023 (RSE 26 %). **ω²(KA) collapses to 0.0007 (RSE 829 %, η-shrinkage 86 %, vs 0.018 in run17)**: once VM varies between patients, the IIV on KA has nothing left to explain. **CLNR/F (AS 0.5–2) 0.076 L/h with RSE 71 % (8 % in run17)**, strongly correlated with V/F (r = 0.94) and FPE (r = −0.82) in the covariance matrix: to be re-checked once the IIV on KA is removed. Other estimates stable (CLR 0.969 L/h, FPE 0.630, V/F 7.40 L, KA 0.279 h⁻¹, CLM/F 0.712 L/h, VM/F 9.85 L, CLNR/F AS 3 1.14 L/h). GOF unchanged. ETA(CLM)–ETA(VM) correlation 0.63; both slightly related to body weight (r ≈ 0.28). **IIV on VM retained**; IIV on KA to be removed (run19) |
| run19 | run18 | run18 without IIV on KA (ω² fixed to 0, ETA numbering kept) | 4092.367 | +0.01 vs run18 (one parameter less) | Minimization successful (3.8 sig. digits), "problems occurred" message without any parameter at a boundary; **covariance step successful**, condition number ≈ 91. CLNR/F 0.075 L/h for AS 0.5–2 (RSE 28 %, vs 71 % in run18) and 1.14 L/h for AS 3 (14 %); CLR 0.969 L/h (3 %); FPE 0.630 (5 %); V/F 7.39 L (5 %); KA 0.279 h⁻¹ (3 %); CLM/F 0.712 L/h (2 %); VM/F 9.85 L (4 %). Total parent clearance 1.04 L/h in AS 0.5–2 (93 % renal, half-life ≈ 4.9 h) and 2.11 L/h in AS 3 (46 % renal, half-life ≈ 2.4 h); metabolite half-life ≈ 9.6 h. ω²(V) 0.045 (RSE 22 %, η-shrinkage 15 %), ω²(CLM) 0.023 (26 %, 11 %), ω²(FPE) 0.657 on the logit scale (14 %, 2 %), ω²(CLR) 0.052 (23 %, 13 %), ω²(VM) 0.025 (32 %, 27 %); σ²(parent) 0.0104 (6 %), σ²(metabolite) 0.0103 (7 %), σ²(urine) 0.04 FIX. GOF unchanged (mean CWRES 0.01–0.04; median DV/IPRED 1.00 over the whole concentration range for parent and metabolite, 1.06 for urine). ETA correlations: CLM–VM 0.63, V–CLM 0.60, V–VM 0.53. **IIV on KA removed; new reference model** |
| run20 | run19 | Clean-up of run19, same model: ETAs of CLNR and KA removed from the code instead of fixed to 0, ETAs renumbered (1 V, 2 CLM, 3 VM, 4 FPE, 5 CLR) so that V, CLM and VM are consecutive for a later `$OMEGA BLOCK`; started from the run19 estimates | 4092.367 | 0.000 vs run19 (identical model) | Control run: OFV and all estimates identical to run19 (6 significant digits), which confirms the renumbering. Minimization successful (3.8 sig. digits, same "problems occurred" message as run19), covariance step successful, condition number ≈ 108. Standard errors slightly different from run19 (e.g. RSE of CLNR/F for AS 0.5–2 35 % vs 28 %): numerical effect of the covariance step (finite differences scaled to the initial estimates), not a change of model. Estimation 5 min (2 iterations), covariance 22 min |
| run21 | run20 | run20 + `$OMEGA BLOCK(3)` between ETA(V), ETA(CLM) and ETA(VM) | 3982.565 | −109.80 vs run20 (nested, +3 parameters, critical value 7.81) | Minimization successful (3.9 sig. digits), covariance step successful; condition number ≈ 1190 (just above 1000). Estimated correlations: V–CLM 0.74, V–VM 0.82, **CLM–VM 0.95**; ω²(V) 0.025 (RSE 26 %), ω²(CLM) 0.038 (21 %), ω²(VM) 0.051 (23 %), covariances RSE 22–25 %; ω²(FPE) 0.647 (14 %), ω²(CLR) 0.055 (19 %); η-shrinkage ≤ 12 % for all ETAs (VM 7 %, vs 27 % in run20). CLNR/F 0.070 L/h for AS 0.5–2 (RSE 32 %) and 0.93 L/h for AS 3 (18 %); CLR 0.970 L/h, FPE 0.638, V/F 7.27 L, KA 0.281 h⁻¹, CLM/F 0.716 L/h, VM/F 9.94 L (RSE ≤ 5 %). GOF very good for parent and metabolite (mean CWRES −0.00 to 0.05, SD 0.99; median DV/IPRED 1.00 and 1.01 in all CYP2D6 groups; no trend with time after dose or concentration). Urine: overall median DV/IPRED 1.04, but highest amounts under-predicted (top fifth of IPRED: median DV/IPRED 1.09, mean CWRES +1.07) and lowest slightly over-predicted (0.96); the bias follows CYP2D6 (urine DV/IPRED 1.07–1.10 at AS 0.5–1.5, 1.00 at AS 2, 0.94 at AS 3), suggesting that CLNR varies with activity score within AS 0.5–2 (one common value in the model): to be explored with the covariates. The metabolite elimination rate constant CLM/VM is almost identical in all patients (CV 5 % vs 18–21 % for CLM and VM): V/F, CLM/F and VM/F vary together, consistent with between-patient variability in a common scaling factor of these apparent parameters (e.g. bioavailability or fraction converted). PRED still biased by CYP2D6 through FPE (SCM). **New reference model** |
| run22 | run21 | run21 with one shared ETA for CLM and VM (`VM = TVVM*EXP(ETA(2))`, ETAs renumbered: 1 V, 2 CLM and VM, 3 FPE, 4 CLR), i.e. no IIV on the metabolite elimination rate constant CLM/VM | 3993.796 | +11.23 vs run21 (nested, −3 parameters, critical value 7.81) | Minimization successful (3.1 sig. digits), covariance step successful, condition number ≈ 94 (vs ≈ 1190 in run21). ω²(V) 0.027 (RSE 27 %), ω²(CLM, VM) 0.036 (22 %), correlation V–(CLM, VM) 0.71; η-shrinkage ≤ 13 %; THETAs close to run21 (CLNR/F AS 0.5–2 0.082 L/h, RSE 41 %). GOF unchanged vs run21. Simpler and more stable, but significantly worse fit (the test is conservative here, since a correlation of 1 lies on the boundary of the parameter space): **rejected, run21 remains the reference**, run22 is kept as a fallback base model if later runs (SCM, bootstrap) become unstable |
| run23 | run21 | run21 with the M3 method for the 40 parent BLQ values (likelihood of being below the LOQ, `F_FLAG`, `MDVRES = 1`; parent proportional SD written as THETA(9) with σ fixed to 1, same error model; `METHOD=1 LAPLACIAN INTERACTION`): sensitivity analysis | 4175.429 | n.a. (BLQ records contribute a likelihood instead of a normal density: OFV not comparable with run21) | Minimization successful (3.0 sig. digits) with "problems occurred"; covariance step aborted (R matrix algorithmically singular, numerical derivatives required by LAPLACIAN). Estimation 66 min (vs 13 min for run21). All estimates within ±4 % of run21 except CLNR/F AS 0.5–2 (+9 %, RSE 32 % in run21) and cov(V, CLM) (+10 %); CLNR/F AS 3 −0.1 % and FPE −1 % although 12 of the 17 BLQ patients are AS 3; parent σ² 0.0100 vs 0.0103. Individual parameters almost identical (r ≥ 0.98). GOF unchanged. As in the indisulam example (Keizer et al.), M3 gives the same estimates but is less stable and much slower: **all data method confirmed, run21 remains the base model** |

---

## Key modelling decisions

| Topic | Decision | Justification |
|---|---|---|
| BLQ values (parent < 1 µg/L) | All data method (reported values kept) | Values reported in the dataset; 6.8 % BLQ, concentrated in CYP2D6 AS 3 patients (M1 would remove information from this subgroup). M3 sensitivity analysis (run23): same estimates (within ±4 %, CLNR/F AS 0.5–2 +9 %), but covariance step aborted and estimation 5 times slower: all data kept |
| Residual error model | Proportional | Additive rejected (run03, ΔOFV +597.9); combined not supported (run04, additive σ → 0, ΔOFV +0.03) |
| Flip-flop | Excluded (KA > K) | KA > K in run02; constrained KA < K rejected (run05, ΔOFV +9.5, ratio at its bound); IW1 Phase 1 IV/oral data show identical IV and oral half-lives (ratio 1.00, 95 % CI 0.90–1.10) |
| Absorption delay | No lag time | ALAG1 estimated at 0 (run06, ΔOFV +0.02); concentrations already rise 0.4–0.6 h after the dose in some patients |
| Number of compartments (parent) | One compartment | Two-compartment model not supported (run07: ΔOFV −3.09 for 2 parameters, covariance step aborted, small and rapidly equilibrating peripheral compartment); IW1 Phase 1 IV profiles declined monoexponentially (confirmed by PKanalix compartmental fits) |
| PREDPP routine | ADVAN7 (general linear model) from run09 | Same model and OFV as the ADVAN13 version (run09 vs run02, ΔOFV < 0.001); faster and more precise (matrix exponential instead of step-by-step ODE solving), and allows adding the metabolite and urine compartments. Linearity supported by IW1 (log-linear IV decline at ~1000-fold higher concentrations). ODEs kept as comments in the control streams |
| Metabolite formation | Presystemic (first-pass) conversion + systemic conversion of the parent | run12 vs run11: ΔOFV −662.7 for 1 parameter, early metabolite under-prediction corrected, metabolite residual error halved. FPE not identifiable with fm = 1 in run12 (upper bound); estimated at 0.353 (RSE 9 %) once the renal route of the parent was added (run13)|
| Renal elimination of the parent | Parent clearance split into renal (CLR, to urine) and non-renal (CLNR, forming the metabolite) | run13: the urine data make FPE identifiable (0.353, RSE 9 %, vs upper bound in run12) and the covariance step succeeds. Two separate parameters so that eGFR (renal) and CYP2D6 (non-renal) can each be tested on the process they affect. IIV on CLNR at first (ETA(CL) was driven by CYP2D6 in run12), later replaced by the CYP2D6 groups (see CYP2D6 on CLNR and IIV on CLNR) |
| IIV on FPE | Included, on the logit scale | run14: ΔOFV −209.6 for 1 parameter; individual FPE strongly related to CYP2D6; removes the CYP2D6 trend of ETA(V) and the ETA(CL)–ETA(V) correlation of earlier runs (no `$OMEGA BLOCK` needed for CL–V). The logit transformation keeps each individual FPE between 0 and 1 (an exponential IIV could exceed 1) |
| IIV on CLR and urine residual error | IIV on CLR (exponential); urine proportional error fixed (σ² 0.04, CV 20 %) | run15: with one urine sample per patient, ω²(CLR) and σ²(urine) cannot be separated (only their sum, about 0.15 in run14, is informed by the data), so σ² was fixed to a plausible assay + collection error and the rest is attributed to CLR (ω² 0.055, CV ≈ 24 %, η-shrinkage 11 %). Without IIV on CLR the urine was under-predicted (median DV/IPRED 1.23 in run14 vs 1.05 in run15) |
| CYP2D6 on CLNR | Categorical, AS 3 vs AS 0.5–2 (one THETA per group), included before the SCM | run15: estimation failed without it (systemic non-renal clearance about 0 except in AS 3 patients, which a log-normal IIV cannot describe). run16: CLNR/F 0.07 vs 1.12 L/h, ΔOFV −60.5; mechanism: CYP2D6 forms the active metabolite, AS 3 = ultrarapid metabolisers. A continuous relationship with the activity score is not supported (it would need an exponent of about 12 between AS 2 and AS 3) |
| IIV on CLNR | Not included | run16: ω²(CLNR) → 0 (5E-05, η-shrinkage 99 %) once the two CYP2D6 groups were included; run17: same OFV with one parameter less, covariance step successful |
| IIV on VM | Included (exponential) | run18: ΔOFV −19.0 for 1 parameter, ω² 0.024 (CV ≈ 16 %), η-shrinkage 27 % |
| IIV on KA | Not included | Significant on the parent alone (run10: ΔOFV −5.24, ω² 0.029, RSE 34 %, η-shrinkage 52 %; the covariance failure of run08, same model, was caused by the ADVAN13 solver), but no longer supported once the variability of the metabolite was modelled: ω² 0.0007 with RSE 829 % in run18 (after adding IIV on VM); run19 without it gives the same OFV (+0.01) with one parameter less |
| Correlations between random effects | `$OMEGA BLOCK(3)` between V, CLM and VM; FPE and CLR independent | run21: ΔOFV −109.8 for 3 parameters, correlations 0.74–0.95, all η-shrinkage ≤ 12 %. The CLM–VM correlation (0.95) explains the condition number of about 1190 (covariance step successful). A shared ETA for CLM and VM was rejected (run22: ΔOFV +11.2 for 3 parameters less, although its condition number was 94); run22 kept as a fallback if the SCM or bootstrap runs become unstable|

---

## Next steps

Planned model development (one change per run, see the run log above):

1. **Covariates (SCM)** on the base model (run21): CYP2D6 activity score on FPE (strong trend of ETA(FPE)) and a more detailed CYP2D6 effect on CLNR (urine bias by activity score in run21); eGFR on CLR (no trend so far); body weight on V, CLM and VM (r 0.21–0.29).
2. **Evaluation and use of the final model**: GOF, VPC/pcVPC, bootstrap, comparison with Phase 1 (IW1), exposure-response on tumour size and Phase 3 dosing discussion.

---

## Use of AI tools

Claude (Anthropic) was used as an assistant in this project:

- **Repository set-up:** folder structure, README, `.gitignore` and `.gitattributes`.
- **NONMEM models:** the control streams are written by the team, then reviewed and corrected with the help of Claude (syntax, coding of the model, initial estimates).
- **R scripts:** help with writing, commenting and debugging code.
- **Documentation:** wording of the run log and of the key modelling decisions in this README, based on the team's interpretation of each run.

All modelling choices, model runs (NONMEM/PsN/Pirana) and the interpretation of the results are made and checked by the team.
