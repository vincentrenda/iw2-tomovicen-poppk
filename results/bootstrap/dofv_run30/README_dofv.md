# dOFV evaluation of the run30 bootstrap

Diagnostic of the bootstrap uncertainty proposed by Dosne, Niebecker and Karlsson (J Pharmacokinet Pharmacodyn 2016;43:597-608): each of the 500 bootstrap parameter vectors (boot1, 200 samples, and boot2, 300 samples) is used to evaluate the likelihood of the **original** data. The resulting dOFV (OFV with the bootstrap parameters minus the OFV of run30) is compared with a chi-square distribution with degrees of freedom equal to the number of estimated parameters (23 for run30: 16 THETAs, 5 OMEGA elements, 2 SIGMAs; the urine SIGMA is fixed). The uncertainty is considered appropriate if the dOFV distribution lies on or below the chi-square distribution.

This is what PsN `bootstrap -dofv` does after the bootstrap. Since the option was not set, the same evaluations were run afterwards: no re-estimation is needed, only one OFV evaluation per parameter vector.

## Method
- 501 models (`dofv_models.zip`), written by `scripts/bootstrap/make_dofv_models.R` (R version of the script first used; its last section checks that it gives exactly the files in the zip): run30 (`runs/run30_boot.mod`) on the original dataset with `$ESTIMATION METHOD=1 INTERACTION MAXEVAL=0`, parameters set to the estimates of one bootstrap sample (from the two `raw_results_run30_boot.csv` files). `dofv_000` uses the run30 final estimates (reference OFV). `dofv_key.csv` links each model to its bootstrap sample.
- Run with `run_dofv.bat` (PsN `execute`, 3 batches of 167 models, 11 in parallel) on 10/12/2026, 22:49 to 23:12 (23 min).
- All 500 bootstrap samples included (successful minimizations and rounding errors, as in the bootstrap summary).

## Results
- Reference: `dofv_000` OFV = 3665.443, identical to run30.
- dOFV of the 500 samples: median 23.7 (chi-square(23): 22.3), mean 33.0 (23); 5th, 25th, 75th and 95th percentiles 10.9, 17.7, 33.1 and 67.7 (chi-square(23): 13.1, 18.1, 27.1 and 35.2); range 7.4 to 568.
- 108 of 500 samples (21.6 %) have a dOFV above the 95th percentile of chi-square(23) (expected: 5 %).
- Same picture with the 488 successful minimizations only (median 23.8, 21.9 % above 35.2). The 12 samples with rounding errors have dOFV between 14.8 and 38.7.
- The largest dOFV are found in samples where CLNR at AS 3, or the IIV on FPE, differ most from run30 (Spearman rho 0.40 and 0.35 between dOFV and the distance to the run30 estimate); 13 of the 19 samples with omega2(FPE) < 1e-4 and 11 of the 17 samples with a V-CLM correlation > 0.99 are above 35.2.

## Files
- `dofv_results.csv`: one line per model (dofv number, bootstrap set and sample, bootstrap minimization status, OFV on the original data, dOFV).
- `dofv_vs_chisq23.png`: sorted dOFV against the chi-square(23) quantiles.
- `psn_raw_results/`: PsN raw results of the 3 batches (OFV of each model).
- `results/bootstrap/run30_b1_200/dofv_original_data.csv` and `results/bootstrap/run30_b2_300/dofv_original_data.csv`: the same dOFV split by bootstrap (columns model = bootstrap sample, ofv, dofv), in the format read by `scripts/bootstrap/dofv_combined.R`.
- `dofv_models.zip`, `dofv_key.csv`, `run_dofv.bat`: to rerun the evaluation (unzip into an empty folder at the same depth as `runs/dofv_run30/`, so that `$DATA ../../data/IW2_NONMEM.csv` points to the dataset).

Interpretation: see the bootstrap summary (Stan).
