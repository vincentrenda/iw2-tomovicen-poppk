# dOFV evaluation of the run30 bootstrap

Diagnostic of the bootstrap uncertainty proposed by Dosne, Niebecker and Karlsson (J Pharmacokinet Pharmacodyn 2016;43:597-608): each of the 500 bootstrap parameter vectors (boot1, 200 samples, and boot2, 300 samples) is used to evaluate the likelihood of the **original** data. The resulting dOFV (OFV with the bootstrap parameters minus the OFV of run30) is compared with a chi-square distribution with degrees of freedom equal to the number of estimated parameters (23 for run30: 16 THETAs, 5 OMEGA elements, 2 SIGMAs; the urine SIGMA is fixed). The uncertainty is considered appropriate if the dOFV distribution lies on or below the chi-square distribution.

This is what PsN `bootstrap -dofv` does after the bootstrap. Since the option was not set, the same evaluations were run afterwards (10/12/2026): no re-estimation is needed, only one OFV evaluation per parameter vector. All 500 bootstrap samples are included (successful minimizations and rounding errors, as in the bootstrap summary).

## How it was done, step by step

| Step | Tool | Reads | Gives |
|---|---|---|---|
| 1. Write the 501 models | `scripts/bootstrap/make_dofv_models.R` | `runs/run30_boot.mod`, the two `raw_results_run30_boot.csv` | `dofv_000.mod` to `dofv_500.mod` (`dofv_models.zip`) |
| 2. Run them | `run_dofv.bat` (PsN `execute`) | the 501 models | one OFV per model (`psn_raw_results/`) |
| 3. Compute the dOFV | `scripts/bootstrap/dofv_results.R` | `psn_raw_results/`, the two `raw_results_run30_boot.csv` | `dofv_results.csv`, the two `dofv_original_data.csv`, the numbers of the Results section, the plot |
| 4. Combined summary | `scripts/bootstrap/dofv_combined.R` (Stan) | the two `dofv_original_data.csv` | summary and plot in `results/bootstrap/bootstrap_run30_combined/` |

### Step 1 - Write the 501 models (`make_dofv_models.R`)
Each model is a copy of run30 (`runs/run30_boot.mod`, the run30 model used for the bootstrap) in which only three things change:
- `$THETA`, `$OMEGA` and `$SIGMA` contain the estimates of one bootstrap sample: the 23 estimated parameters, read from one line of `raw_results_run30_boot.csv` (the urine SIGMA stays 0.04 FIX);
- `$ESTIMATION METHOD=1 INTERACTION MAXEVAL=0`: NONMEM does not minimise, it only computes the OFV of the original data with these parameters;
- `$DATA ../../data/IW2_NONMEM.csv`, because the models are one folder deeper than `runs/`.

`dofv_000` contains the run30 final estimates (reference OFV), `dofv_001` to `dofv_200` the boot1 samples 1 to 200, and `dofv_201` to `dofv_500` the boot2 samples 1 to 300 (`dofv_key.csv`). Writing 501 files by hand is not realistic, so the script does it with a loop.

### Step 2 - Run them (`run_dofv.bat`)
A Windows batch file: a list of commands run one after the other, as if typed in the command prompt. It is started by a double-click. What each line does:
- `cd /d "%~dp0"`: go to the folder that contains the .bat (`%~dp0`), so that PsN finds the models wherever the file is started from.
- `if not exist dofv_500.mod tar -xf dofv_models.zip`: if the models are not there yet, unzip them (`tar` is included in Windows 10 and 11).
- `if not exist dofv_500.mod (echo ERROR ... & pause & exit /b 1)`: if they are still missing, show an error and stop, instead of starting PsN without models.
- `call execute dofv_000.mod ... dofv_166.mod -threads=11`, three times (models 0-166, 167-333, 334-500): PsN `execute` on 167 models, 11 run at the same time. `call` is needed because `execute` is itself a batch file: without it, Windows would stop after the first batch. Three batches keep each command line well below the Windows limit (8,191 characters), and a failed batch can be rerun alone.
- the `echo` lines show the progress; `pause` keeps the window open at the end.

Each batch gives a `modelfit_dir` with a `raw_results_<first model>.csv` (one line per model, with its OFV); these three files are copied in `psn_raw_results/`. The .bat of this folder is the exact file that was run (10/12/2026, 22:49 to 23:12, 23 min).

### Step 3 - Compute the dOFV (`dofv_results.R`)
- reads the OFV of the 501 models. PsN numbers the models of each batch 1, 2, 3..., so the model number is the first model of the batch + the PsN number - 1;
- checks that the parameters of each model (repeated in the PsN results) are exactly the estimates of its bootstrap sample, i.e. that no model was mixed up;
- dOFV = OFV - OFV of `dofv_000`;
- writes the dOFV table and one `dofv_original_data.csv` per bootstrap, prints the numbers of the Results section and draws the plot.

### How the scripts were made (generative AI)
The models that were run (`dofv_models.zip`) and the result files of this folder were made during the analysis with Python code written by Claude (Anthropic, generative AI); this code was not kept. The two R scripts are the R versions of that code, written afterwards so that every step can be rerun and checked in R. Each one writes its own copies in `runs/dofv_run30_R/` (ignored by Git, nothing in `results/` is overwritten) and compares them with the files actually used: `make_dofv_models.R` must give the same 501 models (byte for byte), `dofv_results.R` the same values.

## Results
- Reference: `dofv_000` OFV = 3665.443, identical to run30.
- dOFV of the 500 samples: median 23.7 (chi-square(23): 22.3), mean 33.0 (23); 5th, 25th, 75th and 95th percentiles 10.9, 17.7, 33.1 and 67.7 (chi-square(23): 13.1, 18.1, 27.1 and 35.2); range 7.4 to 568.
- 108 of 500 samples (21.6 %) have a dOFV above the 95th percentile of chi-square(23) (expected: 5 %).
- Same picture with the 488 successful minimizations only (median 23.8, 21.9 % above 35.2). The 12 samples with rounding errors have dOFV between 14.8 and 38.7.
- The largest dOFV are found in samples where CLNR at AS 3, or the IIV on FPE, differ most from run30 (Spearman rho 0.40 and 0.35 between dOFV and the distance to the run30 estimate); 13 of the 19 samples with omega2(FPE) < 1e-4 and 11 of the 17 samples with a V-CLM correlation > 0.99 are above 35.2.

Interpretation: see `results/bootstrap/bootstrap_run30_combined/parameter_interpretation_run30.docx` (Stan).

## Files
- `dofv_results.csv`: one line per model (dofv number, bootstrap set and sample, bootstrap minimization status, OFV on the original data, dOFV).
- `dofv_vs_chisq23.png`: sorted dOFV against the chi-square(23) quantiles (first version of the plot; `dofv_results.R` draws the same plot in `runs/dofv_run30_R/results/`).
- `psn_raw_results/`: PsN raw results of the 3 batches (OFV of each model).
- `results/bootstrap/run30_b1_200/dofv_original_data.csv` and `results/bootstrap/run30_b2_300/dofv_original_data.csv`: the same dOFV split by bootstrap (columns model = bootstrap sample, ofv, dofv), in the format read by `scripts/bootstrap/dofv_combined.R`.
- `dofv_models.zip`, `dofv_key.csv`, `run_dofv.bat`: the 501 models, the link between each model and its bootstrap sample, and the file that runs them.

## To rerun the evaluation
1. Create an empty folder at the same depth as `runs/dofv_run30/` (so that `$DATA ../../data/IW2_NONMEM.csv` points to the dataset), copy `run_dofv.bat` and `dofv_models.zip` into it and double-click the .bat (about 25 min). The models can also be rewritten with `make_dofv_models.R`.
2. Copy the three `raw_results_dofv_*.csv` from `modelfit_dir1` to `modelfit_dir3` into `psn_raw_results/` and run `dofv_results.R`.
