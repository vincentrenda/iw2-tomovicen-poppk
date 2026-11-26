# IW2 – Tomovicen Phase 2 PopPK / exposure–response (PMX001)

Integrative Work 2 – UCLouvain / KU Leuven Advanced Master in Pharmacometrics, 2026–2027.

Population PK analysis of tomovicen (oral prodrug) and its active metabolite in women with HR+ breast cancer (Phase 2, 1 mg PO once daily for ~100 days, 80 patients), followed by covariate analysis, model evaluation, exposure–response on tumour size and a Phase 3 dosing discussion.

> **Private repository** – contains course data. Do not make it public and do not share the data outside the group.

---

## 👉 Just want the current model?

Open the **[`latest/`](latest/)** folder. It always contains **only** the current reference model (`.mod`) and its results. You don't need to look anywhere else.

The full history of all runs is in [`runs/`](runs/), and the run log below tells you what each run changed.

---

## Repository structure

```
iw2-tomovicen-poppk/
├── README.md            <- this file (overview + run log)
├── .gitignore           <- files Git ignores (NONMEM/PsN temporary files...)
│
├── latest/              <- current reference model ONLY (replaced at each new best run)
│
├── runs/                <- ALL runs, one folder per run
│   ├── run01/           <- run01.mod + its results (.lst, .ext, tables, GOF plots)
│   ├── run02/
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
├── reference/IW1/       <- Phase 1 (IW1) final estimates, for comparison
└── report/              <- report drafts
```

### What goes in a run folder (`runs/runXX/`)

| File | Content |
|---|---|
| `runXX.mod` | NONMEM control stream (with the PsN/Pirana header `;; 1. Based on:` / `;; 2. Description:`) |
| `runXX.lst` | NONMEM output (estimates, OFV, messages) |
| `runXX.ext` | Parameter estimates per iteration (final line = final estimates) |
| `runXX.cov`, `runXX.cor`, `runXX.coi` | Covariance, correlation and inverse covariance matrices (if `$COV` ran) |
| `runXX.phi` | Individual ETA estimates and individual OFV |
| `sdtabXX`, `patabXX`, `cotabXX`, `catabXX` | Output tables (table number = run number) |
| `gof/` | GOF plots (PDF/PNG) |

> **Note on `$DATA`:** the `.mod` files point to `IW2_NONMEM.csv` in the folder where NONMEM is run. To re-run a model from this repository, copy `data/IW2_NONMEM.csv` next to the `.mod` file (or change the path to `../../data/IW2_NONMEM.csv`).

### Data (`data/`)

| File | Content |
|---|---|
| `IW2_Dataset_001_2627.txt` | Original dataset as provided for the course |
| `IW2_Dataset_clean.csv` | Cleaned original dataset (input of the preparation script) |
| `IW2_NONMEM.csv` | NONMEM-ready dataset, created by `scripts/data_preparation/prepare_nonmem_dataset.R` |
| `IW2_NONMEM_data_dictionary.pdf` | Description of every column and code (CMT, FLAG, EVID, ETHN...) |

The big PsN working folders (`modelfit_dir`, `vpc_dir`, `scm_dir`, `bootstrap_dir`...) are **not** uploaded (see `.gitignore`). Copy only the useful outputs (plots, `results.csv`) into the run folder or into `results/`.

---

## Workflow

**Vincent (models):** for each new run
1. Create `runs/runXX/` and put the `.mod` + results inside.
2. Add one line to the run log below.
3. If the run becomes the new reference model: empty `latest/`, copy the content of `runs/runXX/` into it, and update the "Current model" line.
4. Commit with a short message, e.g. `run03: add metabolite compartment (dOFV -245)`.

**Everyone:**
- Always **Pull** before starting to work (RStudio → Git tab → Pull), and **Push** when done.
- Work mainly in your own folders to avoid conflicts: models in `runs/` + `latest/`, analysis scripts in `scripts/<task>/`, final outputs in `results/`.
- Scripts read the model outputs from `latest/` (or from a specific `runs/runXX/`) with relative paths.

---

## Team

| Member | Tasks |
|---|---|
| Vincent | Base and final models (NONMEM/PsN/Pirana), launches all runs |
| Member 2 | EDA, then VPC / pcVPC |
| Member 3 | SCM preparation, final SCM, then exposure–response |
| Member 4 | Bootstrap, GOF scripts, comparison with Phase 1 parameters |
| All | Phase 3 dosing discussion and report |

---

## Run log

**Current model (`latest/`):** run01

| Run | Based on | Description (one change per run) | OFV | ΔOFV | Notes / decision |
|---|---|---|---|---|---|
| run01 | – | Parent only, 1-cmt + depot (ADVAN13), first-order absorption, IIV on CL and V, proportional error, BLQ excluded (M1) | 1379.645 | – | Minimization successful, covariance step successful. CL/F 3.34 L/h, V/F 15.1 L, KA 0.184 h⁻¹; ω²(CL) 0.517, ω²(V) 0.293; σ²(prop) 0.0111. Starting point for metabolite + urine |

---

## Use of AI tools

Claude (Anthropic) was used as an assistant in this project:

- **Repository set-up:** folder structure, README, `.gitignore` and `.gitattributes`.
- **NONMEM models:** the control streams are written by the team, then reviewed and corrected with the help of Claude (syntax, coding of the model, initial estimates).
- **R scripts:** help with writing, commenting and debugging code.

All modelling choices, model runs (NONMEM/PsN/Pirana) and the interpretation of the results are made and checked by the team. Commits made with Claude's help are marked `Co-Authored-By: Claude` in the commit history.
