# Drift-Modulated Fick's Law Algorithm (`FLA_Drift` / `SGCFLA`) for Constrained AC-OPF

Replication package (MATLAB/MATPOWER simulation suite, raw benchmark datasets, SHA-256 checksums, and Python statistical/plotting scripts) for the manuscript:

> **Title:** A Drift-Modulated Fick's Law Algorithm for AC Optimal Power Flow under Valve-Point Loading Effects  
> **Author:** Santiago Fabricio Torres Vacacela (ORCID: 0009-0002-3413-3461)  
> **Affiliation:** Faculty of Engineering Science, Universidad Técnica Estatal de Quevedo (UTEQ), Quevedo, Ecuador  
> **Archive:** Release `v1.0.0` archived via Zenodo (persistent DOI linked on the GitHub repository page and manuscript Declarations)  
> **Licence:** 3-clause BSD Licence (see `LICENSE`)

---

## 1. Repository Layout

```text
drift-modulated-fla-ac-opf/
├── AC_OPF_Benchmark_Suite.m       # Experiment E1: IEEE 30-bus VPL, 6 algorithms, n = 30 paired runs
├── run_E2_NoVPL.m                 # Experiment E2: IEEE 30-bus quadratic (no VPL), 4 algorithms, n = 10
├── run_E3_LoadLevels.m            # Experiment E3: IEEE 30-bus VPL at kappa = 0.90 and 1.15, 3 algorithms, n = 10
├── run_E4_IEEE57.m                # Experiment E4: IEEE 57-bus quadratic validation, 4 algorithms, n = 10
├── run_E5_Sensitivity.m           # Experiment E5: Parameter sensitivity sweep on SGCFLA, 5 configs, n = 10
├── export_median_dispatch.m       # Exports representative E1 SGCFLA median-run dispatch (Run 23, seed 123)
├── verify_repro_and_sha256.m      # Independent bit-for-bit reproducibility check (Run 1, seed 101)
├── generate_figures_and_macros.py # Vector figure generation (PDF + 600 DPI PNG) and LaTeX macro summary
├── EXPERIMENT_PLAN.md             # Pre-specified experimental protocol
├── CHANGELOG.md                   # Timestamped design amendments and protocol locks
├── LICENSE                        # 3-clause BSD Licence
├── SHA256SUMS_release.txt         # Complete SHA-256 checksums for all files in release v1.0.0
├── README.md                      # Repository documentation and reproduction instructions
├── results_E1/                    # Frozen E1 CSVs, best_dispatch.csv, median_dispatch.csv, SHA256SUMS.txt
├── results_E2/                    # Frozen E2 CSVs (checksums in SHA256SUMS_release.txt)
├── results_E3_k090/               # Frozen E3 Batch 1 (kappa = 0.90) CSVs + SHA256SUMS.txt
├── results_E3_k115/               # Frozen E3 Batch 2 (kappa = 1.15) CSVs + SHA256SUMS.txt
├── results_E4/                    # Frozen E4 CSVs (checksums in SHA256SUMS_release.txt)
├── results_E5/                    # Frozen E5 sensitivity CSVs + SHA256SUMS.txt
└── figures_output/                # Publication-ready vector PDFs and 600 DPI PNG figures
```

---

## 2. Software and Hardware Environment

All simulations were executed sequentially (single-threaded, without parallel pools) on the following workstation:

* **CPU / RAM / OS:** Intel Core i5-10300H @ 2.50 GHz, 16.0 GB RAM, 64-bit Windows
* **Optimisation & Power Flow:** MATLAB R2018a (v9.4) + MATPOWER 8.1 (3-clause BSD licence)
* **Newton--Raphson AC-PF Settings:** `pf.tol = 1e-8`, `pf.nr.max_it = 10`, `pf.enforce_q_lims = 0` during candidate search
* **Independent Post-Run Verification:** `runpf` re-evaluated on every final best dispatch with `pf.enforce_q_lims = 1`, logging PV-to-PQ bus conversions, generator voltage deviations, and normalised constraint residuals ($\max g \le 10^{-4}$)
* **Post-Processing & Figures:** Python 3.11 (`numpy`, `scipy`, `pandas`, `matplotlib`)

---

## 3. Experimental Protocol, Seeds, and Evaluation Budgets

For each paired run $r$, Mersenne Twister seed `base_seed + r` constructs one shared Opposition-Based Learning (OBL) pool of $2N$ candidates and selects the top $N$ individuals reused across all compared algorithms. Each algorithm then runs from its own stream `base_seed + 1000*r + a`.

| Exp. | System & Cost Model | Algorithms | Runs ($n$) | Base / Seeds | Algorithm FE (+ Shared OBL) | Deterministic MIPS Ref. ($/h) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **E1** | IEEE 30-bus ($\kappa=1.00$), Quad. + VPL | `SGCFLA`, `FLA_Drift`, `FLA_Tent`, `FLA_Orig`, `PSO`, `GWO` | 30 | 100 | 20,050 (+100) | N/A (VPL non-smooth) |
| **E2** | IEEE 30-bus ($\kappa=1.00$), Quadratic | `SGCFLA`, `FLA_Drift`, `PSO`, `FLA_Orig` | 10 | 200 | 20,050 (+100) | 802.9001 (`1e-9`: 802.899043) |
| **E3a** | IEEE 30-bus ($\kappa=0.90$), Quad. + VPL | `SGCFLA`, `FLA_Drift`, `PSO` | 10 | 300 | 20,050 (+100) | 701.2742 (quad. only, 80.58% load) |
| **E3b** | IEEE 30-bus ($\kappa=1.15$), Quad. + VPL | `SGCFLA`, `FLA_Drift`, `PSO` | 10 | 350 | 20,050 (+100) | 963.2136 (quad. only, 98.92% load) |
| **E4** | IEEE 57-bus, Quadratic (`RATE_A = 200 MVA`) | `SGCFLA`, `FLA_Drift`, `PSO`, `FLA_Orig` | 10 | 400 | 20,050 (+100) | 41,737.7867 (95.66% load) |
| **E5** | IEEE 30-bus ($\kappa=1.00$), Quad. + VPL | `SGCFLA` (5 parameter configs) | 10 | 101--110 (from E1) | 20,050 / 20,040 / 20,000 / 10,050 (+2N OBL) | N/A (VPL non-smooth) |

* **Penalty Barrier (E1--E4):** Static dimensionless linear-plus-quadratic barrier with $\lambda_1 = 10^5$, $\lambda_2 = 10^7$, and feasibility tolerance $\max g \le 10^{-4}$ without case-specific recalibration.
* **Representative E1 Dispatches:** `results_E1/best_dispatch.csv` stores the lowest-cost feasible `SGCFLA` run (Run 7, seed 107, `836.4976 $/h`); `results_E1/median_dispatch.csv` stores the real feasible run closest to the `SGCFLA` sample median (Run 23, seed 123, rank 15/30, `837.9199 $/h`).

---

## 4. How to Reproduce the Experiments and Figures

1. **Install prerequisites:** Add MATPOWER 8.1 to the MATLAB search path (`install_matpower` or `addpath`).
2. **Run a benchmark script in MATLAB:**
   * Experiment E1: `run('AC_OPF_Benchmark_Suite.m')`
   * Experiment E2: `run('run_E2_NoVPL.m')`
   * Experiment E3: set `batch_mode = 1;` ($\kappa=0.90$) or `batch_mode = 2;` ($\kappa=1.15$) in `run_E3_LoadLevels.m`, then run.
   * Experiment E4: `run('run_E4_IEEE57.m')`
   * Experiment E5: set `run_mode = 1;` in `run_E5_Sensitivity.m`, then run (`run_mode = 0;` executes a fast isolated smoke test).
   * Each script runs the independent `pf.enforce_q_lims = 1` verification and exports all CSV files. Complete release checksums are archived in `SHA256SUMS_release.txt`.
3. **Regenerate figures in Python 3.11:**
   ```bash
   python generate_figures_and_macros.py
   ```
4. **Verify file integrity (Windows PowerShell):**
   ```powershell
   Get-FileHash .\results_E1\*.csv -Algorithm SHA256
   ```

---

## 5. Reproducibility Notes

* Exact bit-for-bit reproducibility (`diff = 0.00e+00`) of the unified E1 script was verified on Run 1 (seed 101) for both `SGCFLA` and `PSO` against the archived CSV outputs on the reference MATLAB R2018a / 64-bit Windows workstation (`verify_repro_and_sha256.m`).
* Wall-clock timing outliers on the sequential workstation (Run 1 of `FLA_Drift` in E3a/E3b and the power-loss standby event on `N30_T667` Run 2 in E5) are retained without exclusion in the raw CSVs and documented in `CHANGELOG.md`.
* Because IEEE 754 BLAS/LAPACK implementations vary slightly across MATLAB releases, CPU architectures, and operating systems, cross-platform reproductions may show minor numerical floating-point differences while preserving statistical conclusions.

---

## 6. Citation and Licence

All source code in this repository is distributed under the **3-clause BSD Licence** (see `LICENSE`), compatible with MATPOWER 8.1. Please cite the companion manuscript and the Zenodo archive DOI for release `v1.0.0`.