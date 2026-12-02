# Pre-Registered Supplemental Experiment Plan (E2–E5)

**Date locked:** 2026-11-23 (prior to executing any supplemental experiment)  
**Environment:** MATLAB R2018a (9.4) + MATPOWER 8.1, sequential execution, `pf.tol = 1e-8`, `pf.nr.max_it = 10`, search `pf.enforce_q_lims = 0`, independent post-run verification `pf.enforce_q_lims = 1`.  
**Common penalty barrier:** Static dimensionless linear-plus-quadratic barrier (`lambda_1 = 1e5`, `lambda_2 = 1e7`, feasibility tolerance `max(g) <= 1e-4`), unchanged from E1 across all test systems unless explicitly varied in E5.  
**Common evaluation budget:** `N = 50`, `T_max = 400`, `20,050` FE per algorithm call + `100` shared OBL FE per run (unless varied in E5).

## 1. Experiment E4 (Priority 1) — Scalability on IEEE 57-Bus (`run_E4_IEEE57.m`)
- **System:** MATPOWER `case57` (57 buses, 7 generators at buses `[1, 2, 3, 6, 8, 9, 12]`, 80 branches, 1,250.80 MW / 336.40 MVAr, 17 fixed-tap transformers, 3 fixed shunts at buses 18, 25, 53).
- **Objective:** Native quadratic fuel cost (deterministic `runopf` reference: `41,737.7867 $/h`, max line loading `95.66%`).
- **Constraints:** Native voltage envelope `[0.94, 1.06]` p.u. (width `0.12` p.u.), explicit uniform thermal rating `RATE_A = 200 MVA` across all 80 branches, native `PMIN/PMAX/QMIN/QMAX`.
- **Decision space:** `D = 13` (`P_G2..P_G7`, `V_G1..V_G7`).
- **Algorithms (4):** `SGCFLA`, `FLA_Orig`, `FLA_Drift`, `PSO`.
- **Runs & seeds:** 10 paired runs (`base_seed = 400`, OBL `400+r`, stream `400+1000*r+a`).

## 2. Experiment E2 (Priority 2) — Quadratic AC-OPF without VPL on IEEE 30-Bus (`run_E2_NoVPL.m`)
- **System:** Identical Section 3 IEEE 30-bus model (`V in [0.95, 1.05]` p.u., active `RATE_A`, `D = 11`) with sinusoidal VPL terms disabled (`d_k = 0`).
- **Deterministic reference:** `runopf` = `802.9001 $/h` (max line loading `88.20%`).
- **Algorithms (4):** `SGCFLA`, `FLA_Orig`, `FLA_Drift`, `PSO`.
- **Runs & seeds:** 10 paired runs (`base_seed = 200`).

## 3. Experiment E3 (Priority 3) — Load-Level Sensitivity on IEEE 30-Bus with VPL (`run_E3_LoadLevels.m`)
- **System:** Identical Section 3 IEEE 30-bus VPL model under two pre-verified feasible load-scaling regimes:
  - Light-load regime: `kappa = 0.90` (255.06 MW / 113.58 MVAr; quadratic `runopf = 701.2742 $/h`, `MaxL = 80.58%`).
  - High-stress regime: `kappa = 1.15` (325.91 MW / 145.13 MVAr; nominal `runpf` diverges; quadratic `runopf = 963.2136 $/h`, `MaxL = 98.92%`).
- **Algorithms (3):** `SGCFLA`, `FLA_Drift`, `PSO`.
- **Runs & seeds:** 10 paired runs per regime (`base_seed = 300` for `kappa = 0.90`; `base_seed = 350` for `kappa = 1.15`).

## 4. Experiment E5 (Priority 4) — One-Factor-At-a-Time (OFAT) Parameter Sensitivity (`run_E5_Sensitivity.m`)
- **System:** Identical Section 3 IEEE 30-bus VPL model (`kappa = 1.00`).
- **Controlled OFAT grid (baseline from E1: `N = 50`, `lambda = 1x`):**
  - Population size (`lambda = 1x` fixed, `T_max = 400`): `N = 30` and `N = 100`.
  - Penalty scale (`N = 50`, `T_max = 400` fixed): `0.1x` (`1e4 / 1e6`) and `10x` (`1e6 / 1e8`).
- **Algorithms:** `SGCFLA` (5–10 runs per setting, `base_seed = 500`).