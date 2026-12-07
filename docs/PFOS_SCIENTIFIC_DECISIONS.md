# PFOS PBPK Model — Scientific Decisions & Verification Record

- **Compound:** Linear PFOS, acid form (`CAS 1763-23-1`, `MW = 500.13 g/mol`)
- **Branch / Status:** `exp/rr-3comp-alignment` (Model 3B frozen; decoupled from `pfoa/`; `functions/` untouched)
- **Date:** 2026-12-07

---

## Decision 1: Fixed Bottom-Up Human Parameterization
All physicochemical, blood partitioning, permeability, and active transport parameters are fixed from primary human literature (full register in `docs/PFOS_PARAMETER_PROVENANCE.md`):
- **`fu = 0.0045` (fixed):** Human unbound plasma fraction (Smeltz et al. 2023 via Abraham et al. 2024, Table 4). Fixed to avoid `fu`/`K_*` decoupling during calibration and prevent overparameterization on a single-subject plasma curve.
- **`BP = 0.67` (`Krbc = 0.2667`):** Human blood-to-plasma ratio from Jin et al. (2016; serum:whole blood `1.5 ± 0.42`, `n = 60` adults). Resolves the unphysical negative `Krbc` (`-0.038`) produced when `BP = 0.533` is paired with `HCT = 0.45`.
- **`pKa = -3.27`, `logP = 3.6`:** Strong acid; R&R Eq. 14 is mathematically insensitive to `logP` at physiological pH (`7.4`), so `logP = 3.6` is retained as a documented placeholder.
- **`PS_*` & 8 Human Transporters:** Permeability-surface products from Niederalt et al. (2018) / PK-Sim (`MW = 500.13`). Active liver/kidney transporters fixed to verified human *in vitro* kinetics: hOATP1B1/1B3/2B1 (Zhao et al. 2017), hNTCP (Zhao et al. 2015), hOAT1 (Niu et al. 2026), hOAT4 (Louisse et al. 2023), and hOAT3/hURAT1 set to `Vmax = 0` (Louisse et al. 2023, 2024).

---

## Decision 2: 3-Compartment Rodgers & Rowland Structural Alignment (Option B)
- **Issue Identified:** `functions/PartitionCoefficients.R` (Rodgers & Rowland 2006, Eq. 14, strong acid) returns whole-tissue-to-total-plasma `Kp`. For PFOS (`pKa = -3.27`, `fu = 0.0045`), **98.3%–99.9%** of `Kp` is extracellular water (`f_ew`) and interstitial albumin binding (`AR`), and only **0.1%–1.7%** is intracellular. Applying whole-tissue `Kp` to `m_cell_*` while simultaneously modeling a lumped vascular + interstitial space (`V_int_*`) at `C_int = C_pls` double-counted extracellular albumin binding, inflating equilibrium `Vd` to **18.34 L (223.6 mL/kg)** and capping Abraham 2024 plasma at `0.206 ug/L` (below observed `0.429 ug/L` peak and `0.246 ug/L` at Day 450).
- **Resolution (`pfos/model/partition_coefficients_pfos.R`):** Split R&R Eq. 14 cleanly along its own mathematical boundary without altering any ODE equations or modifying `functions/`:
  - **`K_cell_*` (applied to `m_cell_*`):** Intracellular-only R&R term (`fu * [X*f_iw/Y + lipid_term]`).
  - **`K_int_*` (applied to `f_int` inside `V_int_*`):** Extracellular R&R partition (`fu * [f_ew + binding_term] / f_ew`), scaling only the pure interstitial fraction `f_int` while keeping vascular plasma `f_vas * (1 - HCT)` unscaled.
- **Verification:** Theoretical `Vd` drops to **9.15 L (111.6 mL/kg)** for Abraham (67 y, 82 kg) and **8.44 L (112.5 mL/kg)** for a representative adult (40 y, 75 kg)—landing cleanly between Andersson et al. (2025) (`93 mL/kg`) and Abraham et al. (2024) (`152 mL/kg`). Mass balance error `< 1e-11`; deSolve vs. MCSimMod parity `< 1e-7`.

---

## Decision 3: Identifiable 3-Parameter Calibration Subset (Model 3B) & Route Constraint
- **Calibration Data:** Abraham et al. (2024), single oral bolus `3.78 ug` `13C4-PFOS` (67-year-old male, 82 kg, `HCT = 0.467`), 89 positive plasma observations (0.5 h–450 d; `ADME_1 = 0` at 0.25 h excluded from log-likelihood). Urine and faeces were `< LOD` in Abraham (2024).
- **Identifiability Finding:** Local NSC and SVD analysis of all 11 PFOA kinetic parameters on Abraham plasma yielded Jacobian condition number **`5.83e5`** with severe collinearity (`k_URN` vs. `SF2`: `|cos θ| = 0.9993`; `k_absorption` vs. `k_sto`: `|cos θ| = 0.9905`), and plasma-only data cannot separate urinary vs. faecal clearance.
- **Reduced Model 3B:** Fit **3 identifiable kinetic parameters** + `sigma_plasma`, fixing the other 8 at base values:
  - `k_absorption` (oral absorption; `k_sto = 2.0`, `k_unabsorption` fixed)
  - `k_URN` (renal clearance; `SF2`, `K_diff_kid`, `K_Efflux_kid` fixed)
  - `k_bile` (biliary/faecal clearance; upper bound widened to `1e5` to eliminate bound hits; `k_Feces`, `k_Efflux_bile`, `SF1` fixed)
- **Route-Split Constraint:** Added `log(m_Feces / m_URN) ~ Normal(log(4.1), 0.25^2)` from Andersson et al. (2025) (~80% faecal / 20% urinary) so biliary vs. renal clearance is identifiable.
- **Verification:** Reduced `90 × 3` Jacobian condition number dropped from `5.83e5` to **`3.082`** with zero bound hits.

---

## Decision 4: Bayesian MCMC Calibration (`BayesianTools` `DEzs`)
- **Run (`pfos/calibration/run_calibration_abraham.R`):** 50,000 iterations × 3 chains; converged (`Rhat ≈ 1.001`).
- **Posterior Medians (`pfos/calibration/mcmc_abraham/mcmc_abraham_summary.csv`):**
  - `log10_k_absorption = 1.4080` (`25.59`)
  - `log10_k_URN = -3.7180` (`1.914e-4`)
  - `log10_k_bile = 2.8082` (`643.0`)
  - `sigma_plasma = 0.2014`

---

## Decision 5: Forward External Evaluation (Zero Re-Fitting, 200 Joint Posterior Draws)
Evaluated frozen Model 3B (`pfos/evaluation/run_external_evaluation.R`) for a representative adult (`Age = 40`, `BW = 75 kg`, `HCT = 0.45`) with 200 joint posterior draws for 95% CrIs:
- **Xu et al. (2020) — Arvidsjaur (5-month post-cessation):**
  - 5-round serum medians (`11, 10, 11, 9.8, 10 ng/mL`): **GMFE = 1.038**, `5/5` predictions inside observed IQRs and 95% CrIs.
  - Urine/serum ratio: observed `9.2e-4` inside 95% CrI (`1.45e-3 [8.65e-4, 2.30e-3]`).
  - Intrinsic half-life: predicted **`1.68 y [1.27, 2.46]`** matches background-subtracted **`1.69 y`** (`FE = 0.994`).
- **Ronneby — Li et al. (2022) & Andersson et al. (2025) (4.4-year post-cessation):**
  - `Vd`: **`112.5 mL/kg`** vs. observed `93 mL/kg` (`FE = 1.21`).
  - 4.4-y serum (anchored to `150 ng/mL` at 0.5 y): observed `63 ng/mL` inside 95% CrI (`31.1 [13.1, 75.7] ng/mL`).
  - Route split: faecal fraction **`77.5% [67.2%, 84.6%]`** vs. `80%`; faecal/urinary ratio **`3.44 [2.05, 5.47]`** vs. `4.1`.
- **Known Inter-Cohort Limitation:** The Abraham `n = 1` posterior clears PFOS ~1.6–2.5× faster than the Ronneby population mean (`t1/2 = 1.71 y [1.28, 2.57]` vs. `2.73 y`), which accounts for ~2.5–2.9× higher point clearances at `100 ng/mL` (`2.64` vs. `0.9 mL/d` renal; `9.07` vs. `3.6 mL/d` faecal). Note that Ronneby's raw `Data.xlsx` is not in the repository, so evaluation used published summary benchmarks (`pfos/data/pfos_evaluation_benchmarks.csv`).
