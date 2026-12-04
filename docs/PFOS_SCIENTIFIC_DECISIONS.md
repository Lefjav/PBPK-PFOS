# PFOS PBPK Model — Scientific & Modeling Decisions Log

**Compound:** Perfluorooctanesulfonic acid (PFOS), acid form (`C8HF17O3S`), CAS `1763-23-1`  
**Structural Baseline:** PFOA PBPK model (`pbpk-modelling@e1dc074`)  
**Subject (Calibration):** Healthy male volunteer, Age `67` y, BW `82` kg, HCT `0.467` (Abraham et al. 2024)

---

## Decision 1 — Fix Unbound Fraction in Plasma (`fu = 0.0045`)
- **Choice:** Lock `fu = 0.0045` (unitless) in `pfos/calibration/assemble_base_params_pfos.R` rather than fitting `fu` as a free parameter.
- **Provenance:** Smeltz et al. (2023) human plasma $f_{u,p}$, cited in Abraham et al. (2024), *Environ. Int.* 193:109047, Table 4.
- **Rationale:** Fixing `fu` to its experimentally measured human value avoids parameter non-identifiability between `fu`, renal clearance (`k_URN`, `SF2`), and tissue partitioning (`K_*`) during plasma-only calibration.

---

## Decision 2 — Exact Rodgers & Rowland (2006) Alignment in the 3-Compartment ODEs (Option B)
- **Choice:** Align `pfos/model/1763-23-1_pfos_ps.R` with the exact Rodgers & Rowland (2006) Eq. 14 tissue partitioning inside the 3-compartment (`rbc` / `int` / `cell`) ODE structure:
  1. Scale only the pure interstitial fraction `f_int` in each tissue's `V_int_*` by R&R's tissue-specific interstitial-to-plasma albumin ratio ($\text{AR} / f_{ew}$), leaving vascular plasma $f_{\text{vas}} (1 - \text{HCT})$ unscaled:
     $$V_{\text{int},*} = V_{\text{tissue}} \cdot \left(f_{\text{vas},*} (1 - \text{HCT}) + \frac{\text{AR}_*}{f_{ew,*}} \cdot f_{\text{int},*}\right)$$
  2. Replace whole-tissue $K_p$ on `m_cell_*` with R&R's intracellular-only partition coefficient:
     $$K_{\text{cell},*} = f_{u,p} \cdot \left(\frac{X \cdot f_{iw,*}}{Y} + \frac{P \cdot f_{nl,*} + (0.3 P + 0.7) \cdot f_{np,*}}{Y}\right)$$
  3. Keep `Krbc = 0.2667` (Jin et al. 2016) and `fu = 0.0045` (Smeltz et al. 2023) unchanged.
- **Provenance:** Rodgers & Rowland (2006), *J. Pharm. Sci.* 95:1238–1257, Eq. 14 (`RAT_TISSUES` `f_iw`, `f_ew`, `f_nl`, `f_np`, `albumin_ratio` in `functions/PartitionCoefficients.R`).
- **Rationale:**
  - In `functions/PartitionCoefficients.R`, `Kp` is whole-tissue-to-total-plasma, of which **98.3%–99.9%** is the extracellular albumin-binding term $(1 - f_{u,p}) \cdot \text{AR}$. Assigning whole-tissue `Kp` to `m_cell_*` while also keeping unscaled `V_int_*` double-counts extracellular water and interstitial albumin, inflating theoretical $V_d$ to `18.34 L` (`223.6 mL/kg`).
  - Applying Option B eliminates this double-counting and brings theoretical equilibrium $V_d$ to `9.15 L` (`111.6 mL/kg`), matching Abraham et al. (2024) ($C_{\max} = 0.429\ \mu\text{g/L}$) and Andersson et al. (2025) (median $V_d = 93\ \text{mL/kg}$) while preserving exact mass balance and unmodified ODE equations.

---

## Decision 3 — Preserve Full Renal & Biliary/Faecal Structure; Staged Calibration & External Evaluation
- **Choice:** Retain the full mechanistic renal (glomerular filtration + OAT1/OAT3/OAT4/URAT1 + `K_diff_kid`, `K_Efflux_kid`, `k_URN`, `SF2`) and biliary/faecal (`SF1`, `k_bile`, `k_Efflux_bile`, `k_Feces`, `k_sto`, `k_absorption`, `k_unabsorption`) ODE structure.
- **Calibration & Evaluation Workflow:**
  1. Run deterministic global-to-local optimization (`NLOPT_GN_CRS2_LM` $\rightarrow$ `NLOPT_LN_SBPLX`) on Abraham et al. (2024) $^{13}\text{C}_4$-PFOS plasma data (`3.78` µg oral bolus, 89 positive observations over 0.5 h – 450 d) prior to Bayesian MCMC.
  2. Reserve Xu et al. (2020) (Arvidsjaur) and Ronneby cohorts (Li et al. 2022; Andersson et al. 2025) — compiled in `pfos/data/pfos_evaluation_benchmarks.csv` — for independent external evaluation of serum half-life, urine/serum ratios, and faecal-vs-urinary elimination fractions.
