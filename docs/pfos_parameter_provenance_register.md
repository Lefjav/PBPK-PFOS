# PFOS PBPK Model — Parameter Provenance Register

**Compound:** Perfluorooctanesulfonic acid (PFOS), acid form (`C8HF17O3S`), CAS `1763-23-1` `[web]`  
**Structural Baseline:** PFOA model from `pbpk-modelling@e1dc074` (committed verbatim at `a13c04f`) `[agent]`  
**Method Discipline:** `PFBS_SCIENTIFIC_FREEZE_20260923.md` `[freeze]`  
**Calibration Study:** Abraham et al. (2024), *Environ. Int.* 193:109047 `[researcher]` `[Abraham]`  
**External Evaluation Studies:** Xu et al. (2020) (Arvidsjaur, Sweden) and Ronneby, Sweden (Li et al. 2022; Fletcher et al. 2022) — two distinct cohorts `[researcher]` `[Abraham]`  

---

## Provenance Convention

| Tag | Meaning |
|---|---|
| `[Abraham]` | Verified from Abraham et al. (2024) |
| `[PDF]` | Verified directly from primary literature PDF provided in session |
| `[agent]` | Verified by read-only repository audit against `PBPK-PFOS` / `PBPK_PFBS` |
| `[researcher]` | Explicit instruction from the lab's researcher |
| `[freeze §n]` | Standing rule from `PFBS_SCIENTIFIC_FREEZE_20260923.md` |
| `[web]` | Verified against a cited public source |
| `[working]` | Unsourced working assumption — **must not be treated as settled fact** |

---

## 1. Physicochemical & Blood Partitioning Parameters (Fixed Inputs)

Maps directly to `assemble_base_params_pfoa.R:29–30, 152, 189–194` `[agent]`.

| Parameter | PFOA Baseline `[agent]` | PFOS Value | Units | Status | Provenance & Notes |
|---|---|---|---|---|---|
| `CAS` | `335-67-1` | `1763-23-1` | — | **VERIFIED** | Acid form (`C8HF17O3S`), matching repo convention `[web]` |
| `MW` | `414.07` | `500.13` | $\text{g/mol}$ | **VERIFIED** | Acid form (not potassium salt `538`) `[web]` |
| `pKa_acid` | `3.8` | `-3.27` | — | **VERIFIED** | Predicted strong acid; $>99.99\%$ ionised at physiological pH $7.0\text{--}7.4$ `[web]` |
| `ion_type` | `3` | `3` | — | **VERIFIED** | Strong acid (`IonizationType$ACID`) in `functions/PartitionCoefficients.R` `[agent]` |
| `fu` | `0.001` *(fitted $\rightarrow 0.001767$)* | `0.0045` | unitless | **VERIFIED (value) / OPEN (fix vs. fit)** | Human $f_{up}$ from Smeltz et al. (2023), reported in Abraham et al. (2024) Table 4 `[Abraham]`. Researcher instructed human-based `fu` `[researcher]`. |
| `BP` | `0.55025` | `0.67` *(candidate)* | unitless | **VERIFIED (2 sources)** | **Jin et al. (2016)** ($n=60$ general population): mean serum:whole blood $= 1.5 \pm 0.42 \Rightarrow BP \approx 0.67$ ($F_p = 0.85$) `[PDF]`. **Ehresman et al. (2007)** ($n=17\text{--}18$ workers): mean ratio $= 2.2\text{--}2.3 \Rightarrow BP \approx 0.43\text{--}0.45$ (washed RBCs $< 1.0\ \text{ng/mL}$) `[PDF]`. Using `BP = 0.67` yields $K_{\text{rbc}} = +0.267 > 0$ against `HEMATOCRIT_DEFAULT = 0.45` in `PartitionCoefficients.R`, avoiding the negative $K_{\text{rbc}} = -0.03778$ produced by `BP = 0.533` `[agent]`. |
| `logP_octanol` | `3.6` | `3.6` *(placeholder; insensitive)* | $\log_{10}$ | **CLOSED** | In-memory sweep over $\log P \in [-1, 5]$ in `PartitionCoefficients()` gave `ratio_5_to_neg1 = 1.00000` for all 17 `K_*` values `[agent]`. Strong-acid ionisation ($Y \approx 4.7 \times 10^{10}$) suppresses the lipid term completely. |
| `K_*` (17 tissues) | `PartitionCoefficients(...)` | `PartitionCoefficients(...)` | unitless | **VERIFIED (method)** | Computed via `functions/PartitionCoefficients.R` (`RAT_TISSUES`, `HEMATOCRIT_DEFAULT = 0.45`, Rodgers & Rowland 2005/2006) `[agent]` `[researcher]`. Reusing rat tissue-to-plasma albumin ratios with human `fu` and `BP` is standard PBPK practice `[web]`. |
| `PS_raw` (19 organs) | `permeability_estimator(414.07)` | `permeability_estimator(500.13)` | $\text{L/(cm}^2\cdot\text{h)}$ | **VERIFIED (method)** | `functions/PS_Estimation.R` takes `MW` only (two-pore endothelial model; no citation in file) `[agent]`. Aligns with researcher's Niederalt et al. (2018) PK-Sim instruction `[researcher]` `[working]`. |
| `k_SA` | `950000` | `950000` | $\text{cm}^2/\text{L}$ | **INHERITED** | Capillary surface-area scaling constant from PFOA baseline (no citation in code) `[agent]`. |

---

## 2. Active Transporter Kinetics (Fixed Inputs)

Maps directly to `assemble_base_params_pfoa.R:171–186` `[agent]`.  
**Unit convention in code:** `km_*` is stored as `c(mean, sd) * MW` ($\mu\text{M} \times \text{g/mol} = \mu\text{g/L}$); `vmax_*` is stored in **$\text{pmol/min/mg protein}$** (`1 nmol/min/mg = 1000 pmol/min/mg`), then scaled to $\mu\text{g/h}$ inside `parameter_specification()` (`335-67-1_pfoa_ps.R:155–165`) `[agent]`.

### 2.1 Liver Sinusoidal Uptake Transporters (Human) — **COMPLETE**

| Transporter | PFOA Repo (`Km` $\mu\text{M}$ / `Vmax` $\text{pmol/min/mg}$) `[agent]` | PFOS `Km` ($\mu\text{M}$) | PFOS `Vmax` (Published) | PFOS `Vmax` (Repo Units: $\text{pmol/min/mg}$) | Primary Source |
|---|---|---|---|---|---|
| `hOATP1B1` | `52.65 ± 23.28` / `2305 ± 295` | **`23 ± 6`** | `0.80 ± 0.07 nmol/min/mg` | **`800 ± 70`** | Zhao et al. (2017), *Toxicol. Sci.* 156(1):84–95, Table 3 `[PDF]` |
| `hOATP1B3` | `91.61 ± 47.7` / `2694 ± 470` | **`32 ± 19`** | `1.02 ± 0.24 nmol/min/mg` | **`1020 ± 240`** | Zhao et al. (2017), *Toxicol. Sci.* 156(1):84–95, Table 3 `[PDF]` |
| `hOATP2B1` | `148.68 ± 132.89` / `1493 ± 543` | **`48 ± 19`** | `4.73 ± 0.65 nmol/min/mg` | **`4730 ± 650`** | Zhao et al. (2017), *Toxicol. Sci.* 156(1):84–95, Table 3 `[PDF]` |
| `hNTCP` | `458.72 ± 362.09` / `2995 ± 1482` | **`130 ± 32.9`** | `30.7 ± 3.2 nmol/min/mg` | **`30700 ± 3200`** | Zhao et al. (2015), *Toxicol. Sci.* 146(2):363–373, Table 2 `[PDF]` |

### 2.2 Kidney Apical Reabsorption Transporters (Human) — **COMPLETE**

| Transporter | PFOA Repo (`Km` $\mu\text{M}$ / `Vmax` $\text{pmol/min/mg}$) `[agent]` | PFOS `Km` ($\mu\text{M}$) | PFOS `Vmax` (Published) | PFOS `Vmax` (Repo Units: $\text{pmol/min/mg}$) | Primary Source |
|---|---|---|---|---|---|
| `hOAT4` | `310.3 ± 30.1` / `37400 ± 12500` *(Yang et al. 2010)* `[PDF]` | **`48 ± 24`** | `2.2 ± 0.4 nmol/min/mg` | **`2200 ± 400`** | Louisse et al. (2023), *Arch. Toxicol.* 97:685–696, Table 1 `[PDF]` |
| `hURAT1` | `64.1 ± 30.5` / `323600 ± 89800` *(note: $1000\times$ unit anomaly vs. Yang 2010 `323.6 pmol/min/well`)* `[PDF]` | **`NA`** | No appreciable transport ($<2\times$ control at $1$ & $10\ \mu\text{M}$) | **`0`** | Louisse et al. (2023), *Arch. Toxicol.* 97:685–696, p. 689 & Table 2 `[PDF]` |

### 2.3 Kidney Basolateral Secretion Transporters (Human) — **PENDING**

| Transporter | PFOA Repo (`Km` $\mu\text{M}$ / `Vmax` $\text{pmol/min/mg}$) `[agent]` | PFOS `Km` / `Vmax` | Status | Source / Action |
|---|---|---|---|---|
| `hOAT1` | `48 ± 6.4` / `479.3 ± 19.9` *(Nakagawa et al. 2008)* `[web]` | *TBD* | **PENDING PDF** | Extract from *Environ. Health* (2026), DOI `10.1021/envhealth.6c00088` `[web]` |
| `hOAT3` | `49.1 ± 21.4` / `399.1 ± 54` *(Nakagawa et al. 2008)* `[web]` | *TBD* | **PENDING** | Verify human OAT3 PFOS kinetics (or confirm negligible / zero) |

---

## 3. Calibration Fitting Vector (`fit_par_names`)

In `pfoa/calibration/run_calibration.R:507, 599–604`, all 11 kinetic rate constants and scaling factors from `assemble_base_params_pfoa.R` are **overwritten and fitted** using uniform priors in log-space (`BayesianTools`) `[agent]`.

| Parameter | PFOA Default (`assemble_base_params_pfoa.R`) `[agent]` | PFOA Natural-Space Bounds (`run_calibration.R:600–601`) `[agent]` | PFOS Calibration Notes |
|---|---|---|---|
| `k_Efflux_bile` | `0.195` | `[1e-10, 1.95]` | Fitted |
| `k_unabsorption` | `6e-07` | `[1e-10, 6e-06]` | Fitted |
| `k_absorption` | `3` | `[1e-10, 30]` | Fitted |
| `k_URN` | `0.06` | `[1e-10, 0.006]` | Fitted *(note: PFOA default `0.06` is above upper bound `0.006`)* |
| `k_bile` | `0.0035` | `[1e-04, 70]` | Fitted — key pathway if PFOS elimination is faecal-dominant |
| `k_sto` | `2` | `[1e-10, 4]` | Fitted |
| `k_Feces` | `1.40` | `[1e-10, 14]` | Fitted — key pathway if PFOS elimination is faecal-dominant |
| `K_diff_kid` | `0.001` | `[1e-07, 0.0055]` | Fitted |
| `K_Efflux_kid` | `1.05` | `[1e-10, 0.5775]` | Fitted |
| `SF1` | `0.008` | `[1e-10, 0.1]` | Liver transporter IVIVE scaling factor — must be refitted for PFOS |
| `SF2` | `0.005` | `[1e-10, 0.1]` | Kidney transporter IVIVE scaling factor — must be refitted for PFOS |
| `fu` | `0.001` | `[7e-04, 0.02]` | **OPEN:** Fix at `0.0045` (eliminates `fu`/`K_*` decoupling bug in `run_calibration.R:555–557` `[agent]`) vs. fit with prior centred at `0.0045`. |
| `sigma_serum` | — | `[1e-05, 1]` | Fitted (plasma residual error for Abraham 2024) |
| `sigma_urine` | — | `[1e-05, 1]` | **DROP for Abraham 2024** — PFOS `< LOD` in urine `[Abraham]` |
| `sigma_fractions` | — | `[1e-05, 1]` | **DROP for Abraham 2024** — PFOS `< LOD` in urine & faeces `[Abraham]` |

---

## 4. Calibration Subject Physiology (Abraham et al. 2024)

Because Abraham et al. (2024) is a single-subject oral dosing study ($3.78\ \mu\text{g}$ absorbed dose, $0.00\%$ unabsorbed, 450-day follow-up), subject-specific physiology is available `[Abraham]`:

- **Demographics:** Male, age 67, $BW = 82\ \text{kg}$, height $1.84\ \text{m}$, BMI $24.2$
- **Blood & Renal:** $\text{HCT} = 46.7\%$, $\text{GFR} = 113.7\ \text{mL/min}$ ($6.822\ \text{L/h}$), albumin $38.3\ \text{g/L}$
- **Observed PK:** $C_{\max} = 0.429\ \mu\text{g/L}$ at $T_{\max} = 2.00\ \text{h}$; $C_0 = 0.303\ \mu\text{g/L}$; $t_{1/2} = 1211\ \text{days}$ ($3.3\ \text{y}$); $V_d = 152\ \text{mL/kg bw}$; $CL_{\text{tot}} = 0.0050\ \text{mL/min}$ `[Abraham]`

---

## 5. Open Scientific Decisions (Gating Before Calibration)

1. **Renal vs. Faecal Elimination Split (Highest Priority):** Abraham (2024) had PFOS `< LOD` in both urine and faeces `[Abraham]`. Fletcher et al. (2022) (Ronneby) reported a median faecal/urinary daily elimination ratio of `3.65` `[Abraham]`, and Zhao et al. (2015) notes biliary excretion $\sim 200\times$ urinary excretion with $\sim 97\%$ intestinal reabsorption `[PDF]`. Confirm with researcher whether to retain PFOA's full mechanistic renal + biliary/faecal structure or simplify renal clearance (requires explicit unfreeze `[freeze §5]`).
2. **`fu` Treatment:** Confirm with researcher whether to **fix** `fu = 0.0045` or keep it **fitted** in `fit_par_names` (and if fitted, whether `K_*` should be recomputed inside `loglik_single`).
3. **Kidney Basolateral Transporters (`hOAT1`, `hOAT3`):** Extract PFOS `hOAT1` kinetics from DOI `10.1021/envhealth.6c00088` and confirm `hOAT3`.
4. **Identifiability:** Fitting 11+ kinetic parameters to a single-subject plasma curve risks non-identifiability `[working]`; consider sensitivity analysis or fixing non-identifiable pathways before MCMC.