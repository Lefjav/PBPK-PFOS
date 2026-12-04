# PFOS PBPK Model — Parameter Provenance

**Compound:** Perfluorooctanesulfonic acid (PFOS), acid form (`C8HF17O3S`), CAS `1763-23-1`  
**Structural Baseline:** PFOA model from `pbpk-modelling@e1dc074` (committed verbatim at `a13c04f`)  
**Calibration Study:** Abraham et al. (2024), *Environ. Int.* 193:109047  
**External Evaluation Studies:** Xu et al. (2020) (Arvidsjaur, Sweden) and Ronneby, Sweden (Li et al. 2022; Fletcher et al. 2022)

---

## 1. Physicochemical & Blood Partitioning Parameters

| Parameter | PFOA Baseline | PFOS Value | Units | Status | Provenance & Notes |
|---|---|---|---|---|---|
| `CAS` | `335-67-1` | `1763-23-1` | — | **VERIFIED** | PFOS acid form (`C8HF17O3S`) |
| `MW` | `414.07` | `500.13` | g/mol | **VERIFIED** | PFOS acid form (`C8HF17O3S`, not potassium salt `538`) |
| `pKa_acid` | `3.8` | `-3.27` | — | **VERIFIED** | Strong acid; >99.99% ionized at physiological pH 7.0–7.4 |
| `ion_type` | `3` | `3` | — | **VERIFIED** | Strong acid (`IonizationType$ACID`) in `functions/PartitionCoefficients.R` |
| `fu` | `0.001` | `0.0045` | unitless | **VERIFIED** | Human `fup` (Smeltz et al. 2023 via Abraham et al. 2024, Table 4) |
| `BP` | `0.55025` | `0.67` | unitless | **VERIFIED** | **Jin et al. (2016)**, *Environ. Sci. Technol.* 50(14):7808–7815, DOI `10.1021/acs.est.6b01698`, Table 1 (mean serum:whole blood `1.5 ± 0.42`, `n = 60` healthy adults; yields positive `Krbc = +0.267` at `HEMATOCRIT_DEFAULT = 0.45`) |
| `logP_octanol` | `3.6` | `3.6` (placeholder) | log10 | **VERIFIED** | Sensitivity sweep over `logP_octanol` from `-1` to `5` (`pKa_acid = -3.27`, `ion_type = 3`, `fu = 0.0045`, `BP = 0.533`) yielded `ratio_5_to_neg1 = 1.00000` across all 17 `K_*` values; lipid term is suppressed by strong-acid ionization |
| `PS_raw` (19 organs) | `permeability_estimator(414.07)` | `permeability_estimator(500.13)` | L/(cm²·h) | **VERIFIED** | Computed via `functions/PS_Estimation.R` using `MW = 500.13` |
| `k_SA` | `950000` | `950000` | cm²/L | **INHERITED** | Capillary surface-area scaling constant from PFOA baseline |

---

## 2. Active Transporter Kinetics (Human)

**Unit convention in code:** `km_*` is stored as `c(mean, sd) * MW` (`µM * g/mol = µg/L`); `vmax_*` is stored in `pmol/min/mg protein` (`1 nmol/min/mg = 1000 pmol/min/mg`), then scaled to `µg/h` inside `parameter_specification()`.

### 2.1 Liver Sinusoidal Uptake Transporters

| Transporter | `Km` (µM) | `Vmax` (pmol/min/mg protein) | Status | Primary Source |
|---|---|---|---|---|
| `hOATP1B1` | `23 ± 6` | `800 ± 70` (`0.80 ± 0.07 nmol/min/mg`) | **VERIFIED** | **Zhao et al. (2017)**, *Toxicol. Sci.* 156(1):84–95, DOI `10.1093/toxsci/kfw236`, Table 3 |
| `hOATP1B3` | `32 ± 19` | `1020 ± 240` (`1.02 ± 0.24 nmol/min/mg`) | **VERIFIED** | **Zhao et al. (2017)**, *Toxicol. Sci.* 156(1):84–95, DOI `10.1093/toxsci/kfw236`, Table 3 |
| `hOATP2B1` | `48 ± 19` | `4730 ± 650` (`4.73 ± 0.65 nmol/min/mg`) | **VERIFIED** | **Zhao et al. (2017)**, *Toxicol. Sci.* 156(1):84–95, DOI `10.1093/toxsci/kfw236`, Table 3 |
| `hNTCP` | `130 ± 32.9` | `30700 ± 3200` (`30.7 ± 3.2 nmol/min/mg`) | **VERIFIED** | **Zhao et al. (2015)**, *Toxicol. Sci.* 146(2):363–373, DOI `10.1093/toxsci/kfv102`, Table 2 |

### 2.2 Kidney Basolateral Secretion Transporters

| Transporter | `Km` (µM) | `Vmax` (pmol/min/mg protein) | Status | Primary Source & Notes |
|---|---|---|---|---|
| `hOAT1` | `12.6` (`6301.64 µg/L` at `MW = 500.13`) | `674` (`Vmax/Km = 53.5 µL/min/mg`, `r² = 0.84`) | **VERIFIED** | **Niu et al. (2026)**, *Environ. Health* 4:2150–2157, DOI `10.1021/envhealth.6c00088`, Fig. 2f & p. 2154. Sensitivity check: `vmax_OAT1 = 0` per **Louisse et al. (2024)** (1 µM mixture screening < 2-fold cutoff). |
| `hOAT3` | `1 * MW` (placeholder to prevent `0/0` division) | `0` | **VERIFIED** | **Louisse et al. (2024)**, *Toxicology* 509:153961, DOI `10.1016/j.tox.2024.153961`, Table 1 & Fig. 2 (no substantial transport, < 2-fold over control). |

### 2.3 Kidney Apical Reabsorption Transporters

| Transporter | `Km` (µM) | `Vmax` (pmol/min/mg protein) | Status | Primary Source & Notes |
|---|---|---|---|---|
| `hOAT4` | `48 ± 24` | `2200 ± 400` (`2.2 ± 0.4 nmol/min/mg`) | **VERIFIED** | **Louisse et al. (2023)**, *Arch. Toxicol.* 97(3):685–696, DOI `10.1007/s00204-022-03428-6`, Table 1 & p. 689 |
| `hURAT1` | `1 * MW` (placeholder to prevent `0/0` division) | `0` | **VERIFIED** | **Louisse et al. (2023)**, *Arch. Toxicol.* 97(3):685–696, DOI `10.1007/s00204-022-03428-6`, p. 689 & Table 2 (no appreciable transport, < 2-fold over control) |
