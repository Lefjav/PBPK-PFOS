# PFOS Data & Evaluation Benchmarks

## Contents

1. **`prepare_abraham_pfos.R`** / **`abraham_2024_pfos_plasma.csv`**
   - Extracts the $^{13}\text{C}_4$-PFOS (`MPFOS`) plasma concentration-time profile (`ADME_1`–`ADME_90`, 0.25 h to 450 d) from Abraham et al. (2024) Supplemental Excel (`1-s2.0-S0160412024006330-mmc2.xlsx`, `plasma` sheet; oral dose `3.78` µg in a 67-year-old, 82 kg male volunteer).

2. **`pfos_evaluation_benchmarks.csv`**
   - Published linear-PFOS (L-PFOS) external evaluation and calibration benchmarks compiled from:
     - **Xu et al. (2020)** — Arvidsjaur, Sweden (drinking water `62` ng/L; initial serum medians; urine/serum ratio; apparent & background-subtracted half-lives).
     - **Li et al. (2022)** — Ronneby, Sweden (`n = 114`; serum GM at `0.5` y and `4.4` y; urine/serum ratios at `21`, `27`, `53` months; mean half-life `2.73` y).
     - **Andersson et al. (2025)** — Ronneby, Sweden (`n = 147`; median serum `100` ng/mL; urinary vs. fecal elimination rates & clearances; fecal/urinary ratio `4.1` / `80%` fecal; median $V_d = 93$ mL/kg).
