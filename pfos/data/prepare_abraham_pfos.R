# prepare_abraham_pfos.R
# Phase 12: Extract 13C4-PFOS (MPFOS) plasma concentration-time data from
# Abraham et al. (2024) Supplemental Excel (1-s2.0-S0160412024006330-mmc2.xlsx)
# and write clean CSV to pfos/data/abraham_2024_pfos_plasma.csv.

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
})

xlsx_path <- path.expand("~/Downloads/1-s2.0-S0160412024006330-mmc2.xlsx")
if (!file.exists(xlsx_path)) {
  stop("Input Excel file not found at: ", xlsx_path)
}

raw <- readxl::read_xlsx(xlsx_path, sheet = "plasma")

# Row 1 contains units ("days", "µg/L"); trailing rows have NA sample IDs.
unit_row <- raw[1, ]
cat(sprintf("Source units — Time: '%s', MPFOS: '%s'\n",
            as.character(unit_row$Time), as.character(unit_row$MPFOS)))

df <- raw %>%
  filter(!is.na(sample)) %>%
  transmute(
    sample        = as.character(sample),
    time_d        = suppressWarnings(as.numeric(Time)),
    time_h        = time_d * 24,
    C_plasma_ug_L = suppressWarnings(as.numeric(MPFOS)),
    raw_MPFOS     = as.character(MPFOS)
  )

# Flag any <LOD, non-numeric, missing, or zero entries
flagged <- df %>%
  filter(is.na(time_d) | is.na(C_plasma_ug_L) | C_plasma_ug_L <= 0)

cat(sprintf("Total sample rows extracted: %d\n", nrow(df)))
if (nrow(flagged) > 0) {
  cat("Flagged rows (NA / <= 0 / <LOD):\n")
  print(flagged)
} else {
  cat("Flagged rows (NA / <= 0 / <LOD): none\n")
}

out_df <- df %>%
  select(sample, time_d, time_h, C_plasma_ug_L)

out_path <- file.path("pfos", "data", "abraham_2024_pfos_plasma.csv")
dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(out_df, out_path)
cat(sprintf("Wrote %d rows to %s\n", nrow(out_df), out_path))

# Summary statistics
pos_df <- out_df %>% filter(!is.na(C_plasma_ug_L) & C_plasma_ug_L > 0)
peak_row <- out_df[which.max(out_df$C_plasma_ug_L), ]
cat(sprintf("Time range: %.4f to %.1f days (%.2f to %.0f h)\n",
            min(out_df$time_d), max(out_df$time_d),
            min(out_df$time_h), max(out_df$time_h)))
cat(sprintf("Min C_plasma_ug_L (all): %.6f | (positive only): %.6f\n",
            min(out_df$C_plasma_ug_L, na.rm = TRUE),
            min(pos_df$C_plasma_ug_L)))
cat(sprintf("Peak C_plasma_ug_L: %.6f ug/L at %s (t = %.4f d = %.2f h)\n",
            peak_row$C_plasma_ug_L, peak_row$sample,
            peak_row$time_d, peak_row$time_h))
cat(sprintf("Day-450 C_plasma_ug_L: %.6f ug/L (%s)\n",
            out_df$C_plasma_ug_L[nrow(out_df)],
            out_df$sample[nrow(out_df)]))
