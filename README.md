# Cardiovascular Disease Subtype and Burden as Determinants of CKD Risk

Analysis code for the UK Biobank study *"Cardiovascular Disease Subtype and Burden as Determinants of CKD Risk and Screening Intensity"* (European Journal of Preventive Cardiology, under revision). It produces all tables and figures of the revised manuscript and the response to reviewers.

## Files

| File | What it does |
| --- | --- |
| `CVD_CKD_revision_master.R` | Runs every analysis and writes all tables (HTML) and figures (PDF) |
| `00_make_dummy_data.R` | Makes synthetic data with the same columns as the analysis data, so the code can be run without UK Biobank access |
| `dummy_CVD_CKD_data.rds` | Synthetic main cohort (20,000 rows), made by `00_make_dummy_data.R` |
| `dummy_followup_sensitivity.rds` | Synthetic subset with follow-up eGFR and UACR, made by `00_make_dummy_data.R` |
| `dummy_combined_bp.rds` | Synthetic blood pressure and self-reported hypertension by ID (stands in for `Data_2`), made by `00_make_dummy_data.R` |

The dummy files contain no UK Biobank participant data, and results from them have no meaning. They only show that the code runs.

## Requirements

R (tested with R 4.3) with the packages `data.table`, `survival`, `ggplot2`, `patchwork` and `MASS`:

```r
install.packages(c("data.table", "survival", "ggplot2", "patchwork", "MASS"))
```

## Running the code on the dummy data

1. Download this repository and open R in its folder.
2. In `CVD_CKD_revision_master.R`, set these lines near the top:
   ```r
   data_file <- "dummy_CVD_CKD_data.rds"
   sens_file <- "dummy_followup_sensitivity.rds"
   bp_file   <- "dummy_combined_bp.rds"
   out_dir   <- "results_dummy"
   ```
3. Run `source("CVD_CKD_revision_master.R")`. Tables and figures are written to `results_dummy/`.

Messages that a model was skipped in the small follow-up subset are expected with the dummy data.

## Methods in brief

- Outcome: incident CKD defined using ICD codes
- Exposures: prevalent CVD burden (0, 1, 2, ≥3) and subtypes (heart failure, myocardial infarction, atrial fibrillation, stroke, peripheral artery disease); incident CVD as a time-varying exposure.
- Models: cause-specific Cox models stratified by assessment centre; Fine–Gray subdistribution models (`survival::finegray`) with death as a competing event; Aalen–Johansen cumulative incidence; restricted mean time lost to CKD; lag analyses at 3, 6 and 12 months; incident cataract as a negative control outcome; sensitivity analysis in participants with follow-up eGFR and UACR.

Outcome and exposure definitions, with their diagnosis and procedure code lists, are given in Supplementary Table 1 of the paper.

## Data availability

UK Biobank data are available to bona fide researchers on application (https://www.ukbiobank.ac.uk). This research was conducted under UK Biobank application 88543. No participant-level data are included in this repository.

## Licence

MIT; see `LICENSE`.
