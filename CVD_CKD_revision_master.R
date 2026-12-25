###############################################################################
# Cardiovascular disease (CVD) subtype and burden and incident chronic kidney
# disease (CKD): UK Biobank analysis for the revised manuscript
#
# Reproduces the submitted Tables 1-3 and S1-S8 with corrected methods, and
# adds the analyses requested in peer review.
#
# Data   : Main analyses use `Data` (one row per participant, analytic cohort
#          free of CKD at baseline), which also holds incident cataract and the
#          primary-care record counts. Sensitivity analyses (Table S8) use
#          `Data_1` (participants with follow-up eGFR and UACR) and its
#          CKD_Combined3 outcome. If data frames called Data and Data_1 are
#          already loaded in the R session, the script uses them; otherwise it
#          reads data_file and sens_file. Blood pressure (SBP, DBP) and
#          self-reported hypertension for the Table 1 hypertension definition
#          are matched by ID from the combined UK Biobank data: session object
#          Data_2, else bp_file. To run without UK Biobank data, run 00_make_dummy_data.R
#          first and point data_file, sens_file and bp_file to the dummy files.
# Output : tables as HTML (one file per table, plus All_tables.html), figures
#          as PDF, figure_log.csv and session_info.txt, all in `out_dir`.
#          Figures use the macOS Quartz PDF device on a Mac (no XQuartz or
#          cairo needed), cairo_pdf elsewhere, and the standard pdf() device
#          if neither works; each device is tested before use.
# Packages: data.table, survival (>= 3.2), ggplot2 (>= 3.4), patchwork, MASS
#
# Methods in brief
#   Exposures  prevalent CVD burden (0, 1, 2, >=3); isolated prevalent subtype
#              (one CVD only vs no CVD); overlapping prevalent subtype (each
#              subtype vs not, adjusted for the other four); incident CVD as a
#              time-varying covariate switching 0 -> 1 at diagnosis, in people
#              without that subtype at baseline, adjusted for the other
#              prevalent subtypes.
#   Outcome    incident CKD by diagnostic codes (CKD, ckd_t). Death is a
#              competing event. Hard outcome: kidney failure (ESRD, ESRD_t).
#   Models     cause-specific Cox (death censored), stratified by assessment
#              centre; Fine-Gray subdistribution hazards (survival::finegray);
#              absolute risks that account for death: Aalen-Johansen
#              cumulative incidence and covariate-standardised cumulative
#              incidence from the Fine-Gray model; restricted mean time lost
#              to CKD by 10 years (pseudo-observations); Weibull accelerated
#              failure time models for prevalent exposures.
#   Covariates age, sex, ethnicity, BMI, SBP, Townsend index, smoking,
#              haemoglobin, log UACR, eGFR, log CRP, LDL and total
#              cholesterol, statin, antihypertensive drugs, diabetes,
#              antihyperglycaemic drugs; stratified by assessment centre.
#
# Output files (numbering follows the submitted manuscript; new ones last)
#   Table1   characteristics by prevalent CVD burden
#   Table2   burden and isolated prevalent subtypes
#   Table3A  overlapping prevalent subtypes
#   Table3B  incident subtypes (time-dependent) and CKD risk after the event
#   TableS1  participant numbers and checks
#   TableS2  incident subtypes, excluding all prevalent CVD
#   TableS3  restricted mean CKD-free time and time lost to CKD by 10 years
#   TableS4  incident subtypes within baseline CVD subgroups
#   TableS5  sex-stratified prevalent subtypes (with P for interaction)
#   TableS6  sex-stratified incident subtypes (with P for interaction)
#   TableS7  Fine-Gray subdistribution hazard ratios
#   TableS8  sensitivity analyses in participants with follow-up eGFR and UACR
#            (sens_file): codes or eGFR <60 or UACR >=30 mg/g (CKD_Combined3),
#            and codes alone in the same people
#   TableS9  kidney failure (ESRD)
#   TableS10 timing of CKD after incident CVD and lag analyses (3, 6, 12 mo)
#   TableS11 negative control outcome (incident cataract)
#   TableS12A primary-care records by CVD subtype (records before baseline for
#            prevalent CVD, after baseline for incident CVD); TableS12B hazard
#            ratios adjusted for primary-care records (GP-linked participants)
#   TableS13 medication check by prevalent subtype
#   TableS14 proportional-hazards tests
#   ResponseTable1 agreement of codes with repeat-visit eGFR/UACR and
#   ResponseTable2 discrimination beyond the CKD-PC predictors: for the
#            response letter only, run when run_agreement / run_discrimination
#            are set to TRUE
#   Figure2  cumulative incidence of CKD after each incident CVD event, with
#            1-, 3- and 5-year estimates
#   FigureS2 adjusted cumulative incidence of CKD by prevalent CVD burden
#            (covariate-standardised Fine-Gray, death competing), with 3-, 5-
#            and 10-year estimates, as in the submitted Supplementary Figure 2
#   FigureS3 the same by isolated prevalent subtype (submitted Figure S3)
#   Figure3  hazard ratios for incident CKD
#   FigureS6 hazard ratios for kidney failure
#   FigureS7 UpSet plot, prevalent CVD; FigureS8 UpSet plot, incident CVD
#   FigureS9 directed acyclic graph; FigureS10 Schoenfeld residuals
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

## ---- 0. SETTINGS: CHECK AND EDIT ------------------------------------------

# Data frames `Data`, `Data_1` and `Data_2` in the R session are used if
# present (use_session_data = TRUE); otherwise these files are read.
# Check the three file names below against the files in data_dir.
use_session_data <- TRUE
data_dir  <- "~/Downloads/UK Biobank Data"
data_file <- file.path(data_dir, "Data_CVD_CKD_Processed.addCombinedCKD_ESRD.12.21.2026.rds")   # main (Data)
# Sensitivity analyses (Table S8): participants with follow-up eGFR and UACR
sens_file <- file.path(data_dir, "Data_CVD_CKD_FollowUp_Sensitivity.12.19.2026.rds")            # Data_1
out_dir   <- "~/Desktop/CVD_CKD_revision_results"

# Time columns: "auto" reads a duration as days when its 95th percentile is
# above 50, otherwise as years; date columns become years since baseline.
time_unit <- "auto"

# CVD subtypes: dataset columns for prevalent (baseline) and incident events
cvd <- data.frame(
  code       = c("HF", "MI", "AF", "Stroke", "PAD"),
  label      = c("Heart failure", "Myocardial infarction", "Atrial fibrillation",
                 "Stroke", "Peripheral artery disease"),
  baseline   = c("Baseline_HF", "Baseline_MI", "Baseline_Atrial_Fibrill",
                 "Baseline_Stroke", "Baseline_PAD"),
  incident   = c("HF_ICD", "MI_UKB", "Atrial_Fibrill_ICD", "Stroke_UKB", "PAD_combine"),
  incident_t = c("HF_ICD_t", "MI_UKB_t", "Atrial_Fibrill_ICD_t", "Stroke_UKB_t", "PAD_combine_t"),
  stringsAsFactors = FALSE
)

# Other dataset columns (name used here = name in the dataset)
cols <- c(
  id = "ID", ckd = "CKD", ckd_t = "ckd_t",
  date_v0 = "Attending Date V0", date_v1 = "Attending Date V1",
  age = "Age_V0", sex = "Sex", ethnic = "Ethnic", bmi = "BMI V0",
  tdi = "Townsend deprivation index at recruitment", smoking = "Baseline_Smoking",  # current smoking: Yes/No
  centre = "Assessment_Centre_V0", ldl = "LDL_V0", tc = "TotalCholesterol_V0",
  statin = "Statin prescribed", antihtn = "Anti-hypertensive prescribed",
  diabetes = "Diabetes_Baseline_ICD", antidm = "Antihyperglycemic Drugs",
  hb = "Haemoglobin Concentration V0", hba1c = "Haemoglobin_pct", sbp = "SBP_V0",
  uacr = "UriACR_V0", egfr = "eGFR_2021", egfr_v1 = "eGFR_2021_v1", uacr_v1 = "UriACR_V1",
  crp = "C-reactive protein V0", death = "Death", death_t = "Death_t",
  esrd = "ESRD", esrd_t = "ESRD_t"
)

# Outcome for the sensitivity analyses (Table S8), read from sens_file:
# CKD_Combined3 = first of a CKD code, follow-up eGFR <60 or UACR >=30 mg/g.
# Add a row (e.g. code "cs2", CKD_Combined2 / CKD_Combined2_time) to report another.
composites_sens <- data.frame(
  code  = "cs3",
  event = "CKD_Combined3",
  time  = "CKD_Combined3_time",
  label = "Codes, or follow-up eGFR <60 or UACR \u226530 mg/g",
  stringsAsFactors = FALSE
)
# Columns in sens_file used to check that the outcome matches its definition
sens_checks <- list(cs3 = c("eGFR_2021_less60", "UACR_geq30"), cs2 = "eGFR_2021_less60")

# Optional columns of the main data (Tables S11 and S12); skipped if absent
opt_cols <- c(cataract   = "Incident_Cataract_combine",      # negative control: 1 / 0 / -1 (baseline, excluded)
              cataract_t = "Incident_Cataract_combine_t",
              pc_total   = "PrimaryCare_Total_Count",        # all GP records; NA = practice not linked
              pc_pre     = "PrimaryCare_BeforeBase_Count")   # GP records before baseline

uacr_threshold <- 30                         # mg/g, for the repeat-visit UACR

# Definitions for Table 1 and Response table 2 (not model covariates; the models
# adjust for diabetes, antihyperglycaemic drugs, SBP and antihypertensive drugs
# separately, as listed in covars):
#   Diabetes: self-reported diabetes (Diabetes_Baseline_ICD), HbA1c >=6.5%
#     (Haemoglobin_pct) or antihyperglycaemic drugs.
#   Hypertension: SBP >= htn_sbp or DBP >= htn_dbp mmHg, antihypertensive drugs,
#     or self-reported hypertension.
# Blood pressure (SBP and DBP) and self-reported hypertension for this
# definition come from the combined UK Biobank data (Data_2), matched by ID:
# the R session object named bp_session, else bp_file. The model covariate SBP
# stays the main data's SBP_V0; the run prints how well the two SBPs agree.
htn_sbp <- 140                 # 2024 ESC definition: office BP >=140/90 mmHg
htn_dbp <- 90
bp_cols <- c(sbp = "SBP_V0", dbp = "DBP_V0", htn_self = "Baseline_Hypertension_Diagnosed")
bp_session <- "Data_2"                                            # Data_2 <- Combined_DT_Processed_12.19.2026
bp_file    <- file.path(data_dir, "Combined_DT_Processed_12.19.2026.rds")
# Other hypertension columns whose values are printed, to confirm that
# bp_cols["htn_self"] is the self-reported one
htn_candidates <- c("Baseline_Hypertension_Diagnosed", "Baseline_Hypertension", "HBP", "Hypertension_Baseline_ICD")

# Model covariates (names used in this script) and stratification
covars <- c("age", "sex", "ethnic", "bmi", "sbp", "tdi", "smoking", "hb", "log_uacr",
            "egfr", "log_crp", "ldl", "tc", "statin", "antihtn", "diabetes", "antidm")
strata_var <- "centre"

cif_times   <- c(3, 5, 10)     # years from baseline
onset_times <- c(1, 3, 5)      # years from an incident CVD event
tau         <- 10              # horizon for restricted mean times
curve_tmax  <- 12.5            # years shown in the adjusted cumulative incidence figures (S2, S3)
lag_months  <- c(3, 6, 12)     # lag analyses after incident CVD
min_events  <- 5               # fewer exposed events than this: HR not estimated
n_draws     <- 200             # draws for CIs of standardised cumulative incidence
nri_boot    <- 200             # bootstrap samples for categorical NRI CIs
nri_cuts    <- list("5" = c(0.025, 0.05), "10" = c(0.05, 0.10))  # risk categories for categorical NRI
run_finegray       <- TRUE
# Not in the revised supplement (responses to comments 4.1 and 5.5); set TRUE
# to reproduce the code-vs-laboratory agreement and the CKD-PC discrimination
# checks quoted in the response letter.
run_agreement      <- FALSE
run_discrimination <- FALSE
set.seed(2026)

## ---- Helpers ----------------------------------------------------------------

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(out_dir, f)
tables_out <- list()
# Tables are written as HTML: one page per table, and All_tables.html at the end
html_escape <- function(x) {
  x <- enc2utf8(as.character(x))
  x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  # non-ASCII characters (\u2265, \u00b2, en dash) as numeric entities, so the
  # file reads correctly whatever the computer's locale
  vapply(x, function(s) {
    if (is.na(s)) return("")
    cp <- utf8ToInt(s)
    if (all(cp < 128)) s else paste0(ifelse(cp < 128, intToUtf8(cp, multiple = TRUE), paste0("&#", cp, ";")), collapse = "")
  }, character(1), USE.NAMES = FALSE)
}
table_html <- function(x, name) {
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  x[] <- lapply(x, function(v) ifelse(is.na(v), "", as.character(v)))
  head <- paste0("<tr>", paste0("<th>", html_escape(gsub("_", " ", names(x))), "</th>", collapse = ""), "</tr>")
  body <- vapply(seq_len(nrow(x)), function(i) {
    paste0("<tr>", paste0("<td>", html_escape(unlist(x[i, ])), "</td>", collapse = ""), "</tr>")
  }, character(1))
  paste0("<h2>", html_escape(gsub("_", " ", name)), "</h2>\n<table>\n<thead>", head,
         "</thead>\n<tbody>\n", paste(body, collapse = "\n"), "\n</tbody>\n</table>")
}
write_html <- function(body, title, file) {
  page <- paste0("<!DOCTYPE html>\n<html><head><meta charset=\"utf-8\"><title>", html_escape(title),
                 "</title><style>body{font-family:Arial,Helvetica,sans-serif;font-size:10pt;margin:24px}",
                 "table{border-collapse:collapse;margin-bottom:28px}",
                 "th,td{border:1px solid #bbb;padding:3px 8px;text-align:left;vertical-align:top}",
                 "th{background:#eee}h2{font-size:12pt}</style></head><body>\n", body, "\n</body></html>")
  con <- file(file, open = "w", encoding = "UTF-8"); writeLines(page, con); close(con)
}
save_table <- function(x, name) {
  tables_out[[name]] <<- x
  write_html(table_html(x, name), name, out(paste0(name, ".html")))
}
# Figures are written as PDF. The device is chosen by writing a small test
# file: on a Mac the Quartz PDF device (built into R for macOS; cairo and
# XQuartz are never used there), elsewhere cairo_pdf; if that fails, the
# standard pdf() device, which cannot print the \u2265 symbol, so figure text
# then uses ">=". A figure that fails is reported and skipped; the script
# carries on. The figure log at the end lists every figure with its size.
pdf_dev <- function(type) switch(type,
  cairo  = function(file, width, height, pointsize = 12)
    grDevices::cairo_pdf(file, width = width, height = height, pointsize = pointsize, bg = "white"),
  quartz = function(file, width, height, pointsize = 12)
    grDevices::quartz(type = "pdf", file = file, width = width, height = height, pointsize = pointsize, bg = "white"),
  pdf    = function(file, width, height, pointsize = 12)
    grDevices::pdf(file, width = width, height = height, pointsize = pointsize, useDingbats = FALSE))
test_device <- function(type) {
  f <- tempfile(fileext = ".pdf"); before <- dev.list(); ok <- TRUE
  withCallingHandlers(
    tryCatch({ pdf_dev(type)(f, 3, 3); plot.new(); text(0.5, 0.5, "\u2265 3") },
             error = function(e) ok <<- FALSE),
    warning = function(w) { ok <<- FALSE; invokeRestart("muffleWarning") })
  for (dv in setdiff(dev.list(), before)) try(grDevices::dev.off(dv), silent = TRUE)
  ok && file.exists(f) && isTRUE(file.info(f)$size > 0)
}
fig_device <- "pdf"
is_mac <- identical(Sys.info()[["sysname"]], "Darwin")
fig_candidates <- if (is_mac) { if (isTRUE(capabilities("aqua"))) "quartz" else character(0) } else "cairo"
for (cand in fig_candidates) {
  if (test_device(cand)) { fig_device <- cand; break }
}
message("Figure device: ", fig_device,
        if (fig_device == "pdf") " (standard pdf(); '>=' replaces the \u2265 symbol in figures)" else "")
fig_txt <- function(x) if (fig_device != "pdf") x else gsub("\u2265", ">=", x, fixed = TRUE)
fig_log <- list()
log_fig <- function(file, ok, why = "") {
  size <- if (file.exists(file)) file.info(file)$size else 0
  ok <- ok && size > 0
  fig_log[[length(fig_log) + 1]] <<- data.table(figure = basename(file), saved = ok,
                                                size_kb = round(size / 1024, 1), problem = why)
  if (ok) cat(sprintf("  saved %s (%.0f kB)\n", basename(file), size / 1024))
  else message("  FIGURE NOT SAVED: ", basename(file), if (nzchar(why)) paste0(" (", why, ")"))
}
# Draws `draw` (a ggplot/patchwork object, or a function that draws with base
# graphics) into a PDF of the given size in mm
save_fig <- function(draw, name, width, height, pointsize = 12) {
  f <- out(paste0(name, ".pdf")); before <- dev.list(); why <- ""
  ok <- tryCatch({
    pdf_dev(fig_device)(f, width = width / 25.4, height = height / 25.4, pointsize = pointsize)
    if (is.function(draw)) draw() else print(draw)
    TRUE
  }, error = function(e) { why <<- conditionMessage(e); FALSE })
  for (dv in setdiff(dev.list(), before)) try(grDevices::dev.off(dv), silent = TRUE)
  log_fig(f, ok, why)
  invisible(ok)
}
log_msg <- function(...) cat(format(Sys.time(), "%H:%M"), ..., "\n")

as_date_any <- function(x) {
  if (inherits(x, c("Date", "POSIXt"))) return(as.Date(x))
  x <- as.character(x); x[x %in% ""] <- NA
  d <- as.Date(x, format = "%Y-%m-%d")
  redo <- is.na(d) & !is.na(x)
  if (any(redo)) d[redo] <- as.Date(x[redo], format = "%d/%m/%Y")
  d
}
looks_like_date <- function(x) {
  inherits(x, c("Date", "POSIXt")) ||
    (is.character(x) && mean(grepl("^\\d{4}-\\d{2}-\\d{2}|^\\d{2}/\\d{2}/\\d{4}", na.omit(x))) > 0.5)
}
to_years <- function(x, name, base_date) {
  if (looks_like_date(x)) {
    y <- as.numeric(as_date_any(x) - base_date) / 365.25; how <- "dates -> years since baseline"
  } else {
    y <- as.numeric(if (is.factor(x)) as.character(x) else x)
    unit <- time_unit
    if (unit == "auto") unit <- if (isTRUE(quantile(y, 0.95, na.rm = TRUE) > 50)) "days" else "years"
    y <- switch(unit, days = y / 365.25, months = y / 12, years = y); how <- paste("read as", unit)
  }
  cat(sprintf("  %-22s %s: median %.2f, max %.2f years\n", name, how,
              median(y, na.rm = TRUE), max(y, na.rm = TRUE)))
  y
}
# Two-valued columns: 0/1, TRUE/FALSE, or two labels where one starts with
# "No"/"Not" or is "Other" (e.g. "No Baseline HF"/"Baseline HF", "Not Reported
# or Not Sure"/"Yes", "Other"/"Baseline DM"). The mapping used is printed.
to01 <- function(x, name) {
  if (is.logical(x)) return(as.integer(x))
  if (is.numeric(x)) {
    if (!all(x %in% c(0, 1, NA))) stop(name, ": numeric values other than 0/1")
    return(as.integer(x))
  }
  y <- trimws(as.character(x)); y[y == ""] <- NA
  vals <- sort(unique(na.omit(y)))
  if (all(vals %in% c("0", "1"))) return(as.integer(y))
  # "Other" is the 'no' value of Diabetes_Baseline_ICD ("Baseline DM" / "Other")
  neg <- grepl("^(no|not)\\b", vals, ignore.case = TRUE) | tolower(vals) %in% c("0", "false", "other")
  if (length(vals) > 2 || (length(vals) == 2 && sum(neg) != 1) || (length(vals) == 1 && !neg)) {
    stop(name, ": cannot tell which value means 'no': ", paste(vals, collapse = " / "))
  }
  if (length(vals) == 2) message(sprintf("  %-30s '%s' = 1, '%s' = 0", name, vals[!neg], vals[neg]))
  as.integer(!is.na(y) & y %in% vals[!neg]) * ifelse(is.na(y), NA_integer_, 1L)
}
# Incident CVD columns: "Developed X" = incident event; "Baseline X" and "No X" = not incident
incident01 <- function(x, name) {
  if (is.numeric(x) || is.logical(x)) return(to01(x, name))
  y <- trimws(as.character(x))
  if (any(grepl("^developed", y, ignore.case = TRUE))) return(as.integer(grepl("^developed", y, ignore.case = TRUE)))
  to01(x, name)
}
to_num <- function(x) as.numeric(if (is.factor(x)) as.character(x) else x)
to_factor <- function(x) {
  x <- as.character(x)
  x[trimws(x) %in% c("", "Prefer not to answer", "Do not know", "-1", "-3")] <- NA
  f <- factor(x)
  if (nlevels(f) > 1) f <- relevel(f, ref = names(which.max(table(f))))
  f
}

fmt_n  <- function(x) ifelse(is.na(x), "", formatC(x, format = "d", big.mark = ","))
fmt_ci <- function(est, lo, hi, digits = 2) {
  f <- paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)")
  ifelse(is.na(est), "", ifelse(is.na(lo) | is.na(hi), sprintf(paste0("%.", digits, "f"), est),
                                sprintf(f, est, lo, hi)))
}
fmt_p  <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_med <- function(x, digits = 1) {
  x <- x[!is.na(x)]
  if (!length(x)) return("")
  q <- quantile(x, c(0.5, 0.25, 0.75))
  sprintf(paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"), q[1], q[2], q[3])
}
fmt_pct <- function(k, n) ifelse(n == 0, "", sprintf("%s (%.1f%%)", fmt_n(k), 100 * k / n))

# Cox model; covariates without variation in `data` are dropped
fit_cox <- function(data, exposure, covs = covars, time = "time", event = "event",
                    start = NULL, strata = strata_var) {
  data <- droplevels(as.data.frame(data))
  covs <- covs[vapply(covs, function(v) length(unique(na.omit(data[[v]]))) > 1, logical(1))]
  if (!is.null(strata) && length(unique(data[[strata]])) < 2) strata <- NULL
  rhs <- c(exposure, covs, if (!is.null(strata)) sprintf("strata(%s)", strata))
  lhs <- if (is.null(start)) sprintf("Surv(%s, %s)", time, event) else
    sprintf("Surv(%s, %s, %s)", start, time, event)
  coxph(as.formula(paste(lhs, "~", paste(rhs, collapse = " + "))), data = data, ties = "efron")
}
# Hazard ratios for the named model terms
hr_terms <- function(m, terms) {
  s <- summary(m); ci <- s$conf.int; co <- s$coefficients
  data.table(term = terms, hr = ci[terms, "exp(coef)"], lo = ci[terms, "lower .95"],
             hi = ci[terms, "upper .95"], p = co[terms, ncol(co)], n = m$n, events = m$nevent)
}
safe <- function(expr, what) tryCatch(expr, error = function(e) {
  message("  skipped ", what, ": ", conditionMessage(e)); NULL })

# Events, person-years, rate per 1000 person-years (exact Poisson CI)
ir <- function(events, py, per = 1000) {
  ci <- if (py > 0) poisson.test(events, py)$conf.int * per else c(NA, NA)
  list(rate = per * events / py, lo = ci[1], hi = ci[2],
       txt = if (py > 0) sprintf("%.1f (%.1f, %.1f)", per * events / py, ci[1], ci[2]) else "")
}

# Aalen-Johansen cumulative incidence of CKD (death competing) by group
aj_cif <- function(data, group, times, time = "time", status = "status") {
  df <- as.data.frame(data)
  df$.st <- factor(df[[status]], levels = 0:2, labels = c("censored", "CKD", "death"))
  df$.g  <- factor(df[[group]])
  f <- survfit(as.formula(sprintf("Surv(%s, .st) ~ .g", time)), data = df)
  s <- summary(f, times = times, extend = TRUE)
  k <- which(f$states == "CKD")
  grp <- if (is.null(s$strata)) rep(levels(df$.g)[1], length(s$time)) else sub("^\\.g=", "", as.character(s$strata))
  data.table(group = grp, time = s$time,
             est = 100 * s$pstate[, k], lo = 100 * s$lower[, k], hi = 100 * s$upper[, k])
}

# Fine-Gray model with survival::finegray. Times are rounded up to whole
# months, which keeps the expanded data small; centre enters as a covariate.
fg_model <- function(data, exposure, covs = covars) {
  vars <- unique(c("time", "status", exposure, covs, strata_var))
  dd <- droplevels(as.data.frame(data)[, vars])
  covs <- covs[vapply(covs, function(v) length(unique(dd[[v]])) > 1, logical(1))]
  dd$time <- ceiling(dd$time * 12) / 12
  dd$status_f <- factor(dd$status, levels = 0:2, labels = c("censored", "CKD", "death"))
  dd$status <- NULL
  fg <- finegray(Surv(time, status_f) ~ ., data = dd, etype = "CKD")
  rhs <- c(exposure, covs, strata_var)
  m <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", paste(rhs, collapse = " + "))),
             data = fg, weights = fgwt, x = TRUE)
  list(model = m, fg = fg, data = dd, rhs = rhs)
}

# Breslow cumulative baseline (subdistribution) hazard for (start, stop] data
breslow_prep <- function(start, stop, status, w) {
  list(start = start, stop = stop, status = status, w = w,
       o_stop = order(stop), o_start = order(start),
       ev_t = sort(unique(stop[status == 1])),
       d = as.numeric(tapply(w[status == 1], stop[status == 1], sum)))
}
breslow_H <- function(bp, lp, times) {
  r <- bp$w * exp(lp)
  s_stop <- bp$stop[bp$o_stop];  cs_stop  <- rev(cumsum(rev(r[bp$o_stop])))
  s_start <- bp$start[bp$o_start]; cs_start <- rev(cumsum(rev(r[bp$o_start])))
  S1 <- c(cs_stop, 0)[findInterval(bp$ev_t, s_stop, left.open = TRUE) + 1]
  S2 <- c(cs_start, 0)[findInterval(bp$ev_t, s_start, left.open = TRUE) + 1]
  H <- cumsum(bp$d / (S1 - S2))
  c(0, H)[findInterval(times, bp$ev_t) + 1]
}

# Covariate-standardised cumulative incidence (death competing) from a
# Fine-Gray model: everyone set to each exposure level in turn, averaged.
# CIs from draws of the coefficients (multivariate normal), with the baseline
# hazard re-estimated for each draw.
fg_standardised <- function(fm, exposure, levels, times = cif_times, draws = n_draws) {
  m <- fm$model; beta <- coef(m); ok <- !is.na(beta); beta <- beta[ok]
  V <- vcov(m)[ok, ok]; Xfg <- m$x[, ok, drop = FALSE]
  X0 <- model.matrix(as.formula(paste("~", paste(fm$rhs, collapse = " + "))), data = fm$data)
  X0 <- X0[, names(beta), drop = FALSE]
  is_fac <- is.factor(fm$data[[exposure]])
  exp_cols <- if (is_fac) paste0(exposure, levels(fm$data[[exposure]])[-1]) else exposure
  exp_cols <- intersect(exp_cols, names(beta))
  other <- setdiff(names(beta), exp_cols)
  bp <- breslow_prep(fm$fg$fgstart, fm$fg$fgstop, fm$fg$fgstatus, fm$fg$fgwt)
  one <- function(b) {
    H <- breslow_H(bp, drop(Xfg %*% b), times)
    lp0 <- drop(X0[, other, drop = FALSE] %*% b[other])
    sapply(levels, function(L) {
      col <- if (is_fac) paste0(exposure, L) else exposure
      add <- if (col %in% exp_cols) b[col] * (if (is_fac) 1 else as.numeric(L)) else 0
      r <- exp(lp0 + add)
      vapply(H, function(h) mean(1 - exp(-h * r)), numeric(1))
    })
  }
  est <- one(beta)
  if (draws > 0) {
    sims <- replicate(draws, one(MASS::mvrnorm(1, beta, V)), simplify = "array")
    lo <- apply(sims, c(1, 2), quantile, 0.025); hi <- apply(sims, c(1, 2), quantile, 0.975)
  } else lo <- hi <- est * NA
  dim(est) <- dim(lo) <- dim(hi) <- c(length(times), length(levels))
  data.table(level = rep(as.character(levels), each = length(times)), time = rep(times, length(levels)),
             est = 100 * c(est), lo = 100 * c(lo), hi = 100 * c(hi))
}
fg_hr <- function(fm, terms) {
  s <- summary(fm$model); ci <- s$conf.int
  data.table(term = terms, shr = ci[terms, "exp(coef)"], lo = ci[terms, "lower .95"], hi = ci[terms, "upper .95"])
}

# Weibull accelerated failure time: time ratio (< 1 = CKD earlier)
aft_tr <- function(data, exposure, terms, covs = covars) {
  df <- droplevels(as.data.frame(data))
  covs <- covs[vapply(covs, function(v) length(unique(df[[v]])) > 1, logical(1))]
  f <- as.formula(paste("Surv(time, event) ~", paste(c(exposure, covs, strata_var), collapse = " + ")))
  m <- survreg(f, data = df, dist = "weibull")
  b <- coef(m)[terms]; se <- sqrt(diag(vcov(m)))[terms]
  data.table(term = terms, tr = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se))
}

# Linear model with robust (HC0) standard errors, for pseudo-observations
robust_lm <- function(y, data, rhs, terms) {
  df <- as.data.frame(data); df$.y <- y
  m <- lm(as.formula(paste(".y ~", paste(rhs, collapse = " + "))), data = df)
  X <- model.matrix(m); e <- residuals(m); B <- summary(m)$cov.unscaled
  V <- B %*% crossprod(X * e) %*% B
  b <- coef(m)[terms]; se <- sqrt(diag(V))[terms]
  data.table(term = terms, est = b, lo = b - 1.96 * se, hi = b + 1.96 * se,
             p = 2 * pnorm(-abs(b / se)))
}

# Counting-process data for an incident CVD subtype: exposure x switches to 1
# at the event. With lag > 0, follow-up from the event to event + lag is
# removed, so CKD diagnosed in that window is not counted.
build_td <- function(data, code, time = "time", event = "event", lag = 0) {
  c_ <- data[[paste0("inc_t_", code)]]; T_ <- data[[time]]; e_ <- data[[event]]
  has <- !is.na(c_) & c_ < T_
  i0 <- which(!has); i1 <- which(has)
  rows <- rbind(
    data.table(.row = i0, tstart = 0, tstop = T_[i0], ev = e_[i0], x = 0L),
    data.table(.row = i1, tstart = 0, tstop = c_[i1], ev = 0L, x = 0L),
    data.table(.row = i1, tstart = c_[i1] + lag, tstop = T_[i1], ev = e_[i1], x = 1L)
  )
  rows <- rows[tstop > tstart]
  cbind(rows, as.data.table(data)[rows$.row])
}
# Time-dependent Cox for incident subtype `code`; at-risk = no prevalent `code`
td_model <- function(data, code, time = "time", event = "event", lag = 0, covs = covars,
                     adjust_prev = TRUE) {
  sub <- data[get(paste0("prev_", code)) == 0]
  others <- if (adjust_prev) setdiff(paste0("prev_", cvd$code), paste0("prev_", code)) else NULL
  td <- build_td(sub, code, time, event, lag)
  m <- fit_cox(td, "x", c(covs, others), time = "tstop", event = "ev", start = "tstart")
  after <- td[x == 1]
  list(model = m, n_at_risk = nrow(sub), n_cvd = sum(!is.na(sub[[paste0("inc_t_", code)]]) &
         sub[[paste0("inc_t_", code)]] < sub[[time]]),
       events_after = sum(after$ev), py_after = sum(after$tstop - after$tstart),
       events_before = sum(td[x == 0, ev]), py_before = sum(td[x == 0, tstop - tstart]))
}

# Figure theme: 8 pt labels, 7 pt ticks and annotations
theme_pub <- function() {
  theme_classic(base_size = 8) +
    theme(axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 8),
          axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
          legend.title = element_blank(), legend.text = element_text(size = 7),
          legend.background = element_blank(), legend.key = element_blank(),
          strip.background = element_blank(), strip.text = element_text(size = 8, hjust = 0),
          plot.title = element_text(size = 8, hjust = 0))
}
legend_inside <- function(x, y) {
  if (packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.position = "inside", legend.position.inside = c(x, y), legend.justification = c(0, 1))
  } else theme(legend.position = c(x, y), legend.justification = c(0, 1))
}
# Forest plot: fp has label, hr, lo, hi, col1, col2 (header rows: hr = NA)
forest_plot <- function(fp, col_titles, xlab = "Hazard ratio (95% CI, log scale)") {
  fp <- copy(fp); fp[, y := rev(seq_len(.N))]
  fp[, `:=`(label = fig_txt(label), col1 = fig_txt(col1), col2 = fig_txt(col2))]
  top <- nrow(fp) + 1; lims <- c(0.4, top + 0.5)
  rng <- range(c(fp$lo, fp$hi), na.rm = TRUE)
  brks <- c(0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16)
  brks <- sort(unique(c(1, brks[brks >= rng[1] / 1.15 & brks <= rng[2] * 1.15])))
  pf <- ggplot(fp[!is.na(hr)], aes(x = hr, y = y)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "#6B6B6B", linewidth = 0.3) +
    geom_segment(aes(x = lo, xend = hi, yend = y), linewidth = 0.4) +
    geom_point(shape = 15, size = 1.6) +
    scale_x_log10(breaks = brks, labels = as.character(brks)) +
    scale_y_continuous(breaks = fp$y, labels = fp$label, limits = lims, expand = c(0, 0)) +
    labs(x = xlab, y = NULL) + theme_pub() +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_text(hjust = 0, size = 7))
  pt <- ggplot(fp, aes(y = y)) +
    geom_text(aes(x = 0, label = col1), hjust = 0, size = 7 / .pt) +
    geom_text(aes(x = 1, label = col2), hjust = 0, size = 7 / .pt) +
    annotate("text", x = c(0, 1), y = top, label = col_titles, hjust = 0, size = 7 / .pt, fontface = "bold") +
    scale_x_continuous(limits = c(0, 2), expand = c(0, 0)) +
    scale_y_continuous(limits = lims, expand = c(0, 0)) + theme_void()
  pf + pt + plot_layout(widths = c(1.5, 1))
}
stairs <- function(dt, by) {   # step-shaped ribbon data
  dt <- dt[order(get(by), time)]
  dt[, rbind(.SD, data.table(time = shift(time, -1), est = est, lo = lo, hi = hi)[-.N]), by = by][order(get(by), time)]
}

## ---- 1. Load and prepare ------------------------------------------------------

prev_cols  <- paste0("prev_", cvd$code)
burden_lab <- c("0" = "No prevalent CVD", "1" = "1 prevalent CVD", "2" = "2 prevalent CVDs",
                "3+" = "\u22653 prevalent CVDs")
lab_of <- setNames(cvd$label, cvd$code)

# Self-reported yes/no: 0/1 (negative UK Biobank codes such as -1 "do not know"
# and -3 "prefer not to answer" count as no), or labels. Missing or any answer
# other than yes counts as not reported. The mapping is printed.
self01 <- function(x, name) {
  if (is.logical(x)) x <- as.integer(x)
  if (is.numeric(x)) {
    bad <- setdiff(unique(na.omit(x)), c(-3, -1, 0, 1))
    if (length(bad)) stop(name, ": values other than 1 / 0 / -1 / -3: ", paste(bad, collapse = ", "))
    r <- as.integer(!is.na(x) & x == 1)
  } else {
    y <- trimws(as.character(x)); y[y == ""] <- NA
    r <- tryCatch(suppressMessages(to01(y, name)), error = function(e) NULL)
    if (is.null(r)) {
      vals <- sort(unique(na.omit(y))); yes <- grepl("^yes\\b", vals, ignore.case = TRUE)
      if (!any(yes)) stop(name, ": cannot tell which value means yes: ", paste(vals, collapse = " / "),
                          ". Recode it to 1 / 0 before running.")
      r <- as.integer(!is.na(y) & y %in% vals[yes])
    }
    r <- as.integer(r %in% 1L)
  }
  cat("\n", name, " (1 = counted as self-reported):\n", sep = ""); print(table(value = x, coded = r, useNA = "ifany"))
  r
}
# Blood pressure and self-reported hypertension from Data_2, matched by ID
# (see bp_cols); read once
bp_cache <- NULL
bp_lookup <- function(dat) {
  if (!is.null(bp_cache)) return(bp_cache)
  x <- if (isTRUE(use_session_data) && exists(bp_session, envir = globalenv(), inherits = FALSE))
    get(bp_session, envir = globalenv()) else NULL
  if (is.data.frame(x)) {
    where <- paste("session object", bp_session)
  } else if (file.exists(path.expand(bp_file))) {
    x <- readRDS(path.expand(bp_file)); where <- bp_file
  } else {
    stop("Blood pressure and self-reported hypertension (", paste(bp_cols, collapse = ", "),
         ") are read from the combined UK Biobank data, but neither the session object '", bp_session,
         "' nor bp_file (", bp_file, ") was found. Load it as ", bp_session, " or set bp_file.", call. = FALSE)
  }
  x <- as.data.table(x)
  miss <- setdiff(c(cols[["id"]], bp_cols), names(x))
  if (length(miss)) stop(where, ": columns not found: ", paste(miss, collapse = ", "), call. = FALSE)
  cand <- intersect(htn_candidates, names(x))
  if (length(cand)) {
    cat("\nHypertension columns in", where, "(check that", bp_cols[["htn_self"]], "is the self-reported one)\n")
    for (cn in cand) { cat(" ", cn, ":\n"); print(head(sort(table(x[[cn]], useNA = "ifany"), decreasing = TRUE), 8)) }
  }
  x <- x[, c(cols[["id"]], unname(bp_cols)), with = FALSE]
  setnames(x, c("id", names(bp_cols)))
  x[, id := as.character(id)]
  if (anyDuplicated(x$id)) stop(where, ": duplicated IDs", call. = FALSE)
  attr(x, "where") <- where
  bp_cache <<- x
  x
}

# Reads one file and returns the analysis data (complete cases) and its counts.
# `extra` = further outcomes (code, event, time) stored as ev_<code>, t_<code>.
prepare_data <- function(src, extra = NULL, label = "main") {
  if (is.data.frame(src)) {
    log_msg("Using the", label, "data frame already in the R session")
    dat <- as.data.table(src)
  } else {
    if (!file.exists(path.expand(src)))
      stop(label, " file not found: ", src, "\nLoad it in R (Data / Data_1) or correct the file name in the settings.", call. = FALSE)
    log_msg("Loading", label, "file:", src)
    dat <- as.data.table(readRDS(path.expand(src)))
  }
  need <- c(unname(cols), cvd$baseline, cvd$incident, cvd$incident_t)
  miss <- setdiff(need, names(dat))
  if (length(miss)) stop(label, " file, columns not found: ", paste(miss, collapse = ", "))

  d <- dat[, unname(cols), with = FALSE]
  setnames(d, unname(cols), names(cols))
  for (nm in names(opt_cols)) if (opt_cols[[nm]] %in% names(dat)) set(d, j = nm, value = dat[[opt_cols[[nm]]]])
  d[, date_v0 := as_date_any(date_v0)]
  d[, date_v1 := as_date_any(date_v1)]

  cat("\nTime columns\n")
  d[, time       := to_years(ckd_t, "ckd_t", date_v0)]
  d[, death_time := to_years(death_t, "Death_t", date_v0)]
  d[, t_esrd     := to_years(esrd_t, "ESRD_t", date_v0)]
  for (v in c("ckd", "death", "statin", "antihtn", "diabetes", "antidm")) set(d, j = v, value = to01(d[[v]], cols[[v]]))
  for (v in c("age", "bmi", "tdi", "ldl", "tc", "hb", "hba1c", "sbp", "uacr", "egfr", "egfr_v1", "uacr_v1", "crp")) {
    set(d, j = v, value = to_num(d[[v]]))
  }
  for (v in c("sex", "ethnic", "smoking", "centre")) set(d, j = v, value = to_factor(d[[v]]))
  d[, log_uacr := log(pmax(uacr, 0.1))]
  d[, log_crp  := log(pmax(crp, 0.01))]
  # ESRD: 1 = kidney failure during follow-up, 0 = none, -1 = kidney failure
  # before baseline. People with kidney failure before baseline (-1, or 1 with
  # a time <= 0) cannot develop incident CKD and are excluded from the whole
  # cohort below; ESRD 0/1 with a missing or non-positive time is left out of
  # the kidney-failure analyses only.
  d[, esrd := to_num(esrd)]
  bad_esrd <- setdiff(unique(na.omit(d$esrd)), c(-1, 0, 1))
  if (length(bad_esrd)) stop("ESRD: values other than -1/0/1: ", paste(bad_esrd, collapse = ", "))
  cat("\nESRD coding (-1 = before baseline, 0 = none, 1 = during follow-up)\n"); print(table(ESRD = d$esrd, useNA = "ifany"))
  d[, base_esrd := !is.na(esrd) & (esrd == -1 | (esrd == 1 & !is.na(t_esrd) & t_esrd <= 0))]
  d[, ev_esrd := fifelse(esrd %in% 0:1 & !base_esrd & !is.na(t_esrd) & t_esrd > 0, as.integer(esrd), NA_integer_)]
  cat("  ESRD before baseline (excluded from the cohort):", sum(d$base_esrd),
      "| ESRD 0/1 without a usable time (left out of Table S9 only):", sum(!d$base_esrd & is.na(d$ev_esrd)), "\n")

  for (i in seq_len(nrow(cvd))) {
    k <- cvd$code[i]
    set(d, j = paste0("prev_", k), value = to01(dat[[cvd$baseline[i]]], cvd$baseline[i]))
    ev <- incident01(dat[[cvd$incident[i]]], cvd$incident[i])
    tt <- to_years(dat[[cvd$incident_t[i]]], cvd$incident_t[i], d$date_v0)
    bad <- sum(ev == 1 & tt <= 0, na.rm = TRUE)
    if (bad) message("  ", cvd$incident[i], ": ", bad, " events at or before baseline ignored as incident events")
    set(d, j = paste0("inc_t_", k), value = ifelse(ev == 1 & tt > 0, tt, NA_real_))
    d[get(paste0("prev_", k)) == 1, (paste0("inc_t_", k)) := NA_real_]
  }
  d[, n_prev := rowSums(.SD), .SDcols = prev_cols]
  d[, burden := factor(pmin(n_prev, 3), levels = 0:3, labels = c("0", "1", "2", "3+"))]
  d[, iso := NA_character_]
  d[n_prev == 0, iso := "None"]
  for (k in cvd$code) d[n_prev == 1 & get(paste0("prev_", k)) == 1, iso := k]
  d[, iso := factor(iso, levels = c("None", cvd$code))]

  d[, event  := ckd]
  d[, status := fifelse(ckd == 1, 1L, fifelse(death == 1 & death_time <= time + 1 / 365.25, 2L, 0L))]

  # Diabetes and hypertension definitions for Table 1 and discrimination
  hba1c_pct <- isTRUE(median(d$hba1c, na.rm = TRUE) > 3 & median(d$hba1c, na.rm = TRUE) < 15)
  d[, dm_any := as.integer(diabetes %in% 1L | antidm %in% 1L | (hba1c_pct & !is.na(hba1c) & hba1c >= 6.5))]
  bp <- bp_lookup(dat)
  m <- match(as.character(d$id), bp$id)
  cat("\nBlood pressure and self-reported hypertension from", attr(bp, "where"), ": matched",
      sum(!is.na(m)), "of", nrow(d), "participants\n")
  if (sum(!is.na(m)) < 0.9 * nrow(d)) stop("Fewer than 90% of participants matched by ID to ", attr(bp, "where"), call. = FALSE)
  set(d, j = "sbp_bp", value = to_num(bp$sbp[m]))
  set(d, j = "dbp", value = to_num(bp$dbp[m]))
  both <- !is.na(d$sbp) & !is.na(d$sbp_bp)
  cat("  SBP in the main data vs", attr(bp, "where"), ": both present", sum(both), "| differ by >1 mmHg",
      sum(abs(d$sbp[both] - d$sbp_bp[both]) > 1), "| missing in", attr(bp, "where"), sum(is.na(d$sbp_bp)), "\n")
  set(d, j = "htn_self", value = self01(bp$htn_self[m], bp_cols[["htn_self"]]))
  cat("  diastolic BP missing:", sum(is.na(d$dbp)), "\n")
  d[, htn := as.integer((!is.na(sbp_bp) & sbp_bp >= htn_sbp) | (!is.na(dbp) & dbp >= htn_dbp) |
                          antihtn %in% 1L | htn_self %in% 1L)]
  cat("  hypertension:", sum(d$htn), "(", sprintf("%.1f%%", 100 * mean(d$htn)), ") | diabetes:", sum(d$dm_any),
      "(", sprintf("%.1f%%", 100 * mean(d$dm_any)), ")\n")
  d[, any_prev := as.integer(n_prev > 0)]

  for (i in seq_len(NROW(extra))) {
    if (!all(c(extra$event[i], extra$time[i]) %in% names(dat))) {
      message("  ", label, " file: no columns for ", extra$event[i], "; skipped"); next
    }
    set(d, j = paste0("ev_", extra$code[i]), value = to01(dat[[extra$event[i]]], extra$event[i]))
    set(d, j = paste0("t_", extra$code[i]), value = to_years(dat[[extra$time[i]]], extra$time[i], d$date_v0))
  }

  cat("\nChecks (", label, " file)\n", sep = "")
  cat("  Participants:", nrow(d), "| CKD events:", sum(d$event), "| deaths before CKD:",
      sum(d$status == 2), "| ESRD:", sum(d$ev_esrd, na.rm = TRUE), "\n")
  if ("Baseline_CVD_Type2" %in% names(dat)) {
    cat("  Prevalent burden from Baseline_* columns vs Baseline_CVD_Type2:\n")
    print(table(burden = d$burden, Type2 = dat$Baseline_CVD_Type2))
  }
  cat("  Incident events (at risk = no prevalent subtype):\n")
  print(sapply(cvd$code, function(k) sum(!is.na(d[[paste0("inc_t_", k)]]) & d[[paste0("inc_t_", k)]] < d$time)))

  model_vars <- unique(c(covars, strata_var))
  t_ok <- !is.na(d$time) & d$time > 0 & !is.na(d$event)
  e_ok <- t_ok & !d$base_esrd
  cc <- e_ok & complete.cases(d[, ..model_vars])
  counts <- data.table(item = c("Participants in file", "CKD time missing or not after baseline (excluded)",
                                "Kidney failure before baseline (excluded)",
                                "Missing model covariates (excluded)", "Analysed", "Incident CKD events",
                                "Deaths before CKD", "Kidney failure (ESRD) events"),
                       n = c(nrow(d), sum(!t_ok), sum(t_ok & !e_ok), sum(e_ok & !cc), sum(cc), sum(d$event[cc]),
                             sum(d$status[cc] == 2), sum(d$ev_esrd[cc], na.rm = TRUE)))
  list(d = d[cc], counts = counts)
}

session_df <- function(name) {
  if (isTRUE(use_session_data) && exists(name, envir = globalenv(), inherits = FALSE)) {
    x <- get(name, envir = globalenv())
    if (is.data.frame(x)) return(x)
  }
  NULL
}
main_src <- session_df("Data"); if (is.null(main_src)) main_src <- data_file
sens_src <- session_df("Data_1"); if (is.null(sens_src)) sens_src <- sens_file

main <- prepare_data(main_src, NULL, "main")
d <- main$d
d[, id := as.character(id)]

# Negative control outcome: incident cataract (1 = incident, 0 = none,
# -1 = cataract at baseline, excluded; a time <= 0 is also treated as baseline)
if (all(c("cataract", "cataract_t") %in% names(d))) {
  cx <- d$cataract
  if (is.numeric(cx) || all(na.omit(as.character(cx)) %in% c("-1", "0", "1"))) {
    cx <- to_num(cx)
    cat("\nIncident_Cataract_combine coding (-1 = baseline, 0 = none, 1 = incident)\n"); print(table(cx, useNA = "ifany"))
    d[, ev_nc1 := fifelse(cx %in% 0:1, as.integer(cx), NA_integer_)]
  } else {
    d[, ev_nc1 := incident01(cx, "Incident_Cataract_combine")]
  }
  d[, t_nc1 := to_years(cataract_t, "Incident_Cataract_combine_t", date_v0)]
  d[is.na(t_nc1) | t_nc1 <= 0, ev_nc1 := NA]
  d[, c("cataract", "cataract_t") := NULL]
  cat("  Incident cataract (no cataract at baseline):", sum(d$ev_nc1, na.rm = TRUE), "events in",
      sum(!is.na(d$ev_nc1)), "participants\n")
} else message("Cataract columns not found: Table S11 skipped")

# Primary-care records: total, before baseline, and after baseline (total - before)
if ("pc_total" %in% names(d)) {
  d[, pc_total := to_num(pc_total)]
  if ("pc_pre" %in% names(d)) d[, pc_pre := to_num(pc_pre)] else d[, pc_pre := NA_real_]
  n_fill <- d[!is.na(pc_total) & is.na(pc_pre), .N]
  if (n_fill) message("  ", n_fill, " GP-linked participants have no PrimaryCare_BeforeBase_Count: set to 0")
  d[!is.na(pc_total) & is.na(pc_pre), pc_pre := 0]
  d[is.na(pc_total), pc_pre := NA]
  d[, pc_post := pmax(pc_total - pc_pre, 0)]
  cat("  Linked primary-care data:", sum(!is.na(d$pc_total)), "participants; records before baseline, median",
      median(d$pc_pre, na.rm = TRUE), "; total, median", median(d$pc_total, na.rm = TRUE), "\n")
}
has_pc <- "pc_total" %in% names(d) && any(!is.na(d$pc_total))
# Sensitivity subset (Table S8): same preparation and exclusions as the main cohort
d_sens <- NULL
if (is.data.frame(sens_src) || (!is.na(sens_src) && file.exists(path.expand(sens_src)))) {
  sens <- prepare_data(sens_src, composites_sens, "sensitivity")
  d_sens <- sens$d
  miss_cs <- setdiff(paste0("ev_", composites_sens$code), names(d_sens))
  if (length(miss_cs)) stop("Sensitivity file: outcomes not found: ", paste(miss_cs, collapse = ", "))
  cat("  Sensitivity participants also in the main analysed cohort:", sum(as.character(d_sens$id) %in% d$id), "of", nrow(d_sens), "\n")
  raw_s <- if (is.data.frame(sens_src)) as.data.table(sens_src) else as.data.table(readRDS(path.expand(sens_src)))
  raw_s <- raw_s[match(as.character(d_sens$id), as.character(raw_s[[cols[["id"]]]]))]
  for (i in seq_len(nrow(composites_sens))) {
    k <- composites_sens$code[i]; ev <- d_sens[[paste0("ev_", k)]]
    cat("\n  ", composites_sens$event[i], ": ", composites_sens$label[i], "\n", sep = "")
    print(table(codes = d_sens$event, outcome = ev, useNA = "ifany"))
    chk <- sens_checks[[k]]
    if (!is.null(chk) && all(chk %in% names(raw_s))) {
      rule <- as.integer(d_sens$event == 1 | Reduce(`|`, lapply(chk, function(v) to_num(raw_s[[v]]) %in% 1)))
      cat("  matches codes or", paste(chk, collapse = " or "), "for", sum(rule == ev, na.rm = TRUE), "of", length(ev), "participants\n")
    }
  }
} else message("Sensitivity data (Data_1 / sens_file) not found: Table S8 skipped")
ts1 <- main$counts
if (!is.null(d_sens)) ts1 <- rbind(ts1, data.table(
  item = c("Sensitivity subset (follow-up eGFR and UACR): participants in file", "Sensitivity subset: analysed",
           "Sensitivity subset: code-based CKD events",
           paste0("Sensitivity subset: ", composites_sens$label, " (", composites_sens$event, "), events")),
  n = c(sens$counts[item == "Participants in file", n], nrow(d_sens), sum(d_sens$event),
        sapply(composites_sens$code, function(k) sum(d_sens[[paste0("ev_", k)]], na.rm = TRUE)))))
save_table(ts1, "TableS1_participants")

# HRs for any outcome: burden, prevalent subtypes (adjusted for the others) and
# incident subtypes (time-dependent); used for Tables S8 and S11
est_txt <- function(m, term, n_ev) {
  if (is.null(m) || n_ev < min_events || !term %in% names(coef(m)) || is.na(coef(m)[term])) {
    return(sprintf("not estimated (%d events)", n_ev))
  }
  h <- hr_terms(m, term); fmt_ci(h$hr, h$lo, h$hi)
}
outcome_hrs <- function(data, ev, tm, label) {
  dd <- data[!is.na(get(ev)) & !is.na(get(tm)) & get(tm) > 0]   # time <= 0 = prevalent
  rows <- list()
  add <- function(exposure, group, n, n_ev, txt) {
    rows[[length(rows) + 1]] <<- data.table(outcome = label, exposure = exposure, group = group,
                                            N = fmt_n(as.integer(n)), events = fmt_n(as.integer(n_ev)), hr = txt)
  }
  m <- safe(fit_cox(dd, "burden", time = tm, event = ev), paste(label, "burden"))
  for (L in c("1", "2", "3+")) {
    sub <- dd[burden == L]
    add("Prevalent burden (vs none)", burden_lab[L], nrow(sub), sum(sub[[ev]]), est_txt(m, paste0("burden", L), sum(sub[[ev]])))
  }
  for (k in cvd$code) {
    v <- paste0("prev_", k); ne <- sum(dd[get(v) == 1][[ev]])
    m <- if (ne >= min_events) safe(fit_cox(dd, v, c(covars, setdiff(prev_cols, v)), time = tm, event = ev), label) else NULL
    add("Prevalent subtype (adjusted for other subtypes)", lab_of[k], sum(dd[[v]] == 1), ne, est_txt(m, v, ne))
  }
  for (k in cvd$code) {
    tmod <- safe(td_model(dd, k, time = tm, event = ev), paste(label, k))
    if (is.null(tmod)) {
      add("Incident subtype (time-dependent)", lab_of[k], NA, NA, "not estimated (model did not fit)")
    } else {
      add("Incident subtype (time-dependent)", lab_of[k], tmod$n_cvd, tmod$events_after,
          est_txt(tmod$model, "x", tmod$events_after))
    }
  }
  rbindlist(rows)
}

## ---- 2. Table 1: characteristics, overall and by prevalent CVD burden -------

log_msg("Table 1")
grp <- lapply(levels(d$burden), function(b) d$burden == b)
names(grp) <- c("No baseline CVD", "1 CVD", "2 CVDs", "\u22653 CVDs")
grp <- c(list(Overall = rep(TRUE, nrow(d))), grp)       # whole cohort first
# Lipids: shown in mg/dL as submitted (converted if stored in mmol/L)
lipid_f <- if (isTRUE(median(d$ldl, na.rm = TRUE) < 20)) 38.67 else 1
hb_f    <- if (isTRUE(median(d$hb, na.rm = TRUE) > 50)) 0.1 else 1      # g/L -> g/dL
row_med <- function(label, x, digits) {
  data.table(characteristic = label, t(sapply(grp, function(g) fmt_med(x[g], digits))))
}
row_n <- function(label, x, L = 1) {
  data.table(characteristic = label, t(sapply(grp, function(g) {
    y <- x[g]; fmt_pct(sum(y == L, na.rm = TRUE), sum(!is.na(y))) })))
}
row_head <- function(label) data.table(characteristic = label, t(sapply(grp, function(g) "")))
t1 <- rbindlist(c(
  list(data.table(characteristic = "N", t(sapply(grp, function(g) fmt_n(sum(g)))))),
  list(row_med("Age, years", d$age, 0)),
  if ("Female" %in% levels(d$sex)) list(row_n("Female sex", d$sex, "Female")) else
    lapply(levels(d$sex), function(L) row_n(paste("Sex:", L), d$sex, L)),
  if ("White" %in% levels(d$ethnic)) list(row_n("White ethnicity", d$ethnic, "White")) else
    lapply(levels(d$ethnic), function(L) row_n(paste("Ethnicity:", L), d$ethnic, L)),
  list(row_med("BMI, kg/m\u00b2", d$bmi, 1),
       row_med("Townsend deprivation index", d$tdi, 2)),
  if ("Yes" %in% levels(d$smoking)) list(row_n("Current smoking", d$smoking, "Yes")) else
    lapply(levels(d$smoking), function(L) row_n(paste("Smoking:", L), d$smoking, L)),
  list(row_med("LDL cholesterol, mg/dL", d$ldl * lipid_f, 0),
       row_med("Total cholesterol, mg/dL", d$tc * lipid_f, 0),
       row_med("Haemoglobin, g/dL", d$hb * hb_f, 1),
       row_med("Systolic BP, mmHg", d$sbp, 0),
       row_med("UACR, mg/g", d$uacr, 1),
       row_med("eGFR, mL/min/1.73 m\u00b2", d$egfr, 0),
       row_med("CRP, mg/L", d$crp, 2),
       row_head("Medications"),
       row_n("    Statin", d$statin),
       row_n("    Antihypertensive medication", d$antihtn),
       row_n("    Antihyperglycaemic medication", d$antidm),
       row_n("Prevalent diabetes*", d$dm_any),
       row_n("Prevalent hypertension\u2020", d$htn),
       row_head("Prevalent CVD")),
  lapply(seq_len(nrow(cvd)), function(i) row_n(paste0("    ", cvd$label[i]), d[[prev_cols[i]]]))
), use.names = FALSE)
setnames(t1, c("characteristic", names(grp)))
hba1c_used <- isTRUE(median(d$hba1c, na.rm = TRUE) > 3 & median(d$hba1c, na.rm = TRUE) < 15)
notes <- c(paste0("* Self-reported diabetes (Diabetes_Baseline_ICD), ", if (hba1c_used) "HbA1c \u22656.5% (Haemoglobin_pct) " else "",
                  "or antihyperglycaemic medication."),
           sprintf("\u2020 Systolic BP \u2265%g mmHg or diastolic BP \u2265%g mmHg, antihypertensive medication, or self-reported hypertension (%s).",
                   htn_sbp, htn_dbp, bp_cols[["htn_self"]]),
           "Data are n (%) or median [IQR]; percentages are of participants with non-missing values.")
t1 <- rbind(t1, data.table(characteristic = notes, matrix("", length(notes), length(grp),
                                                          dimnames = list(NULL, names(grp)))), use.names = FALSE)
save_table(t1, "Table1_characteristics_by_burden")

## ---- 3. Table 2: burden and isolated prevalent subtypes ---------------------

log_msg("Table 2")
cif_cols <- function(dt_cif, lev) {
  r <- dt_cif[level == lev | group == lev]
  setNames(as.list(fmt_ci(r$est, r$lo, r$hi)), paste0("y", r$time))
}

exposure_block <- function(data, var, levels_show, labels_show, ref_label) {
  m   <- fit_cox(data, var)
  hr  <- hr_terms(m, paste0(var, levels_show))
  aj  <- aj_cif(data, var, cif_times)
  tr  <- safe(aft_tr(data, var, paste0(var, levels_show)), "time ratio")
  fgb <- if (run_finegray) safe({
    fm <- fg_model(data, var)
    levs <- levels(droplevels(as.data.frame(data))[[var]])
    grid <- seq(0, min(curve_tmax, floor(max(data$time) * 12) / 12), by = 1 / 12)
    list(hr = fg_hr(fm, paste0(var, levels_show)), std = fg_standardised(fm, var, levs),
         curve = fg_standardised(fm, var, levs, times = grid, draws = 0))
  }, "Fine-Gray") else NULL
  all_lev <- c(levels(data[[var]])[1], levels_show)
  rows <- lapply(seq_along(all_lev), function(j) {
    L <- all_lev[j]; sub <- data[get(var) == L]; r <- ir(sum(sub$event), sum(sub$time))
    a <- aj[group == L]
    s <- if (!is.null(fgb)) fgb$std[level == L] else NULL
    h <- if (j == 1) NULL else hr[term == paste0(var, L)]
    g <- if (j == 1 || is.null(fgb)) NULL else fgb$hr[term == paste0(var, L)]
    t <- if (j == 1 || is.null(tr)) NULL else tr[term == paste0(var, L)]
    data.table(group = c(ref_label, labels_show)[j], N = fmt_n(nrow(sub)), events = fmt_n(sum(sub$event)),
               rate_per_1000py = r$txt,
               hr_cause_specific = if (j == 1) "ref" else fmt_ci(h$hr, h$lo, h$hi),
               shr_fine_gray = if (j == 1) "ref" else if (is.null(g)) "" else fmt_ci(g$shr, g$lo, g$hi),
               cif_3y_aj = fmt_ci(a$est[1], a$lo[1], a$hi[1]), cif_5y_aj = fmt_ci(a$est[2], a$lo[2], a$hi[2]),
               cif_10y_aj = fmt_ci(a$est[3], a$lo[3], a$hi[3]),
               cif_3y_adj = if (is.null(s)) "" else fmt_ci(s$est[1], s$lo[1], s$hi[1]),
               cif_5y_adj = if (is.null(s)) "" else fmt_ci(s$est[2], s$lo[2], s$hi[2]),
               cif_10y_adj = if (is.null(s)) "" else fmt_ci(s$est[3], s$lo[3], s$hi[3]),
               time_ratio = if (j == 1) "ref" else if (is.null(t)) "" else fmt_ci(t$tr, t$lo, t$hi),
               hr = if (j == 1) NA_real_ else h$hr, lo = if (j == 1) NA_real_ else h$lo,
               hi = if (j == 1) NA_real_ else h$hi, n_events = sum(sub$event), n = nrow(sub))
  })
  list(table = rbindlist(rows), model = m, fg = fgb, levels = all_lev, labels = c(ref_label, labels_show))
}

b2 <- exposure_block(d, "burden", c("1", "2", "3+"), burden_lab[c("1", "2", "3+")], burden_lab["0"])
d_iso <- d[!is.na(iso)]
i2 <- exposure_block(d_iso, "iso", cvd$code, paste(cvd$label, "only"), "No prevalent CVD")
t2 <- rbind(data.table(section = "Burden of prevalent CVD", b2$table),
            data.table(section = "Isolated prevalent subtype (vs no CVD)", i2$table))
save_table(t2[, !c("hr", "lo", "hi", "n_events", "n")], "Table2_burden_and_isolated_subtypes")

## ---- 4. Table 3A: overlapping prevalent subtypes ----------------------------

log_msg("Table 3A")
t3a <- list(); fp_over <- list()
for (i in seq_len(nrow(cvd))) {
  k <- cvd$code[i]; v <- paste0("prev_", k); others <- setdiff(prev_cols, v)
  m <- fit_cox(d, v, c(covars, others)); h <- hr_terms(m, v)
  d[, .grp := factor(get(v), levels = 0:1)]
  aj <- aj_cif(d, ".grp", cif_times)
  tr <- safe(aft_tr(d, v, v, c(covars, others)), "time ratio")
  fgb <- if (run_finegray) safe({
    fm <- fg_model(d, v, c(covars, others))
    list(hr = fg_hr(fm, v), std = fg_standardised(fm, v, c(1, 0)))
  }, "Fine-Gray") else NULL
  for (L in c(1, 0)) {
    sub <- d[get(v) == L]; r <- ir(sum(sub$event), sum(sub$time)); a <- aj[group == L]
    s <- if (!is.null(fgb)) fgb$std[level == L] else NULL
    t3a[[length(t3a) + 1]] <- data.table(
      subtype = cvd$label[i], group = paste(if (L == 1) "Prevalent" else "No prevalent", k),
      N = fmt_n(nrow(sub)), events = fmt_n(sum(sub$event)), rate_per_1000py = r$txt,
      hr_cause_specific = if (L == 1) fmt_ci(h$hr, h$lo, h$hi) else "ref",
      shr_fine_gray = if (L == 0) "ref" else if (is.null(fgb)) "" else fmt_ci(fgb$hr$shr, fgb$hr$lo, fgb$hr$hi),
      cif_3y_aj = fmt_ci(a$est[1], a$lo[1], a$hi[1]), cif_5y_aj = fmt_ci(a$est[2], a$lo[2], a$hi[2]),
      cif_10y_aj = fmt_ci(a$est[3], a$lo[3], a$hi[3]),
      cif_3y_adj = if (is.null(s)) "" else fmt_ci(s$est[1], s$lo[1], s$hi[1]),
      cif_5y_adj = if (is.null(s)) "" else fmt_ci(s$est[2], s$lo[2], s$hi[2]),
      cif_10y_adj = if (is.null(s)) "" else fmt_ci(s$est[3], s$lo[3], s$hi[3]),
      time_ratio = if (L == 0) "ref" else if (is.null(tr)) "" else fmt_ci(tr$tr, tr$lo, tr$hi))
  }
  fp_over[[k]] <- data.table(code = k, hr = h$hr, lo = h$lo, hi = h$hi,
                             col1 = sprintf("%s / %s", fmt_n(sum(d[get(v) == 1, event])), fmt_n(sum(d[[v]] == 1))),
                             col2 = fmt_ci(h$hr, h$lo, h$hi))
}
d[, .grp := NULL]
t3a <- rbindlist(t3a)
save_table(t3a, "Table3A_overlapping_prevalent_subtypes")

## ---- 5. Table 3B: incident subtypes (time-dependent) -------------------------

log_msg("Table 3B")
# CKD risk measured from the date of each incident CVD event (clock reset),
# death competing. Unconditional, unlike the median time among people who had
# both events.
onset_data <- function(data, code) {
  c_ <- data[[paste0("inc_t_", code)]]
  keep <- data[[paste0("prev_", code)]] == 0 & !is.na(c_) & c_ <= data$time
  s <- data[keep]; c_ <- c_[keep]
  s[, `:=`(t_from = pmax(time - c_, 0.5 / 365.25), code = code)]
  s[]
}
t3b <- list(); fp_inc <- list(); onset_all <- list()
for (i in seq_len(nrow(cvd))) {
  k <- cvd$code[i]
  tm <- td_model(d, k); h <- hr_terms(tm$model, "x")
  on <- onset_data(d, k); onset_all[[k]] <- on
  a <- aj_cif(on[, .(t_from, status, g = 1)], "g", onset_times, time = "t_from")
  r_after <- ir(tm$events_after, tm$py_after); r_before <- ir(tm$events_before, tm$py_before)
  t3b[[k]] <- data.table(subtype = cvd$label[i], at_risk = fmt_n(tm$n_at_risk), incident_cvd = fmt_n(tm$n_cvd),
                         ckd_after_cvd = fmt_n(tm$events_after), rate_after_cvd = r_after$txt,
                         rate_without_cvd = r_before$txt, td_hr = fmt_ci(h$hr, h$lo, h$hi),
                         cif_1y_from_onset = fmt_ci(a$est[1], a$lo[1], a$hi[1]),
                         cif_3y_from_onset = fmt_ci(a$est[2], a$lo[2], a$hi[2]),
                         cif_5y_from_onset = fmt_ci(a$est[3], a$lo[3], a$hi[3]))
  fp_inc[[k]] <- data.table(code = k, hr = h$hr, lo = h$lo, hi = h$hi,
                            col1 = sprintf("%s / %s", fmt_n(tm$events_after), fmt_n(tm$n_cvd)),
                            col2 = fmt_ci(h$hr, h$lo, h$hi))
}
t3b <- rbindlist(t3b)
save_table(t3b, "Table3B_incident_subtypes_time_dependent")

## ---- 6. Figures 1-3 ------------------------------------------------------------

log_msg("Figures 1-3")
# Curves with a table of estimates underneath, in the style of the submitted
# Supplementary Figures 2 and 3
pal_burden  <- c("#7F7F7F", "#56B4E9", "#0072B2", "#D55E00")
pal_subtype <- c(None = "#7F7F7F", HF = "#D55E00", MI = "#0072B2", AF = "#56B4E9", Stroke = "#009E73", PAD = "#CC79A7")
curve_with_table <- function(cv, tab, labs, pal, xlab, ylab, xbreaks, tab_title, name, width = 160) {
  labs <- fig_txt(labs)
  cv[, grp := factor(fig_txt(as.character(grp)), levels = labs)]
  tab[, grp := factor(fig_txt(as.character(grp)), levels = labs)]
  p <- ggplot(cv, aes(time, est, colour = grp)) + geom_step(linewidth = 0.6) +
    scale_colour_manual(values = setNames(pal, labs), name = NULL) +
    scale_x_continuous(breaks = xbreaks, expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.05))) +
    labs(x = xlab, y = ylab) + theme_pub() +
    theme(legend.position = "top", panel.grid.major = element_line(colour = "grey92", linewidth = 0.3)) +
    guides(colour = guide_legend(nrow = if (length(labs) > 4) 2 else 1, byrow = TRUE,
                                 override.aes = list(linewidth = 1)))
  # Table drawn inside its own panel (row labels as text, not axis labels), so
  # that the curve panel keeps its y-axis title next to the axis
  n <- length(labs); cols <- levels(tab$col)
  tab[, `:=`(x = match(as.character(col), cols), y = n + 1 - as.integer(grp))]
  rows <- data.table(y = n:1, txt = labs)
  pt <- ggplot() +
    geom_text(data = tab, aes(x, y, label = txt), size = 7 / .pt) +
    geom_text(data = data.table(x = seq_along(cols), y = n + 1, txt = cols), aes(x, y, label = txt),
              size = 7 / .pt, fontface = "bold") +
    geom_text(data = rows, aes(x = 0.45, y = y, label = txt), size = 7 / .pt, fontface = "bold", hjust = 1) +
    scale_x_continuous(limits = c(-1.7, length(cols) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n + 1.5), expand = c(0, 0)) +
    labs(title = tab_title, x = NULL, y = NULL) + theme_void(base_size = 8) +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0))
  save_fig(p / pt + plot_layout(heights = c(4, 0.5 + 0.3 * n)), name, width = width, height = 112 + 6 * n)
}
adj_cif_figure <- function(blk, pal, name) {
  fgb <- blk$fg
  if (is.null(fgb) || is.null(fgb$curve)) {
    message("  ", name, ": Fine-Gray results not available, figure skipped"); return(invisible(NULL))
  }
  key <- setNames(blk$labels, blk$levels)
  cv <- fgb$curve[level %in% blk$levels, .(grp = key[level], time, est)]
  st <- fgb$std[level %in% blk$levels]
  tab <- st[, .(grp = key[level], col = factor(paste(time, "years"), levels = paste(cif_times, "years")),
                txt = fmt_ci(est, lo, hi))]
  curve_with_table(cv, tab, blk$labels, pal, "Follow-up time (years)", "Adjusted cumulative incidence of CKD",
                   seq(0, curve_tmax, by = 2.5), "Adjusted cumulative incidence, % (95% CI)", name)
}
# Figure S2: covariate-standardised cumulative incidence (Fine-Gray, death competing) by burden
adj_cif_figure(b2, pal_burden, "FigureS2_adjusted_cumulative_incidence_by_burden")
# Figure S3: the same by isolated prevalent subtype (one CVD only vs no CVD)
adj_cif_figure(i2, unname(pal_subtype[c("None", cvd$code)]), "FigureS3_adjusted_cumulative_incidence_by_subtype")

# Figure 2: cumulative incidence of CKD after each incident CVD event (Aalen-Johansen,
# death competing), measured from the date of the event, with 1-, 3- and 5-year estimates
yr_lab <- ifelse(onset_times == 1, "1 year", paste(onset_times, "years"))
fig2 <- lapply(cvd$code, function(k) {
  on <- onset_all[[k]]
  f <- survfit(Surv(t_from, factor(status, 0:2, c("censored", "CKD", "death"))) ~ 1, data = on)
  j <- which(f$states == "CKD")
  sm <- summary(f, times = onset_times, extend = TRUE)
  list(curve = data.table(grp = lab_of[k], time = c(0, f$time), est = 100 * c(0, f$pstate[, j])),
       tab = data.table(grp = lab_of[k], col = factor(yr_lab, levels = yr_lab),
                        txt = fmt_ci(100 * sm$pstate[, j], 100 * sm$lower[, j], 100 * sm$upper[, j])))
})
cif2 <- rbindlist(lapply(fig2, `[[`, "curve"))[time <= 5]
tab2 <- rbindlist(lapply(fig2, `[[`, "tab"))
curve_with_table(cif2, tab2, cvd$label, unname(pal_subtype[cvd$code]), "Years since incident CVD event",
                 "Cumulative incidence of CKD", 0:5, "Cumulative incidence from the event, % (95% CI)",
                 "Figure2_CKD_after_incident_CVD")

# Figure 3: hazard ratios for incident CKD
forest_rows <- function(tb2, over, inc) {
  hdr <- function(x) data.table(label = x, hr = NA_real_, lo = NA_real_, hi = NA_real_, col1 = "", col2 = "")
  bt <- tb2[section == "Burden of prevalent CVD" & !is.na(hr)]
  it <- tb2[section != "Burden of prevalent CVD" & !is.na(hr)]
  rbindlist(list(
    hdr("Prevalent CVD burden (vs none)"),
    bt[, .(label = paste0("    ", group), hr, lo, hi, col1 = sprintf("%s / %s", fmt_n(n_events), fmt_n(n)),
           col2 = fmt_ci(hr, lo, hi))],
    hdr("Isolated prevalent subtype (vs no CVD)"),
    it[, .(label = paste0("    ", sub(" only$", "", group)), hr, lo, hi,
           col1 = sprintf("%s / %s", fmt_n(n_events), fmt_n(n)), col2 = fmt_ci(hr, lo, hi))],
    hdr("Prevalent subtype (adjusted for other subtypes)"),
    rbindlist(over)[, .(label = paste0("    ", lab_of[code]), hr, lo, hi, col1, col2)],
    hdr("Incident subtype (time-dependent)"),
    rbindlist(inc)[, .(label = paste0("    ", lab_of[code]), hr, lo, hi, col1, col2)]
  ))
}
fp3 <- forest_rows(t2, fp_over, fp_inc)
save_fig(forest_plot(fp3, c("Events / N", "HR (95% CI)")), "Figure3_hazard_ratios_CKD", width = 183, height = 18 + 5.5 * nrow(fp3))

## ---- 7. Supplementary tables S2-S8 ----------------------------------------------

log_msg("Tables S2-S8")
# S2: incident subtypes excluding anyone with prevalent CVD
d0 <- d[n_prev == 0]
ts2 <- rbindlist(lapply(seq_len(nrow(cvd)), function(i) {
  k <- cvd$code[i]; tm <- td_model(d0, k, adjust_prev = FALSE); h <- hr_terms(tm$model, "x")
  data.table(subtype = cvd$label[i], at_risk = fmt_n(tm$n_at_risk), incident_cvd = fmt_n(tm$n_cvd),
             ckd_after_cvd = fmt_n(tm$events_after), rate_after_cvd = ir(tm$events_after, tm$py_after)$txt,
             td_hr = fmt_ci(h$hr, h$lo, h$hi))
}))
save_table(ts2, "TableS2_incident_excluding_prevalent_CVD")

# S3: restricted mean CKD-free time (death censored, as submitted) and
# restricted mean time lost to CKD with death as a competing event
log_msg("Table S3 (pseudo-observations)")
pv_rmst <- pseudo(survfit(Surv(time, event) ~ 1, data = d), times = tau, type = "sojourn")
d[, .st := factor(status, 0:2, c("censored", "CKD", "death"))]
f_cr <- survfit(Surv(time, .st) ~ 1, data = d)
pv_cr <- pseudo(f_cr, times = tau, type = "sojourn")
d[, `:=`(pv_rmst = as.numeric(pv_rmst), pv_rmtl = pv_cr[, which(f_cr$states == "CKD")])]
rmst_block <- function(data, var, levels_show, labels_show, ref_label) {
  rhs <- c(var, covars, strata_var)
  a <- robust_lm(data$pv_rmst, data, rhs, paste0(var, levels_show))
  b <- robust_lm(data$pv_rmtl, data, rhs, paste0(var, levels_show))
  all_lev <- c(levels(data[[var]])[1], levels_show)
  rbindlist(lapply(seq_along(all_lev), function(j) {
    sub <- data[get(var) == all_lev[j]]
    data.table(group = c(ref_label, labels_show)[j], N = fmt_n(nrow(sub)),
               rmst_10y = sprintf("%.2f", mean(sub$pv_rmst)),
               rmst_difference = if (j == 1) "ref" else fmt_ci(a$est[j - 1], a$lo[j - 1], a$hi[j - 1], 3),
               rmst_p = if (j == 1) "" else fmt_p(a$p[j - 1]),
               rmtl_ckd_10y = sprintf("%.3f", mean(sub$pv_rmtl)),
               rmtl_difference = if (j == 1) "ref" else fmt_ci(b$est[j - 1], b$lo[j - 1], b$hi[j - 1], 3),
               rmtl_p = if (j == 1) "" else fmt_p(b$p[j - 1]))
  }))
}
ts3 <- rbind(rmst_block(d, "burden", c("1", "2", "3+"), burden_lab[c("1", "2", "3+")], burden_lab["0"]),
             rmst_block(d[!is.na(iso)], "iso", cvd$code, paste(cvd$label, "only"), "No prevalent CVD")[-1])
save_table(ts3, "TableS3_restricted_mean_times")

# S4: incident subtypes within baseline CVD subgroups
ts4 <- list()
for (b in cvd$code) {
  sub <- d[get(paste0("prev_", b)) == 1]
  for (k in setdiff(cvd$code, b)) {
    r <- safe({
      tm <- td_model(sub, k); h <- hr_terms(tm$model, "x")
      data.table(baseline_subgroup = sprintf("%s (N = %s; CKD events = %s)", lab_of[b], fmt_n(nrow(sub)),
                                             fmt_n(sum(sub$event))),
                 incident_event = lab_of[k], td_hr = fmt_ci(h$hr, h$lo, h$hi),
                 ckd_after_event_of_total = sprintf("%d / %d", tm$events_after, sum(sub$event)),
                 rate_after_event = ir(tm$events_after, tm$py_after)$txt)
    }, paste("S4", b, k))
    if (!is.null(r)) ts4[[length(ts4) + 1]] <- r
  }
}
save_table(rbindlist(ts4), "TableS4_incident_within_baseline_subgroups")

# S5 and S6: sex-stratified, with likelihood-ratio P for interaction
sexes <- levels(d$sex)
lrt_p <- function(m0, m1) { a <- anova(m0, m1); a[nrow(a), ncol(a)] }
ts5 <- list(); ts6 <- list()
for (i in seq_len(nrow(cvd))) {
  k <- cvd$code[i]; v <- paste0("prev_", k); others <- setdiff(prev_cols, v)
  p_int <- lrt_p(fit_cox(d, v, c(covars, others)), fit_cox(d, c(v, paste0(v, ":sex")), c(covars, others)))
  for (s in sexes) {
    ds <- d[sex == s]; h <- hr_terms(fit_cox(ds, v, c(setdiff(covars, "sex"), others)), v)
    ts5[[length(ts5) + 1]] <- data.table(
      subtype = cvd$label[i], sex = s, N_with = fmt_n(sum(ds[[v]] == 1)),
      rate_with = ir(sum(ds[get(v) == 1, event]), sum(ds[get(v) == 1, time]))$txt,
      rate_without = ir(sum(ds[get(v) == 0, event]), sum(ds[get(v) == 0, time]))$txt,
      hr = fmt_ci(h$hr, h$lo, h$hi), p_interaction = fmt_p(p_int))
  }
  sub <- d[get(v) == 0]; td <- build_td(sub, k)
  td_p <- lrt_p(fit_cox(td, "x", c(covars, others), "tstop", "ev", "tstart"),
                fit_cox(td, c("x", "x:sex"), c(covars, others), "tstop", "ev", "tstart"))
  for (s in sexes) {
    tm <- td_model(d[sex == s], k, covs = setdiff(covars, "sex")); h <- hr_terms(tm$model, "x")
    ts6[[length(ts6) + 1]] <- data.table(
      subtype = cvd$label[i], sex = s, at_risk = fmt_n(tm$n_at_risk), incident_cvd = fmt_n(tm$n_cvd),
      ckd_after_cvd = fmt_n(tm$events_after), td_hr = fmt_ci(h$hr, h$lo, h$hi), p_interaction = fmt_p(td_p))
  }
}
save_table(rbindlist(ts5), "TableS5_sex_prevalent")
save_table(rbindlist(ts6), "TableS6_sex_incident")

# S7: Fine-Gray subdistribution hazard ratios (compiled from Tables 2 and 3A)
ts7 <- rbind(t2[, .(exposure = section, group, hr_cause_specific, shr_fine_gray)],
             t3a[grepl("^Prevalent", group), .(exposure = "Prevalent subtype (adjusted for other subtypes)",
                                               group = subtype, hr_cause_specific, shr_fine_gray)])
save_table(ts7, "TableS7_fine_gray")

# S8: participants with follow-up eGFR and UACR (sens_file): each laboratory-
# inclusive outcome and, for comparison in the same people, code-based CKD
log_msg("Table S8")
if (!is.null(d_sens)) {
  tag <- sprintf(" [participants with follow-up eGFR and UACR, n = %s]", fmt_n(nrow(d_sens)))
  ts8 <- lapply(seq_len(nrow(composites_sens)), function(i) {
    k <- composites_sens$code[i]
    outcome_hrs(d_sens, paste0("ev_", k), paste0("t_", k), paste0(composites_sens$label[i], tag))
  })
  ts8[[length(ts8) + 1]] <- outcome_hrs(d_sens, "event", "time", paste0("Codes only", tag))
  save_table(rbindlist(ts8), "TableS8_followup_eGFR_UACR_subset")
}

## ---- 8. Table S9 and Figure S6: kidney failure (hard outcome) --------------

log_msg("Table S9 (ESRD)")
de <- d[!is.na(ev_esrd)]
esrd_hr <- function(m, term, n_ev) {
  if (is.null(m) || n_ev < min_events) return(list(txt = sprintf("not estimated (%d events)", n_ev), h = NULL))
  h <- hr_terms(m, term); list(txt = fmt_ci(h$hr, h$lo, h$hi), h = h)
}
ts9 <- list(); fp9 <- list()
hdr9 <- function(x) data.table(label = x, hr = NA_real_, lo = NA_real_, hi = NA_real_, col1 = "", col2 = "")
add9 <- function(section, group, n, n_ev, py, res) {
  ts9[[length(ts9) + 1]] <<- data.table(section = section, group = group, N = fmt_n(n), events = fmt_n(n_ev),
                                        rate_per_10000py = ir(n_ev, py, per = 10000)$txt, hr = res$txt)
  if (!is.null(res$h)) fp9[[length(fp9) + 1]] <<- data.table(label = paste0("    ", group), hr = res$h$hr,
                                                             lo = res$h$lo, hi = res$h$hi,
                                                             col1 = sprintf("%s / %s", fmt_n(n_ev), fmt_n(n)),
                                                             col2 = res$txt)
}
fp9[[1]] <- hdr9("Prevalent CVD burden (vs none)")
m <- safe(fit_cox(de, "burden", time = "t_esrd", event = "ev_esrd"), "ESRD burden")
for (L in levels(d$burden)) {
  sub <- de[burden == L]; ne <- sum(sub$ev_esrd)
  add9("Burden", burden_lab[L], nrow(sub), ne, sum(sub$t_esrd),
       if (L == "0") list(txt = "ref", h = NULL) else esrd_hr(m, paste0("burden", L), ne))
}
fp9[[length(fp9) + 1]] <- hdr9("Prevalent subtype (adjusted for other subtypes)")
for (i in seq_len(nrow(cvd))) {
  k <- cvd$code[i]; v <- paste0("prev_", k); ne <- sum(de[get(v) == 1, ev_esrd])
  m <- if (ne >= min_events) safe(fit_cox(de, v, c(covars, setdiff(prev_cols, v)), time = "t_esrd", event = "ev_esrd"), "ESRD") else NULL
  add9("Prevalent subtype", cvd$label[i], sum(de[[v]] == 1), ne, sum(de[get(v) == 1, t_esrd]), esrd_hr(m, v, ne))
}
fp9[[length(fp9) + 1]] <- hdr9("Incident subtype (time-dependent)")
for (i in seq_len(nrow(cvd))) {
  k <- cvd$code[i]
  tm <- safe(td_model(de, k, time = "t_esrd", event = "ev_esrd"), "ESRD incident")
  if (is.null(tm)) next
  add9("Incident subtype", cvd$label[i], tm$n_cvd, tm$events_after, tm$py_after,
       esrd_hr(tm$model, "x", tm$events_after))
}
save_table(rbindlist(ts9), "TableS9_kidney_failure")
fp9 <- rbindlist(fp9)
save_fig(forest_plot(fp9, c("Events / N", "HR (95% CI)")), "FigureS6_hazard_ratios_kidney_failure", width = 183, height = 18 + 5.5 * nrow(fp9))

## ---- 9. Table S10: timing of CKD after incident CVD and lag analyses -------

log_msg("Table S10 (timing and lags)")
ts10 <- list()
for (i in seq_len(nrow(cvd))) {
  k <- cvd$code[i]
  c_ <- d[[paste0("inc_t_", k)]]; prev0 <- d[[paste0("prev_", k)]] == 0
  inc <- prev0 & !is.na(c_)
  dlt <- d$time - c_                       # CKD time minus CVD time
  ck <- inc & d$event == 1 & dlt >= -0.5 / 365.25
  win <- function(days) sum(ck & dlt <= days / 365.25)
  q <- quantile(dlt[ck], c(0.5, 0.25, 0.75))
  lag_hr <- sapply(c(0, lag_months), function(L) {
    tm <- safe(td_model(d, k, lag = L / 12), paste("lag", L))
    if (is.null(tm)) return("")
    h <- hr_terms(tm$model, "x"); fmt_ci(h$hr, h$lo, h$hi)
  })
  ts10[[k]] <- data.table(subtype = cvd$label[i], incident_cvd_incl_same_day = fmt_n(sum(inc & c_ <= d$time)),
                          ckd_after_cvd = fmt_n(sum(ck)),
                          ckd_same_day = fmt_n(win(0.5)), ckd_within_30d = fmt_n(win(30)),
                          ckd_within_3mo = fmt_n(win(91)), ckd_within_6mo = fmt_n(win(183)),
                          ckd_within_12mo = fmt_n(win(365)),
                          median_years_among_both = sprintf("%.1f [%.1f, %.1f]", q[1], q[2], q[3]),
                          td_hr_main = lag_hr[1],
                          td_hr_lag3mo = lag_hr[2], td_hr_lag6mo = lag_hr[3], td_hr_lag12mo = lag_hr[4])
}
save_table(rbindlist(ts10), "TableS10_timing_and_lag_analyses")

## ---- 10. Table S11: negative control outcome (incident cataract) -------------

if ("ev_nc1" %in% names(d)) {
  log_msg("Table S11 (negative control: cataract)")
  save_table(outcome_hrs(d, "ev_nc1", "t_nc1", "Incident cataract (negative control outcome)"),
             "TableS11_negative_control_cataract")
}

## ---- 11. Table S12: healthcare contact ---------------------------------------------

if (has_pc) {
  log_msg("Table S12 (healthcare contact)")
  # GP-linked participants only (a missing count means the practice was not
  # linked, not zero contact). Prevalent CVD: records before baseline.
  # Incident CVD: records after baseline, also adjusted for follow-up time.
  lk <- d[!is.na(pc_total)]
  lk[, `:=`(log_pre = log1p(pc_pre), log_post = log1p(pc_post))]
  contact_rows <- list()
  rat <- robust_lm(lk$log_pre, lk, c("burden", "age", "sex", strata_var), paste0("burden", c("1", "2", "3+")))
  for (L in levels(lk$burden)) {
    j <- match(paste0("burden", L), rat$term)
    contact_rows[[length(contact_rows) + 1]] <- data.table(
      exposure = "Prevalent burden", group = burden_lab[L], records = "before baseline",
      linked_n = fmt_n(sum(lk$burden == L)), records_median_iqr = fmt_med(lk[burden == L, pc_pre], 0),
      adjusted_ratio = if (L == "0") "ref" else fmt_ci(exp(rat$est[j]), exp(rat$lo[j]), exp(rat$hi[j])))
  }
  for (k in cvd$code) {
    v <- paste0("prev_", k)
    r1 <- robust_lm(lk$log_pre, lk, c(v, "age", "sex", strata_var), v)
    contact_rows[[length(contact_rows) + 1]] <- data.table(
      exposure = "Prevalent subtype (vs without)", group = lab_of[k], records = "before baseline",
      linked_n = fmt_n(sum(lk[[v]] == 1)), records_median_iqr = fmt_med(lk[get(v) == 1, pc_pre], 0),
      adjusted_ratio = fmt_ci(exp(r1$est), exp(r1$lo), exp(r1$hi)))
  }
  for (k in cvd$code) {
    v <- paste0("prev_", k)
    lk[, inc_any := as.integer(!is.na(get(paste0("inc_t_", k))))]
    s2 <- lk[get(v) == 0]
    r2 <- robust_lm(s2$log_post, s2, c("inc_any", "age", "sex", strata_var, "time"), "inc_any")
    contact_rows[[length(contact_rows) + 1]] <- data.table(
      exposure = "Incident subtype during follow-up (vs without)", group = lab_of[k], records = "after baseline",
      linked_n = fmt_n(sum(s2$inc_any)), records_median_iqr = fmt_med(s2[inc_any == 1, pc_post], 0),
      adjusted_ratio = fmt_ci(exp(r2$est), exp(r2$lo), exp(r2$hi)))
  }
  quart <- function(x) {
    qs <- unique(quantile(x, 0:4 / 4, na.rm = TRUE))
    if (length(qs) < 3) return(NULL)
    cut(x, qs, include.lowest = TRUE, dig.lab = 6)
  }
  lk[, pre_q := quart(pc_pre)]; lk[, tot_q := quart(pc_total)]
  adj_cols <- c(hr_plus_records_before_baseline = "pre_q", hr_plus_all_records = "tot_q")
  adj_cols <- adj_cols[adj_cols %in% names(lk)]
  adj_rows <- list()
  m0 <- fit_cox(lk, "burden")
  madj <- lapply(adj_cols, function(q) fit_cox(lk, "burden", c(covars, q)))
  for (L in c("1", "2", "3+")) {
    h0 <- hr_terms(m0, paste0("burden", L))
    row <- data.table(exposure = burden_lab[L], hr_linked = fmt_ci(h0$hr, h0$lo, h0$hi))
    for (nm in names(madj)) { h <- hr_terms(madj[[nm]], paste0("burden", L)); set(row, j = nm, value = fmt_ci(h$hr, h$lo, h$hi)) }
    adj_rows[[length(adj_rows) + 1]] <- row
  }
  for (k in cvd$code) {
    h0 <- hr_terms(td_model(lk, k)$model, "x")
    row <- data.table(exposure = paste("Incident", lab_of[k]), hr_linked = fmt_ci(h0$hr, h0$lo, h0$hi))
    for (nm in names(adj_cols)) {
      h <- hr_terms(td_model(lk, k, covs = c(covars, adj_cols[[nm]]))$model, "x")
      set(row, j = nm, value = fmt_ci(h$hr, h$lo, h$hi))
    }
    adj_rows[[length(adj_rows) + 1]] <- row
  }
  save_table(rbindlist(contact_rows), "TableS12A_healthcare_contact_by_subtype")
  save_table(rbindlist(adj_rows), "TableS12B_hazard_ratios_adjusted_for_contact")
}

## ---- 12. Response table 1: code-based CKD vs eGFR/UACR at the repeat visit ---

if (run_agreement) {
  log_msg("Response table 1 (agreement)")
  d[, t_v1 := as.numeric(date_v1 - date_v0) / 365.25]
  v1 <- d[!is.na(t_v1) & t_v1 > 0 & (!is.na(egfr_v1) | !is.na(uacr_v1))]
  v1 <- v1[time >= t_v1 | event == 1]        # still followed at the visit, or CKD before it
  v1[, code_ckd := as.integer(event == 1 & time <= t_v1)]
  v1[, lab_ckd := as.integer((!is.na(egfr_v1) & egfr_v1 < 60) | (!is.na(uacr_v1) & uacr_v1 >= uacr_threshold))]
  tab <- table(code = factor(v1$code_ckd, 0:1), lab = factor(v1$lab_ckd, 0:1))
  a <- tab["1", "1"]; b <- tab["1", "0"]; c_ <- tab["0", "1"]; d_ <- tab["0", "0"]; N <- sum(tab)
  po <- (a + d_) / N; pe <- ((a + b) * (a + c_) + (c_ + d_) * (b + d_)) / N^2
  prop_ci <- function(x, n) if (n > 0) sprintf("%.1f%% (%.1f, %.1f)", 100 * x / n,
    100 * binom.test(x, n)$conf.int[1], 100 * binom.test(x, n)$conf.int[2]) else ""
  ts13 <- data.table(
    measure = c("Participants with repeat eGFR or UACR", "Lab CKD (eGFR <60 or UACR \u226530), n",
                "Code-based CKD by the visit, n", "Both", "Code only", "Lab only", "Neither",
                "Sensitivity of codes (lab as reference)", "Specificity of codes", "Positive predictive value",
                "Negative predictive value", "Cohen's kappa"),
    value = c(fmt_n(N), fmt_n(a + c_), fmt_n(a + b), fmt_n(a), fmt_n(b), fmt_n(c_), fmt_n(d_),
              prop_ci(a, a + c_), prop_ci(d_, b + d_), prop_ci(a, a + b), prop_ci(d_, c_ + d_),
              sprintf("%.2f", (po - pe) / (1 - pe))))
  save_table(ts13, "ResponseTable1_code_vs_lab_agreement")
}

## ---- 13. Response table 2: discrimination beyond the CKD-PC predictors -------

if (run_discrimination) {
  log_msg("Response table 2 (discrimination)")
  # Predictors of the CKD Prognosis Consortium incident-CKD equation, refitted
  # here; history of CVD is one of them. The extended model replaces "any
  # CVD" with the five subtypes.
  # (smoking = current smoking; ever smoking is not in the dataset)
  base_p <- c("age", "sex", "ethnic", "egfr", "smoking", "htn", "bmi", "log_uacr", "dm_any")
  dd <- d[complete.cases(d[, c(base_p, "any_prev"), with = FALSE])]
  m_base <- coxph(as.formula(paste("Surv(time, event) ~", paste(c(base_p, "any_prev"), collapse = " + "))),
                  data = dd, x = TRUE)
  m_ext  <- coxph(as.formula(paste("Surv(time, event) ~", paste(c(base_p, prev_cols), collapse = " + "))),
                  data = dd, x = TRUE)
  cc2 <- concordance(m_base, m_ext)
  cdiff <- diff(cc2$concordance); cse <- sqrt(cc2$var[1, 1] + cc2$var[2, 2] - 2 * cc2$var[1, 2])
  risk_at <- function(m, t) {
    bh <- basehaz(m, centered = FALSE); H0 <- c(0, bh$hazard)[findInterval(t, bh$time) + 1]
    1 - exp(-H0 * exp(drop(m$x %*% coef(m))))
  }
  km_s <- function(time, event, t) if (!length(time)) NA_real_ else
    summary(survfit(Surv(time, event) ~ 1), times = t, extend = TRUE)$surv
  nri <- function(r0, r1, time, event, t, cuts = NULL) {
    if (!is.null(cuts)) { r0 <- findInterval(r0, cuts); r1 <- findInterval(r1, cuts) }
    up <- r1 > r0; dn <- r1 < r0; S <- km_s(time, event, t)
    Su <- km_s(time[up], event[up], t); Sd <- km_s(time[dn], event[dn], t)
    pu <- mean(up); pd <- mean(dn)
    if (is.na(Su)) Su <- 0; if (is.na(Sd)) Sd <- 0
    ev <- (pu * (1 - Su) - pd * (1 - Sd)) / (1 - S); ne <- (pd * Sd - pu * Su) / S
    c(ev + ne, ev, ne)
  }
  ts14 <- list(data.table(measure = "Harrell's C, CKD-PC predictors (with any CVD)", value = sprintf("%.4f", cc2$concordance[1])),
               data.table(measure = "Harrell's C, CKD-PC predictors with CVD subtypes", value = sprintf("%.4f", cc2$concordance[2])),
               data.table(measure = "Difference in C (95% CI)", value = fmt_ci(cdiff, cdiff - 1.96 * cse, cdiff + 1.96 * cse, 4)))
  for (t in c(5, 10)) {
    r0 <- risk_at(m_base, t); r1 <- risk_at(m_ext, t)
    cuts <- nri_cuts[[as.character(t)]]
    est_c <- nri(r0, r1, dd$time, dd$event, t, cuts)
    bs_c <- replicate(nri_boot, { i <- sample.int(nrow(dd), replace = TRUE); nri(r0[i], r1[i], dd$time[i], dd$event[i], t, cuts) })
    ci_c <- apply(bs_c, 1, quantile, c(0.025, 0.975), na.rm = TRUE)
    ts14[[length(ts14) + 1]] <- data.table(
      measure = paste0(c(sprintf("Categorical NRI (risk <%g%%, %g-%g%%, \u2265%g%%)", 100 * cuts[1], 100 * cuts[1],
                                 100 * cuts[2], 100 * cuts[2]), "  events", "  non-events"), " at ", t, " years"),
      value = fmt_ci(est_c, ci_c[1, ], ci_c[2, ], 3))
  }
  save_table(rbindlist(ts14), "ResponseTable2_discrimination")
}

## ---- 14. Table S13: medication check; Table S14: proportional hazards -------

meds <- rbindlist(lapply(c(list(All = rep(TRUE, nrow(d))),
                           setNames(lapply(prev_cols, function(v) d[[v]] == 1), paste("Prevalent", cvd$label))),
                         function(g) data.table(N = fmt_n(sum(g)),
                                                statin = fmt_pct(sum(d$statin[g] == 1), sum(g)),
                                                antihypertensive = fmt_pct(sum(d$antihtn[g] == 1), sum(g)),
                                                antihyperglycaemic = fmt_pct(sum(d$antidm[g] == 1), sum(g)))),
              idcol = "group")
save_table(meds, "TableS13_medication_check")

zph <- cox.zph(b2$model)
save_table(data.table(term = rownames(zph$table), chisq = round(zph$table[, "chisq"], 2),
                      df = zph$table[, "df"], p = fmt_p(zph$table[, "p"])), "TableS14_proportional_hazards")
save_fig(function() {
  par(mar = c(4, 4, 1, 1), las = 1, bty = "l")
  plot(zph, var = match("burden", rownames(zph$table)), resid = FALSE, lwd = 1.5,
       xlab = "Years since baseline", ylab = "Beta(t) for CVD burden")
}, "FigureS10_schoenfeld_burden", width = 120, height = 90, pointsize = 8)

## ---- 15. UpSet plots (prevalent and incident CVD) and DAG ------------------------

log_msg("UpSet plots and DAG")
upset_plot <- function(M, labels, top = 15) {
  M <- M[rowSums(M) > 0, , drop = FALSE]
  key <- drop(M %*% 2^(seq_len(ncol(M)) - 1))
  tb <- sort(table(key), decreasing = TRUE)[seq_len(min(top, length(unique(key))))]
  combos <- as.integer(names(tb))
  inter <- data.table(x = seq_along(combos), n = as.integer(tb))
  mat <- rbindlist(lapply(seq_along(combos), function(j) {
    bits <- bitwAnd(combos[j], 2^(seq_len(ncol(M)) - 1)) > 0
    data.table(x = j, set = factor(labels, levels = rev(labels)), on = bits)
  }))
  sizes <- data.table(set = factor(labels, levels = rev(labels)), n = colSums(M))
  pa <- ggplot(inter, aes(x, n)) + geom_col(fill = "#1B64BE", width = 0.7) +
    geom_text(aes(label = fmt_n(n)), vjust = -0.4, size = 7 / .pt) +
    scale_x_continuous(limits = c(0.5, nrow(inter) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "Participants") + theme_pub() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank())
  segs <- mat[on == TRUE, .(lo = min(as.integer(set)), hi = max(as.integer(set))), by = x]
  mat[, yy := as.integer(set)]
  pb <- ggplot(mat, aes(x, yy)) +
    geom_segment(data = segs, aes(x = x, xend = x, y = lo, yend = hi), inherit.aes = FALSE, linewidth = 0.6) +
    geom_point(aes(colour = on), size = 2.2) +
    scale_colour_manual(values = c(`TRUE` = "#191919", `FALSE` = "#D9D9D9"), guide = "none") +
    scale_x_continuous(limits = c(0.5, nrow(inter) + 0.5), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(labels), labels = rev(labels), limits = c(0.5, length(labels) + 0.5),
                       expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + theme_pub() +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(), axis.line = element_blank())
  pc <- ggplot(sizes, aes(n, as.integer(set))) + geom_col(fill = "#6B6B6B", width = 0.6, orientation = "y") +
    scale_x_reverse(breaks = function(l) { b <- pretty(c(0, max(abs(l))), n = 3); b[b <= max(abs(l))] },
                    labels = function(b) ifelse(b >= 1000, paste0(formatC(b / 1000, format = "fg"), "k"), format(b)),
                    expand = expansion(mult = c(0.15, 0))) +
    scale_y_continuous(limits = c(0.5, length(labels) + 0.5), expand = c(0, 0)) + labs(x = "Set size", y = NULL) +
    theme_pub() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
  plot_spacer() + pa + pc + pb + plot_layout(ncol = 2, widths = c(1, 3.2), heights = c(2, 1.1))
}
Mp <- as.matrix(d[, ..prev_cols]); colnames(Mp) <- cvd$code
save_fig(upset_plot(Mp, cvd$label), "FigureS7_upset_prevalent_CVD", width = 183, height = 100)
Mi <- sapply(cvd$code, function(k) as.integer(!is.na(d[[paste0("inc_t_", k)]])))
save_fig(upset_plot(Mi, cvd$label), "FigureS8_upset_incident_CVD", width = 183, height = 100)

nodes <- data.table(
  x = c(5.2, 1.1, 3.4, 6.0, 9.1, 7.6), y = c(5.45, 3, 3.95, 3, 3, 1.3),
  label = c("Measured confounders (adjusted)\nage, sex, ethnicity, deprivation, smoking, BMI,\nSBP and antihypertensives, diabetes and glucose-lowering drugs,\nLDL and total cholesterol, statin, CRP, haemoglobin,\nbaseline eGFR and UACR; assessment centre (strata)",
            "CVD subtype\nor burden", "Mediators (not adjusted)\nhaemodynamic change, AKI,\nprocedures, new drugs",
            "Kidney damage\n(true CKD onset)", "Recorded CKD\n(diagnostic code)", "Healthcare contact\nand testing"),
  fill = c("#E6E6E6", "#D6E6FA", "white", "white", "white", "white"))
edges <- data.table(
  x0 = c(2.5, 6.3, 1.8, 1.6, 4.6, 6.85, 1.5, 8.3),
  y0 = c(4.85, 4.85, 3.0, 3.35, 3.75, 3.0, 2.65, 1.6),
  x1 = c(1.35, 6.1, 5.1, 2.2, 5.4, 8.25, 6.75, 8.95),
  y1 = c(3.4, 3.4, 3.0, 3.7, 3.35, 3.0, 1.3, 2.65),
  type = c("causal", "causal", "causal", "causal", "causal", "causal", "detection", "detection"))
pd <- ggplot() +
  geom_segment(data = edges, aes(x = x0, y = y0, xend = x1, yend = y1, linetype = type),
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.4, colour = "#333333") +
  geom_label(data = nodes, aes(x, y, label = label, fill = fill), size = 7 / .pt, label.size = 0.3,
             label.r = unit(1, "mm"), lineheight = 0.95) +
  annotate("segment", x = c(0.3, 0.3), xend = c(0.9, 0.9), y = c(1.25, 0.85), yend = c(1.25, 0.85),
           linetype = c("solid", "dashed"), linewidth = 0.4, colour = "#333333") +
  annotate("text", x = 1.0, y = c(1.25, 0.85), label = c("Causal pathway", "Ascertainment (detection) pathway"),
           hjust = 0, size = 7 / .pt) +
  scale_fill_identity() +
  scale_linetype_manual(values = c(causal = "solid", detection = "dashed"), guide = "none") +
  coord_cartesian(xlim = c(0.2, 10.1), ylim = c(0.6, 6.15), expand = FALSE) + theme_void()
save_fig(pd, "FigureS9_DAG", width = 183, height = 105)

## ---- 16. Save ----------------------------------------------------------------------

write_html(paste(mapply(table_html, tables_out, names(tables_out)), collapse = "\n"),
           "CVD and CKD revision tables", out("All_tables.html"))
writeLines(capture.output(sessionInfo()), out("session_info.txt"))
fig_log <- rbindlist(fig_log)
cat("\nFigures (device:", fig_device, ")\n"); print(fig_log)
fwrite(fig_log, out("figure_log.csv"))
if (any(!fig_log$saved)) message(sum(!fig_log$saved), " figure(s) not saved: see figure_log.csv")
log_msg("Done. Results in", normalizePath(out_dir))
