###############################################################################
# Dummy dataset for "Cardiovascular disease subtype and burden as determinants
# of CKD risk" (UK Biobank application 88543)
#
# Creates simulated data with the same columns, in the same order, as the
# main analysis data (Data) and the follow-up sensitivity data (Data_1), so
# that CVD_CKD_revision_master.R can be run without access to UK Biobank. All
# values are simulated; none are real participant data. Effect sizes are
# arbitrary and results from these files mean nothing.
#
# Usage: Rscript 00_make_dummy_data.R   ->  writes dummy_CVD_CKD_data.rds (Data)
#        and dummy_followup_sensitivity.rds (Data_1)
###############################################################################

set.seed(2026)
n <- 20000

admin_end <- as.Date("2022-11-30")
date_v0   <- as.Date("2006-03-13") + sample(0:1660, n, replace = TRUE)
admin_t   <- as.numeric(admin_end - date_v0) / 365.25

age     <- round(runif(n, 40, 70))
female  <- rbinom(n, 1, 0.55)
centre  <- sample(11001:11022, n, replace = TRUE)
diab    <- rbinom(n, 1, plogis(-4.5 + 0.04 * (age - 57)))
smoke   <- sample(c("No", "Yes", "Prefer Not Answer"), n, TRUE, c(0.895, 0.104, 0.001))   # current smoking

# Prevalent CVD (correlated through a shared frailty)
frail <- rnorm(n)
lp_cvd <- -5.8 + 0.06 * (age - 57) + 0.6 * (1 - female) + 1.6 * frail
prev <- sapply(c(HF = -2.3, MI = 0.4, Stroke = 0, AF = -0.2, PAD = -0.4),
               function(b) rbinom(n, 1, plogis(lp_cvd + b)))
n_prev <- rowSums(prev)

# Deaths
t_death <- rexp(n, 0.005 * exp(0.08 * (age - 57) + 0.35 * n_prev + 0.3 * (1 - female)))

# Incident CVD (only among those without that prevalent condition)
inc_rate <- c(HF = 0.0020, MI = 0.0025, Stroke = 0.0017, AF = 0.0045, PAD = 0.0009)
t_inc <- sapply(names(inc_rate), function(k) {
  t <- rexp(n, inc_rate[k] * exp(0.07 * (age - 57) + 0.4 * frail))
  t[prev[, k] == 1] <- Inf
  t
})

# CKD and kidney failure on a monthly grid; risk rises after incident CVD
hr_inc <- c(HF = 3.0, MI = 1.8, Stroke = 1.6, AF = 2.0, PAD = 2.2)
egfr <- pmin(pmax(rnorm(n, 95, 12), 60), 130)
base_ckd <- 0.0028 * exp(0.07 * (age - 57) + 0.30 * n_prev + 0.8 * diab - 0.03 * (egfr - 95))
t_ckd <- rep(Inf, n); t_esrd <- rep(Inf, n)
grid <- seq(1 / 12, 17, by = 1 / 12)
for (t in grid) {
  mult <- exp(rowSums(sweep(t_inc < t, 2, log(hr_inc), `*`)))
  at_risk <- is.infinite(t_ckd) & t <= pmin(t_death, admin_t)
  ev <- at_risk & runif(n) < 1 - exp(-base_ckd * mult / 12)
  t_ckd[ev] <- t - runif(sum(ev)) / 12
  r_esrd <- ifelse(is.finite(t_ckd) & t_ckd < t, 0.02, 0.00005)
  at_risk_e <- is.infinite(t_esrd) & t <= pmin(t_death, admin_t)
  ev_e <- at_risk_e & runif(n) < 1 - exp(-r_esrd / 12)
  t_esrd[ev_e] <- t - runif(sum(ev_e)) / 12
}
# A few CKD codes recorded on the same day as an incident HF admission
same_day <- which(is.finite(t_inc[, "HF"]) & t_inc[, "HF"] < pmin(t_death, admin_t) &
                    is.infinite(t_ckd) & runif(n) < 0.05)
t_ckd[same_day] <- t_inc[same_day, "HF"]

end_t  <- pmin(t_death, admin_t)
ckd    <- as.integer(t_ckd <= end_t)
ckd_t  <- pmin(t_ckd, end_t)
esrd   <- as.integer(t_esrd <= end_t)
esrd_t <- pmin(t_esrd, end_t)

inc_ev <- (t_inc <= end_t) * 1L
inc_t  <- pmin(t_inc, end_t)

# Repeat assessment visit (~8% of participants)
has_v1  <- runif(n) < 0.08
t_v1    <- ifelse(has_v1, runif(n, 3, 6), NA)
egfr_v1 <- ifelse(has_v1, egfr - 4 - rnorm(n, 0, 6) - 25 * (ckd == 1 & ckd_t < t_v1), NA)
uacr    <- exp(rnorm(n, log(5.7), 0.7))
uacr    <- pmin(uacr, 29.9)
uacr_v1 <- ifelse(has_v1, uacr * exp(rnorm(n, 0.1, 0.6)) * ifelse(ckd == 1 & ckd_t < t_v1, 6, 1), NA)
v1_ok   <- has_v1 & t_v1 < end_t
egfr60  <- as.integer(v1_ok & egfr_v1 < 60)
uacr30  <- as.integer(v1_ok & uacr_v1 >= 30)
lab_t   <- ifelse(v1_ok, t_v1, end_t)
comb_time <- function(lab_ev) {
  ev <- pmax(ckd, lab_ev)
  t <- ifelse(ckd == 1 & lab_ev == 1, pmin(ckd_t, lab_t), ifelse(ckd == 1, ckd_t, ifelse(lab_ev == 1, lab_t, end_t)))
  list(ev = ev, t = t)
}
c1 <- comb_time(egfr60); c3 <- comb_time(pmax(egfr60, uacr30))

# Labels as in the processed dataset
base_lab <- function(k, txt) ifelse(prev[, k] == 1, paste("Baseline", txt), paste("No Baseline", txt))
inc_lab  <- function(k, txt) ifelse(prev[, k] == 1, paste("Baseline", txt),
                                    ifelse(inc_ev[, k] == 1, paste("Developed", txt), paste("No", txt)))
inc_time <- function(k) ifelse(prev[, k] == 1, -round(runif(n, 0.1, 20), 2), inc_t[, k])
# ESRD: 1 = during follow-up, 0 = none, -1 = before baseline (negative time)
esrd_code <- esrd; esrd_time <- esrd_t
pre <- sample(which(esrd == 0), 5); esrd_code[pre] <- -1L; esrd_time[pre] <- -runif(5, 1, 10)

# Baseline CVD type labels, as in the processed dataset
lab_short <- c(HF = "HF", MI = "MI", Stroke = "Stroke", AF = "Atrial Fibrill", PAD = "PAD")
type_lab <- apply(prev, 1, function(r) {
  k <- names(r)[r == 1]
  if (length(k) == 0) "No Baseline CVD" else if (length(k) >= 3) "3 or more CVD baseline disease" else
    paste("Baseline", paste(lab_short[k], collapse = "-"))
})
type1 <- ifelse(n_prev == 0, "No Baseline CVD", ifelse(n_prev == 1, paste(type_lab, "Only"),
                ifelse(n_prev == 2, "2 CVD", "3 or more CVD")))
type2 <- ifelse(n_prev == 0, "No Baseline CVD", ifelse(n_prev == 1, "1 CVD",
                ifelse(n_prev == 2, "2 CVD", "3 or more CVD")))


Data <- data.frame(
  ID = 1000000 + seq_len(n),
  CKD = ckd, ckd_t = ckd_t,
  `Attending Date V0` = date_v0,
  `Attending Date V1` = as.Date(ifelse(has_v1, date_v0 + round(t_v1 * 365.25), NA), origin = "1970-01-01"),
  Age_V0 = age,
  Sex = ifelse(female == 1, "Female", "Male"),
  Ethnic = sample(c("White", "Other"), n, TRUE, c(0.95, 0.05)),
  `BMI V0` = round(rnorm(n, 27.3, 4.5), 1),
  `Townsend deprivation index at recruitment` = round(rnorm(n, -1.4, 3), 2),
  Baseline_Smoking = smoke,
  Assessment_Centre_V0 = as.character(centre),
  LDL_V0 = round(rnorm(n, 3.55 - 0.6 * (n_prev > 0), 0.8), 2),
  TotalCholesterol_V0 = round(rnorm(n, 5.7 - 0.8 * (n_prev > 0), 1.1), 2),
  `Statin prescribed` = ifelse(rbinom(n, 1, ifelse(n_prev > 0, 0.70, 0.12)) == 1, "Yes", "Not Reported or Not Sure"),
  `Anti-hypertensive prescribed` = ifelse(rbinom(n, 1, ifelse(n_prev > 0, 0.60, 0.15)) == 1, "Yes", "Not Reported or Not Sure"),
  Diabetes_Baseline_ICD = ifelse(diab == 1, "Baseline DM", "Other"),
  `Antihyperglycemic Drugs` = ifelse(rbinom(n, 1, ifelse(diab == 1, 0.6, 0.002)) == 1, "Yes", "Not Reported or Not Sure"),
  `Haemoglobin Concentration V0` = round(rnorm(n, 14.1 + 0.9 * (1 - female), 1), 1),
  Haemoglobin_pct = round(rnorm(n, 5.4 + 1.2 * diab, 0.4), 1),
  SBP_V0 = round(rnorm(n, 137, 18)),
  UriACR_V0 = round(uacr, 2),
  UriACR_V0_Detected = ifelse(runif(n) < 0.27, round(uacr * 1.4, 2), NA),
  eGFR_2021 = round(egfr, 1),
  eGFR_2021_v1 = round(egfr_v1, 1),
  `C-reactive protein V0` = round(exp(rnorm(n, log(1.3), 1)), 2),
  Death = as.integer(t_death <= admin_t), Death_t = end_t,
  ESRD = esrd_code, ESRD_t = esrd_time,
  MI_UKB = inc_lab("MI", "MI"), MI_UKB_t = inc_time("MI"),
  Stroke_UKB = inc_lab("Stroke", "Stroke"), Stroke_UKB_t = inc_time("Stroke"),
  HF_ICD = inc_lab("HF", "HF"), HF_ICD_t = inc_time("HF"),
  Atrial_Fibrill_ICD = inc_lab("AF", "Atrial Fibrill"), Atrial_Fibrill_ICD_t = inc_time("AF"),
  PAD_combine = inc_lab("PAD", "PAD"), PAD_combine_time = as.character(date_v0 + round(inc_time("PAD") * 365.25)),
  PAD_combine_t = inc_time("PAD"),
  UriACR_V1 = round(uacr_v1, 2), UriACR_V1_Detected = ifelse(has_v1 & runif(n) < 0.3, round(uacr_v1, 2), NA),
  Baseline_HF = base_lab("HF", "HF"), Baseline_MI = base_lab("MI", "MI"), Baseline_Stroke = base_lab("Stroke", "Stroke"),
  Baseline_Atrial_Fibrill = base_lab("AF", "Atrial Fibrill"), Baseline_PAD = base_lab("PAD", "PAD"),
  Baseline_CVD_Type = type_lab, Baseline_CVD_Type1 = type1, Baseline_CVD_Type2 = type2,
  eGFR_40decline = as.integer(v1_ok & egfr_v1 <= 0.6 * egfr), eGFR_40decline_t = lab_t,
  CKD_Combined_v1_eGFR_less60 = c1$ev, CKD_Combined_v1_eGFR_less60_time = c1$t,
  CKD_Combined_v1_eGFR_less60_UACR_geq30 = c3$ev, CKD_Combined_v1_eGFR_less60_UACR_geq30_time = c3$t,
  check.names = FALSE
)

# Incident cataract (negative control) and primary-care record counts
cat_base <- rbinom(n, 1, 0.03)
t_cat <- rexp(n, 0.008 * exp(0.08 * (age - 57)))
cat_ev <- as.integer(cat_base == 0 & t_cat <= end_t)
Data$Incident_Cataract_combine <- ifelse(cat_base == 1, -1L, cat_ev)
Data$Incident_Cataract_combine_time <- as.character(date_v0 + round(ifelse(cat_ev == 1, t_cat, end_t) * 365.25))
Data$Incident_Cataract_combine_t <- ifelse(cat_base == 1, -round(runif(n, 0.1, 10), 2), ifelse(cat_ev == 1, t_cat, end_t))
pc_total <- round(exp(rnorm(n, 6 + 0.25 * n_prev + 0.01 * (age - 57), 0.8)))
pc_total[runif(n) < 0.542] <- NA
Data$PrimaryCare_Total_Count <- pc_total
Data$PrimaryCare_BeforeBase_Count <- round(pc_total * runif(n, 0.3, 0.6) * exp(0.1 * n_prev))

# Same columns, in the same order, as the UK Biobank data (colnames(Data))
shared <- c("ID", "CKD", "ckd_t", "Attending Date V0", "Attending Date V1", "Age_V0", "Sex", "Ethnic",
  "BMI V0", "Townsend deprivation index at recruitment", "Baseline_Smoking", "Assessment_Centre_V0",
  "LDL_V0", "TotalCholesterol_V0", "Statin prescribed", "Anti-hypertensive prescribed",
  "Diabetes_Baseline_ICD", "Antihyperglycemic Drugs", "Haemoglobin Concentration V0", "Haemoglobin_pct",
  "SBP_V0", "UriACR_V0", "UriACR_V0_Detected", "eGFR_2021", "eGFR_2021_v1", "C-reactive protein V0",
  "Death", "Death_t", "ESRD", "ESRD_t", "MI_UKB", "MI_UKB_t", "Stroke_UKB", "Stroke_UKB_t", "HF_ICD",
  "HF_ICD_t", "Atrial_Fibrill_ICD", "Atrial_Fibrill_ICD_t", "Incident_Cataract_combine",
  "Incident_Cataract_combine_time", "Incident_Cataract_combine_t", "PrimaryCare_Total_Count",
  "PrimaryCare_BeforeBase_Count", "PAD_combine", "PAD_combine_time", "PAD_combine_t", "UriACR_V1",
  "UriACR_V1_Detected", "Baseline_HF", "Baseline_MI", "Baseline_Stroke", "Baseline_Atrial_Fibrill",
  "Baseline_PAD", "Baseline_CVD_Type", "Baseline_CVD_Type1", "Baseline_CVD_Type2", "eGFR_40decline",
  "eGFR_40decline_t")
main_cols <- c(shared, "CKD_Combined_v1_eGFR_less60", "CKD_Combined_v1_eGFR_less60_time",
               "CKD_Combined_v1_eGFR_less60_UACR_geq30", "CKD_Combined_v1_eGFR_less60_UACR_geq30_time")
# Follow-up sensitivity data (Data_1): participants with a repeat eGFR or UACR
Data1 <- Data[has_v1, shared]
Data1$CKD_Combined       <- c3$ev[has_v1]; Data1$CKD_Combined_time  <- c3$t[has_v1]
Data1$eGFR_2021_less60   <- egfr60[has_v1]; Data1$eGFR_2021_less60_t <- lab_t[has_v1]
Data1$CKD_Combined2      <- c1$ev[has_v1]; Data1$CKD_Combined2_time <- c1$t[has_v1]
Data1$UACR_geq30         <- uacr30[has_v1]; Data1$UACR_geq30_t      <- lab_t[has_v1]
Data1$CKD_Combined3      <- c3$ev[has_v1]; Data1$CKD_Combined3_time <- c3$t[has_v1]
saveRDS(Data1, "dummy_followup_sensitivity.rds")

Data <- Data[, main_cols]
saveRDS(Data, "dummy_CVD_CKD_data.rds")
# Blood pressure and self-reported hypertension for the hypertension definition:
# in UK Biobank they come from the combined dataset (Data_2), matched by ID
sbp <- Data$SBP_V0
Data2 <- data.frame(ID = Data$ID,
                    SBP_V0 = sbp,
                    DBP_V0 = round(0.45 * sbp + rnorm(nrow(Data), 20, 8)),
                    Baseline_Hypertension_Diagnosed = ifelse(rbinom(nrow(Data), 1, plogis(-4 + 0.025 * sbp)) == 1,
                                                             "Yes", "No"),
                    check.names = FALSE)
saveRDS(Data2, "dummy_combined_bp.rds")
cat("Dummy datasets written: dummy_CVD_CKD_data.rds (", nrow(Data), "rows,", ncol(Data), "columns ),",
    "dummy_followup_sensitivity.rds (", nrow(Data1), "rows,", ncol(Data1), "columns ) and",
    "dummy_combined_bp.rds (", nrow(Data2), "rows )\n")
