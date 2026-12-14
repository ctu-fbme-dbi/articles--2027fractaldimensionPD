#!/usr/bin/env Rscript
# =============================================================================
# make_figures.R
# Figures and tables for the manuscript
# "Fractal dimension of striatal structural connectivity in de novo PD and iRBD"
#
# Usage:  1) put all input files into DATA_DIR (see INPUT FILES below)
#         2) Rscript make_figures.R          (or source() it in RStudio)
# Output: OUT_DIR/figures/*.pdf + *.png, OUT_DIR/tables/*.csv,
#         OUT_DIR/analysis_log.txt (key numbers to check against the text)
#
# Required packages: readr, readxl, dplyr, tidyr, ggplot2, patchwork,
#                    stringr, purrr, tibble
# Optional:          RNifti (only for Fig. 1C from an example NIfTI map)
# =============================================================================

# ----------------------------- SETTINGS --------------------------------------

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) == 1) return(dirname(normalizePath(f)))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  getwd()
}
SCRIPT_DIR <- get_script_dir()

DATA_DIR <- file.path(SCRIPT_DIR, "data_files")             # folder with all input files
OUT_DIR  <- file.path(SCRIPT_DIR, "output_files") # results are written here
message("Reading input files from: ", DATA_DIR)
if (!dir.exists(DATA_DIR)) {
  stop("Folder not found: ", DATA_DIR,
       "\nPut the 'data' folder next to make_figures.R")
}

# INPUT FILES (names as exported; change if yours differ)
F_FD_PATTERN  <- "FD_p%d_boxes_%s.csv"
F_FD          <- "FD_p95_boxes_std.csv"     
F_DEMO        <- "demographics.csv"
F_DAT         <- "datscan.xlsx" 
F_UPDRS       <- "UPDRS_DATA.csv"
F_EHI         <- "EHI.csv"                   
F_TIV         <- "TIVs.xlsx"                  
F_REDCAP_FULL <- "redcap_all.csv"  


PRIMARY_PCT   <- 95
PRIMARY_BOX   <- "std"
EXCLUDE       <- c("SUBJECT_EXCLUDED")        # QC failure

if (file.exists(file.path(SCRIPT_DIR, "file_mapping_local.R"))) {
  source(file.path(SCRIPT_DIR, "file_mapping_local.R"))
}

GROUP_COLS <- c(HC = "#8C8C8C", iRBD = "#E69F00", PD = "#0072B2")
FIG_DPI    <- 600

# ----------------------------- PACKAGES --------------------------------------

pkgs <- c("readr", "readxl", "dplyr", "tidyr", "ggplot2", "patchwork",
          "stringr", "purrr", "tibble")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop("Install missing packages first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(stringr)
  library(purrr)
  library(tibble)
})

dir.create(file.path(OUT_DIR, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_DIR, "tables"),  recursive = TRUE, showWarnings = FALSE)
LOG_FILE <- file.path(OUT_DIR, "analysis_log.txt")
cat("make_figures.R run", format(Sys.time()), "\n\n", file = LOG_FILE)

logf <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", file = LOG_FILE, append = TRUE)
  message(txt)
}
inpath <- function(f) file.path(DATA_DIR, f)

# ----------------------------- HELPERS ---------------------------------------

norm_id <- function(x) toupper(gsub("[^A-Za-z0-9]", "", as.character(x)))

recode_group <- function(g) {
  factor(dplyr::recode(g, CON = "HC", RBD = "iRBD", BIOPD = "PD"),
         levels = c("HC", "iRBD", "PD"))
}

fmt_p <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
}

p_lab <- function(p) ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
RHO <- "\u03c1"
HEADROOM <- scale_y_continuous(expand = expansion(mult = c(0.05, 0.22)))

fmt_ms <- function(x, d = 3) {
  sprintf(paste0("%.", d, "f ± %.", d, "f"),
          mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
}

# Spearman rho with approximate 95% CI (Fisher z, SE = 1.03 / sqrt(n - 3))
spear <- function(x, y) {
  ok <- stats::complete.cases(x, y)
  n <- sum(ok)
  if (n < 5) {
    return(tibble(n = n, rho = NA_real_, lo = NA_real_,
                  hi = NA_real_, p = NA_real_))
  }
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman",
                                  exact = FALSE))
  r <- unname(ct$estimate)
  z <- atanh(r)
  se <- 1.03 / sqrt(n - 3)
  tibble(n = n, rho = r, lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se),
         p = ct$p.value)
}

# Partial Spearman correlation: Pearson correlation of rank residuals
pspear <- function(x, y, covs) {
  covs <- as.data.frame(covs)
  ok <- stats::complete.cases(x, y, covs)
  n <- sum(ok)
  k <- ncol(covs)
  if (n < k + 5) return(tibble(n = n, rho = NA_real_, p = NA_real_))
  rx <- rank(x[ok])
  ry <- rank(y[ok])
  X <- cbind(1, sapply(covs[ok, , drop = FALSE],
                       function(v) rank(as.numeric(v))))
  ex <- rx - X %*% qr.coef(qr(X), rx)
  ey <- ry - X %*% qr.coef(qr(X), ry)
  r <- cor(as.numeric(ex), as.numeric(ey))
  t <- r * sqrt((n - 2 - k) / (1 - r^2))
  tibble(n = n, rho = r, p = 2 * pt(-abs(t), df = n - 2 - k))
}

theme_paper <- function(base = 9) {
  theme_classic(base_size = base) +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          legend.position = "none",
          axis.text = element_text(colour = "black"),
          plot.tag = element_text(face = "bold"))
}

save_fig <- function(p, name, w_mm, h_mm) {
  dev_pdf <- if (capabilities("cairo")) cairo_pdf else "pdf"
  ggsave(file.path(OUT_DIR, "figures", paste0(name, ".pdf")), p,
         width = w_mm, height = h_mm, units = "mm", device = dev_pdf)
  ggsave(file.path(OUT_DIR, "figures", paste0(name, ".png")), p,
         width = w_mm, height = h_mm, units = "mm", dpi = FIG_DPI)
  logf("saved figure ", name)
}

save_tab <- function(df, name) {
  write_csv(df, file.path(OUT_DIR, "tables", paste0(name, ".csv")), na = "")
  logf("saved table  ", name)
}

apply_sign_fix <- function(df) {
  for (i in seq_len(nrow(SIGN_FIX))) {
    s <- SIGN_FIX$subject[i]
    cc <- SIGN_FIX$column[i]
    if (!cc %in% names(df)) next
    j <- which(df$subject == s)
    if (length(j) == 1 && !is.na(df[[cc]][j]) && df[[cc]][j] > 0) {
      logf("sign fix: ", s, " ", cc, " ", df[[cc]][j], " -> ", -df[[cc]][j])
      df[[cc]][j] <- -df[[cc]][j]
    }
  }
  df
}

# ----------------------------- LOAD DATA -------------------------------------

read_fd <- function(pct, box) {
  f <- inpath(sprintf(F_FD_PATTERN, pct, box))
  if (!file.exists(f)) return(NULL)
  read_csv(f, show_col_types = FALSE) %>%
    mutate(subject = norm_id(subject), pct = pct, box = box)
}

fd_all <- bind_rows(lapply(c(90, 95, 99), function(p) {
  bind_rows(lapply(c("std", "fine", "coarse"), function(b) read_fd(p, b)))
}))
if (nrow(fd_all) == 0) stop("No FD_p*_boxes_*.csv files found in ", DATA_DIR)

fd_all <- fd_all %>%
  filter(!subject %in% EXCLUDE) %>%
  mutate(group = recode_group(group))
logf("FD files loaded: ",
     paste(unique(paste0("p", fd_all$pct, "_", fd_all$box)), collapse = ", "))

fd <- fd_all %>% filter(pct == PRIMARY_PCT, box == PRIMARY_BOX)
if (nrow(fd) == 0) stop("Primary FD file not found")

# Tractogram extent (number of non-zero voxels of fdt_paths)
ext <- read_csv(inpath(F_FD), show_col_types = FALSE) %>%
  mutate(subject = norm_id(subject)) %>%
  filter(!subject %in% EXCLUDE) %>%
  distinct(subject, hemisphere, n_nonzero_total)

# Demographics: primary age and sex
demo <- read_csv(inpath(F_DEMO), show_col_types = FALSE) %>%
  transmute(subject = norm_id(subject),
            age = suppressWarnings(as.numeric(age_MRI)),
            sex_demo = na_if(str_trim(as.character(pohlavi)), "NA")) %>%
  filter(!is.na(subject), subject != "") %>%
  arrange(is.na(age), is.na(sex_demo)) %>%
  distinct(subject, .keep_all = TRUE)

# EHI (Edinburgh Handedness Inventory)
ehi_df <- read_csv(inpath(F_EHI), show_col_types = FALSE) %>%
  transmute(subject = norm_id(study_id),
            ehi = suppressWarnings(as.numeric(EHI))) %>%
  filter(!is.na(subject), subject != "") %>%
  arrange(is.na(ehi)) %>%
  distinct(subject, .keep_all = TRUE)

# TIV (Total Intracranial Volume from MP2RAGE)
tiv_raw <- read_excel(inpath(F_TIV), col_types = "text")
names(tiv_raw) <- str_trim(names(tiv_raw))
id_col <- names(tiv_raw)[1]
tiv_col <- grep("tiv_mp2rage", names(tiv_raw), ignore.case = TRUE, value = TRUE)[1]
if (is.na(tiv_col)) {
  stop("Column 'TIV_mp2rage' not found in ", F_TIV,
       ". Found columns: ", paste(names(tiv_raw), collapse = ", "))
}

tiv_df <- tiv_raw %>%
  transmute(subject = norm_id(.data[[id_col]]),
            tiv = suppressWarnings(as.numeric(gsub(",", ".", str_trim(.data[[tiv_col]]))))) %>%
  filter(!is.na(subject), subject != "") %>%
  arrange(is.na(tiv)) %>%
  distinct(subject, .keep_all = TRUE)

# DaTscan (REDCap export; may be a CSV stored in a single Excel column)
read_dat <- function(path) {
  raw <- read_excel(path, col_names = FALSE, col_types = "text")
  if (ncol(raw) == 1) {
    txt <- raw[[1]]
    txt[is.na(txt)] <- ""
    d <- read_csv(I(paste(txt, collapse = "\n")),
                  col_types = cols(.default = col_character()))
  } else {
    d <- read_excel(path, col_types = "text")
  }
  num <- grep("^datscan_", names(d), value = TRUE)
  num <- setdiff(num, "datscan_termin")
  d %>%
    mutate(across(all_of(num), ~ suppressWarnings(as.numeric(str_trim(.x)))),
           subject = norm_id(study_id))
}
dat_raw <- read_dat(inpath(F_DAT))
mri_dates <- dat_raw %>%
  filter(!is.na(termin_mri), termin_mri != "") %>%
  distinct(subject, .keep_all = TRUE) %>%
  transmute(subject, mri_date = as.Date(substr(termin_mri, 1, 10)))
dat <- dat_raw %>%
  filter(str_detect(redcap_event_name, "^enrollment"),
         !is.na(datscan_stri_dx)) %>%
  distinct(subject, .keep_all = TRUE) %>%
  left_join(mri_dates, by = "subject") %>%
  mutate(spect_date = as.Date(substr(datscan_termin, 1, 10)),
         gap_days = as.numeric(spect_date - mri_date),
         sex_dat = na_if(str_trim(pohlavi), "")) %>%
  apply_sign_fix()

#MDS-UPDRS at enrolment (PD)

it <- function(x) paste0("mdsupdrs_", x)
TREM   <- it(c("3_15_a", "3_15_b", "3_16_a", "3_16_b", "3_17_a", "3_17_b",
               "3_17_c", "3_17_d", "3_17_e", "3_18"))
BODY_R <- it(c("3_3_b", "3_3_d", "3_4_a", "3_5_a", "3_6_a", "3_7_a", "3_8_a",
               "3_15_a", "3_16_a", "3_17_a", "3_17_c"))
BODY_L <- it(c("3_3_c", "3_3_e", "3_4_b", "3_5_b", "3_6_b", "3_7_b", "3_8_b",
               "3_15_b", "3_16_b", "3_17_b", "3_17_d"))
extract_updrs <- function(df) {
  req_cols <- c("mdsupdrs_i", "mdsupdrs_ii", "mdsupdrs_iii", TREM, BODY_R, BODY_L)
  for (cc in req_cols) {
    if (!cc %in% names(df)) df[[cc]] <- NA_real_
  }
  df %>%
    mutate(subject = norm_id(study_id)) %>%
    filter(str_detect(redcap_event_name, "^enrollment"),   #redcap_event_name == "enrollment_arm_2"
           is.na(redcap_repeat_instrument) | redcap_repeat_instrument == "") %>%
    mutate(across(all_of(req_cols), ~ suppressWarnings(as.numeric(str_trim(as.character(.x)))))) %>%
    mutate(updrs_total    = mdsupdrs_i + mdsupdrs_ii + mdsupdrs_iii,
           updrs_iii      = mdsupdrs_iii,
           updrs_tremor   = rowSums(across(all_of(TREM))),
           updrs_iii_notr = updrs_iii - updrs_tremor,
           body_R         = rowSums(across(all_of(BODY_R))),
           body_L         = rowSums(across(all_of(BODY_L)))) %>%
    arrange(is.na(updrs_iii), is.na(updrs_total)) %>%
    distinct(subject, .keep_all = TRUE) %>%
    select(subject, updrs_total, updrs_iii, updrs_tremor, updrs_iii_notr,
           body_R, body_L)
}
upd <- read_csv(inpath(F_UPDRS), show_col_types = FALSE, guess_max = 5000) %>%
  extract_updrs()

#----------------------------- REDCAP FULL FALLBACK --------------------------
  
  if (!is.na(F_REDCAP_FULL) && file.exists(inpath(F_REDCAP_FULL))) {
    rc_raw <- read_csv(inpath(F_REDCAP_FULL),
                       col_types = cols(.default = col_character()),
                       show_col_types = FALSE) %>%
      mutate(subject = norm_id(study_id),
             is_base = is.na(redcap_repeat_instrument) | redcap_repeat_instrument == "")
    
  #  1. Fallback MRI dates
    
    rc_mri <- rc_raw %>%
      filter(!is.na(termin_mri), str_trim(termin_mri) != "") %>%
      distinct(subject, .keep_all = TRUE) %>%
      transmute(subject, mri_date_rc = as.Date(substr(str_trim(termin_mri), 1, 10)))
    
   # 2. Fallback demographics (age_0 or calculated from datum_narozeni, and pohlavi)
    
    rc_demo <- rc_raw %>%
      filter(is_base) %>%
      left_join(rc_mri, by = "subject") %>%
      mutate(
        age_num = suppressWarnings(as.numeric(gsub(",", ".", str_trim(age_0)))),
        dob     = as.Date(substr(str_trim(datum_narozeni), 1, 10)),
        ex_date = as.Date(substr(str_trim(datum_vysetreni), 1, 10)),
        ref_dt  = coalesce(mri_date_rc, ex_date),
        age_calc = ifelse(!is.na(dob) & !is.na(ref_dt),
                          as.numeric(ref_dt - dob) / 365.25, NA_real_),
        age_rc  = coalesce(age_num, age_calc),
        sex_rc  = na_if(str_trim(pohlavi), "")
      ) %>%
      arrange(desc(str_detect(redcap_event_name, "^enrollment")),
              is.na(age_rc), is.na(sex_rc)) %>%
      distinct(subject, .keep_all = TRUE) %>%
      select(subject, age_rc, sex_rc)
    demo_before <- demo
    demo <- full_join(demo, rc_demo, by = "subject") %>%
      transmute(subject,
                age = coalesce(age, age_rc),
                sex_demo = coalesce(sex_demo, sex_rc))
    n_age_added <- sum(!is.na(demo$age)) - sum(!is.na(demo_before$age))
    n_sex_added <- sum(!is.na(demo$sex_demo)) - sum(!is.na(demo_before$sex_demo))
    
   # 3. Fallback EHI
    
    rc_ehi <- rc_raw %>%
      filter(is_base, !is.na(ehi), str_trim(ehi) != "") %>%
      transmute(subject,
                ehi_rc = suppressWarnings(as.numeric(gsub(",", ".", str_trim(ehi))))) %>%
      filter(!is.na(ehi_rc)) %>%
      distinct(subject, .keep_all = TRUE)
    ehi_before <- ehi_df
    ehi_df <- full_join(ehi_df, rc_ehi, by = "subject") %>%
      transmute(subject, ehi = coalesce(ehi, ehi_rc))
    n_ehi_added <- sum(!is.na(ehi_df$ehi)) - sum(!is.na(ehi_before$ehi))
    
  #  4. Fallback DaTscan
    
    dat_num_cols <- setdiff(grep("^datscan_", names(rc_raw), value = TRUE),
                            c("datscan_termin", "datscan_zaver", "datscan_complete"))
    rc_dat <- rc_raw %>%
      filter(is_base, str_detect(redcap_event_name, "^enrollment"),
             !is.na(datscan_stri_dx), str_trim(datscan_stri_dx) != "") %>%
      mutate(across(all_of(dat_num_cols),
                    ~ suppressWarnings(as.numeric(gsub(",", ".", str_trim(.x)))))) %>%
      distinct(subject, .keep_all = TRUE) %>%
      left_join(rc_mri, by = "subject") %>%
      mutate(spect_date_rc = as.Date(substr(str_trim(datscan_termin), 1, 10)),
             gap_days_rc   = as.numeric(spect_date_rc - mri_date_rc),
             sex_dat_rc    = na_if(str_trim(pohlavi), "")) %>%
      apply_sign_fix()
    dat_before_n <- sum(!is.na(dat$datscan_stri_dx))
    common_dat_cols <- intersect(names(dat), names(rc_dat))
    common_dat_cols <- setdiff(common_dat_cols, "subject")
    dat <- full_join(dat, rc_dat, by = "subject", suffix = c("", "_rc_tmp"))
    for (cc in common_dat_cols) {
      tmp_cc <- paste0(cc, "_rc_tmp")
      if (tmp_cc %in% names(dat)) {
        dat[[cc]] <- coalesce(dat[[cc]], dat[[tmp_cc]])
      }
    }
    dat <- dat %>%
      mutate(mri_date   = coalesce(mri_date, mri_date_rc),
             spect_date = coalesce(spect_date, spect_date_rc),
             gap_days   = coalesce(gap_days, as.numeric(spect_date - mri_date), gap_days_rc),
             sex_dat    = coalesce(sex_dat, sex_dat_rc)) %>%
      select(-ends_with("_rc_tmp"), -any_of(c("mri_date_rc", "spect_date_rc",
                                              "gap_days_rc", "sex_dat_rc")))
    n_dat_added <- sum(!is.na(dat$datscan_stri_dx)) - dat_before_n
    
#    5. Fallback MDS-UPDRS
    
    rc_upd <- extract_updrs(rc_raw)
    upd_before_n <- sum(!is.na(upd$updrs_iii))
    upd <- full_join(upd, rc_upd, by = "subject", suffix = c("", "_rc_tmp")) %>%
      mutate(updrs_total    = coalesce(updrs_total, updrs_total_rc_tmp),
             updrs_iii      = coalesce(updrs_iii, updrs_iii_rc_tmp),
             updrs_tremor   = coalesce(updrs_tremor, updrs_tremor_rc_tmp),
             updrs_iii_notr = coalesce(updrs_iii_notr, updrs_iii_notr_rc_tmp),
             body_R         = coalesce(body_R, body_R_rc_tmp),
             body_L         = coalesce(body_L, body_L_rc_tmp)) %>%
      select(-ends_with("_rc_tmp"))
    n_upd_added <- sum(!is.na(upd$updrs_iii)) - upd_before_n
    logf(sprintf("Fallback REDCap CSV (%s): supplemented age=%+d, sex=%+d, EHI=%+d, DaTscan=%+d, UPDRS=%+d",
                 F_REDCAP_FULL, n_age_added, n_sex_added, n_ehi_added, n_dat_added, n_upd_added))
  } else {
    logf("Fallback REDCap CSV skipped (file not found: ", F_REDCAP_FULL, ")")
  }
REG <- tribble(
  ~region,             ~dx,                   ~sin,
  "Striatum",          "datscan_stri_dx",     "datscan_stri_sin",
  "Caudate nucleus",   "datscan_cau_dx",      "datscan_cau_sin",
  "Putamen",           "datscan_put_dx",      "datscan_put_sin",
  "Anterior putamen",  "datscan_ant_put_dx",  "datscan_put_ant_sin",
  "Posterior putamen", "datscan_put_post_dx", "datscan_put_post_sin"
)
REG$region <- factor(REG$region, levels = REG$region)

#Report Z-scores whose side order contradicts SBR by a large margin

for (i in seq_len(nrow(REG))) {
  a <- REG$dx[i]
  b <- REG$sin[i]
  bad <- dat %>%
    filter(!is.na(.data[[a]]), !is.na(.data[[paste0(a, "_2")]])) %>%
    filter(sign(.data[[a]] - .data[[b]]) !=
             sign(.data[[paste0(a, "_2")]] - .data[[paste0(b, "_2")]]),
           abs(.data[[paste0(a, "_2")]] - .data[[paste0(b, "_2")]]) > 1.5)
  if (nrow(bad) > 0) {
    logf("CHECK DaTscan ", REG$region[i], ": ",
         paste(bad$subject, collapse = ", "))
  }
}
UPDRS_VARS <- c(updrs_total    = "Total (I-III)",
                updrs_iii      = "Part III",
                updrs_tremor   = "Tremor (3.15-3.18)",
                updrs_iii_notr = "Part III without tremor")

# ----------------------------- SUBJECT TABLE ---------------------------------

wide <- fd %>%
  select(subject, group, hemisphere, D2, n_nonzero, R2, RMSE) %>%
  pivot_wider(names_from = hemisphere,
              values_from = c(D2, n_nonzero, R2, RMSE)) %>%
  left_join(ext %>% pivot_wider(names_from = hemisphere,
                                values_from = n_nonzero_total,
                                names_prefix = "ext_"), by = "subject") %>%
  left_join(demo, by = "subject") %>%
  left_join(tiv_df, by = "subject") %>%
  left_join(ehi_df, by = "subject") %>%
  left_join(dat %>% select(-any_of(c("group", "age", "tiv", "ehi"))), by = "subject") %>%
  left_join(upd %>% select(-any_of(c("group", "age", "tiv", "ehi"))), by = "subject") %>%
  mutate(sex = factor(coalesce(sex_demo, sex_dat), levels = c("F", "M")))

# Age-normalised D2 (regression on age in HC, per hemisphere)
for (h in c("LH", "RH")) {
  hc <- wide %>% filter(group == "HC")
  m <- lm(as.formula(paste0("D2_", h, " ~ age")), data = hc)
  wide[[paste0("D2z_", h)]] <-
    (wide[[paste0("D2_", h)]] - predict(m, newdata = wide)) / sigma(m)
}

long <- fd %>%
  left_join(ext, by = c("subject", "hemisphere")) %>%
  left_join(wide %>% select(subject, age, sex, tiv, ehi), by = "subject")

logf("Analysed: ", paste(names(table(wide$group)), table(wide$group),
                         collapse = ", "))
logf("Available TIV: ", sum(!is.na(wide$tiv)), "/", nrow(wide),
     "; Available EHI: ", sum(!is.na(wide$ehi)), "/", nrow(wide))

# ----------------------------- FLOW COUNTS -----------------------------------

has_dat <- !is.na(wide$datscan_stri_dx)
flow <- tibble(
  step = c("Analysed (after QC)", "With DAT-SPECT",
           "With anterior/posterior putamen", "With MDS-UPDRS (PD)",
           "With age and sex", "With TIV (MP2RAGE)", "With EHI"),
  HC   = c(sum(wide$group == "HC"), NA, NA, NA,
           sum(wide$group == "HC" & !is.na(wide$age) & !is.na(wide$sex)),
           sum(wide$group == "HC" & !is.na(wide$tiv)),
           sum(wide$group == "HC" & !is.na(wide$ehi))),
  iRBD = c(sum(wide$group == "iRBD"), sum(wide$group == "iRBD" & has_dat),
           sum(wide$group == "iRBD" & !is.na(wide$datscan_ant_put_dx)), NA,
           sum(wide$group == "iRBD" & !is.na(wide$age) & !is.na(wide$sex)),
           sum(wide$group == "iRBD" & !is.na(wide$tiv)),
           sum(wide$group == "iRBD" & !is.na(wide$ehi))),
  PD   = c(sum(wide$group == "PD"), sum(wide$group == "PD" & has_dat),
           sum(wide$group == "PD" & !is.na(wide$datscan_ant_put_dx)),
           sum(wide$group == "PD" & !is.na(wide$updrs_iii)),
           sum(wide$group == "PD" & !is.na(wide$age) & !is.na(wide$sex)),
           sum(wide$group == "PD" & !is.na(wide$tiv)),
           sum(wide$group == "PD" & !is.na(wide$ehi)))
)
flow <- bind_rows(tibble(step = "Excluded (QC failure, missing demographics)",
                         HC = NA, iRBD = length(EXCLUDE), PD = NA), flow)
save_tab(flow, "flow_counts")

# ----------------------------- TABLE 1 ---------------------------------------
worse_z <- function(d, dx, sin) {
  ifelse(d[[dx]] < d[[sin]], d[[paste0(dx, "_2")]], d[[paste0(sin, "_2")]])
}
better_z <- function(d, dx, sin) {
  ifelse(d[[dx]] < d[[sin]], d[[paste0(sin, "_2")]], d[[paste0(dx, "_2")]])
}

wide <- wide %>%
  mutate(
    dat_stri_more_z      = worse_z(., "datscan_stri_dx", "datscan_stri_sin"),
    dat_stri_less_z      = better_z(., "datscan_stri_dx", "datscan_stri_sin"),
    dat_put_more_z       = worse_z(., "datscan_put_dx", "datscan_put_sin"),
    dat_put_less_z       = better_z(., "datscan_put_dx", "datscan_put_sin"),
    dat_cau_more_z       = worse_z(., "datscan_cau_dx", "datscan_cau_sin"),
    dat_cau_less_z       = better_z(., "datscan_cau_dx", "datscan_cau_sin"),
    dat_ant_put_more_z   = worse_z(., "datscan_ant_put_dx", "datscan_put_ant_sin"),
    dat_ant_put_less_z   = better_z(., "datscan_ant_put_dx", "datscan_put_ant_sin"),
    dat_post_put_more_z  = worse_z(., "datscan_put_post_dx", "datscan_put_post_sin"),
    dat_post_put_less_z  = better_z(., "datscan_put_post_dx", "datscan_put_post_sin")
  )

fmt_opt <- function(x, d = 2) ifelse(all(is.na(x)), "", fmt_ms(x, d))

t1 <- wide %>%
  group_by(group) %>%
  summarise(
    n = n(),
    `Age, years` = fmt_ms(age, 1),
    `Sex, M/F` = paste0(sum(sex == "M", na.rm = TRUE), "/",
                        sum(sex == "F", na.rm = TRUE)),
    `TIV, ml` = fmt_opt(tiv, 1),
    `EHI score` = fmt_opt(ehi, 1),
    `MDS-UPDRS total` = fmt_opt(updrs_total, 1),
    `MDS-UPDRS III` = fmt_opt(updrs_iii, 1),
    `Tremor score` = fmt_opt(updrs_tremor, 1),
    `DAT Z striatum, more affected side` = fmt_opt(dat_stri_more_z, 2),
    `DAT Z striatum, less affected side` = fmt_opt(dat_stri_less_z, 2),
    `DAT Z putamen, more affected side` = fmt_opt(dat_put_more_z, 2),
    `DAT Z putamen, less affected side` = fmt_opt(dat_put_less_z, 2),
    `DAT Z caudate nucleus, more affected side` = fmt_opt(dat_cau_more_z, 2),
    `DAT Z caudate nucleus, less affected side` = fmt_opt(dat_cau_less_z, 2),
    `DAT Z anterior putamen, more affected side` = fmt_opt(dat_ant_put_more_z, 2),
    `DAT Z anterior putamen, less affected side` = fmt_opt(dat_ant_put_less_z, 2),
    `DAT Z posterior putamen, more affected side` = fmt_opt(dat_post_put_more_z, 2),
    `DAT Z posterior putamen, less affected side` = fmt_opt(dat_post_put_less_z, 2),
    `MRI-SPECT interval, days (median [range])` =
      ifelse(all(is.na(gap_days)), "",
             sprintf("%.0f [%.0f to %.0f]", median(gap_days, na.rm = TRUE),
                     min(gap_days, na.rm = TRUE), max(gap_days, na.rm = TRUE))),
    .groups = "drop"
  ) %>%
  mutate(across(everything(), as.character)) %>%
  pivot_longer(-group, names_to = "Characteristic") %>%
  pivot_wider(names_from = group, values_from = value)

kw_p <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  if (sum(ok) > 3 && dplyr::n_distinct(g[ok]) > 1) {
    kruskal.test(x[ok] ~ g[ok])$p.value
  } else {
    NA_real_
  }
}

p_age       <- summary(aov(age ~ group, data = wide))[[1]][["Pr(>F)"]][1]
p_sex       <- suppressWarnings(chisq.test(table(wide$group, wide$sex))$p.value)
p_tiv       <- if (sum(!is.na(wide$tiv)) > 3) summary(aov(tiv ~ group, data = wide))[[1]][["Pr(>F)"]][1] else NA_real_
p_ehi       <- kw_p(wide$ehi, wide$group)
p_updrs_tot <- kw_p(wide$updrs_total, wide$group)
p_updrs_iii <- kw_p(wide$updrs_iii, wide$group)
p_tremor    <- kw_p(wide$updrs_tremor, wide$group)

t1$p <- ""
t1$p[t1$Characteristic == "Age, years"]       <- fmt_p(p_age)
t1$p[t1$Characteristic == "Sex, M/F"]         <- fmt_p(p_sex)
t1$p[t1$Characteristic == "TIV, ml"]          <- fmt_p(p_tiv)
t1$p[t1$Characteristic == "EHI score"]        <- fmt_p(p_ehi)
t1$p[t1$Characteristic == "MDS-UPDRS total"]  <- fmt_p(p_updrs_tot)
t1$p[t1$Characteristic == "MDS-UPDRS III"]    <- fmt_p(p_updrs_iii)
t1$p[t1$Characteristic == "Tremor score"]     <- fmt_p(p_tremor)

save_tab(t1, "Table1_demographics")
logf("Age ANOVA p = ", fmt_p(p_age),
     "; sex chi2 p = ", fmt_p(p_sex),
     "; TIV ANOVA p = ", fmt_p(p_tiv),
     "; EHI KW p = ", fmt_p(p_ehi),
     "; UPDRS total KW p = ", fmt_p(p_updrs_tot),
     "; UPDRS III KW p = ", fmt_p(p_updrs_iii),
     "; tremor KW p = ", fmt_p(p_tremor))

# ----------------------------- GROUP MODELS ----------------------------------

group_model <- function(d, yvar, extra = NULL, log_y = FALSE) {
  rhs <- paste(c("group", "age", "sex", extra), collapse = " + ")
  out <- list()
  for (ref in c("HC", "iRBD")) {
    dd <- d %>%
      mutate(group = relevel(factor(group, levels = c("HC", "iRBD", "PD")),
                             ref = ref))
    if (log_y) dd$y <- log(dd[[yvar]]) else dd$y <- dd[[yvar]]
    m <- lm(as.formula(paste("y ~", rhs)), data = dd)
    ci <- confint(m)
    cf <- summary(m)$coefficients
    for (g in setdiff(c("iRBD", "PD"), ref)) {
      term <- paste0("group", g)
      out[[length(out) + 1]] <- tibble(
        contrast = paste(g, "vs", ref), est = cf[term, 1],
        lo = ci[term, 1], hi = ci[term, 2], p = cf[term, 4], n = nobs(m))
    }
    if (ref == "HC") {
      out[[length(out) + 1]] <- tibble(
        contrast = "male vs female", est = cf["sexM", 1],
        lo = ci["sexM", 1], hi = ci["sexM", 2], p = cf["sexM", 4], n = nobs(m))
      out[[length(out) + 1]] <- tibble(
        contrast = "age (per year)", est = cf["age", 1],
        lo = ci["age", 1], hi = ci["age", 2], p = cf["age", 4], n = nobs(m))
      if ("tiv" %in% extra && "tiv" %in% rownames(cf)) {
        out[[length(out) + 1]] <- tibble(
          contrast = "TIV (per mL)", est = cf["tiv", 1],
          lo = ci["tiv", 1], hi = ci["tiv", 2], p = cf["tiv", 4], n = nobs(m))
      }
    }
  }
  res <- bind_rows(out)
  if (log_y) {
    res <- res %>% mutate(across(c(est, lo, hi), ~ 100 * (exp(.x) - 1)))
  }
  res
}

gm <- list()
for (h in c("LH", "RH")) {
  dh <- long %>% filter(hemisphere == h)
  gm[[length(gm) + 1]] <- group_model(dh, "D2") %>%
    mutate(measure = "D2", model = "age + sex", hemisphere = h)
  gm[[length(gm) + 1]] <- group_model(dh, "D2", extra = "tiv") %>%
    mutate(measure = "D2", model = "age + sex + TIV", hemisphere = h)
  gm[[length(gm) + 1]] <- group_model(dh, "D2", extra = "log(n_nonzero)") %>%
    mutate(measure = "D2", model = "age + sex + log(retained voxels)",
           hemisphere = h)
  gm[[length(gm) + 1]] <- group_model(dh, "D2", extra = c("tiv", "log(n_nonzero)")) %>%
    mutate(measure = "D2", model = "age + sex + TIV + log(retained voxels)",
           hemisphere = h)
  gm[[length(gm) + 1]] <- group_model(dh, "n_nonzero_total", log_y = TRUE) %>%
    mutate(measure = "Tractogram extent (% difference)", model = "age + sex",
           hemisphere = h)
  gm[[length(gm) + 1]] <- group_model(dh, "n_nonzero_total", extra = "tiv", log_y = TRUE) %>%
    mutate(measure = "Tractogram extent (% difference)", model = "age + sex + TIV",
           hemisphere = h)
}
gm <- bind_rows(gm)

desc <- long %>%
  group_by(hemisphere, group) %>%
  summarise(D2 = fmt_ms(D2, 3),
            `Extent, x1000 voxels` = fmt_ms(n_nonzero_total / 1000, 1),
            `Retained voxels` = fmt_ms(n_nonzero, 0),
            .groups = "drop")
save_tab(desc, "Table2a_descriptives")

t2 <- gm %>%
  filter(!contrast %in% c("male vs female", "age (per year)") |
           model %in% c("age + sex", "age + sex + TIV")) %>%
  mutate(estimate = ifelse(grepl("Extent", measure),
                           sprintf("%+.1f%% (%.1f to %.1f)", est, lo, hi),
                           sprintf("%+.3f (%.3f to %.3f)", est, lo, hi)),
         p = fmt_p(p)) %>%
  select(measure, model, hemisphere, contrast, n, estimate, p)
save_tab(t2, "Table2b_group_models")

pt <- long %>%
  select(subject, hemisphere, D2, n_nonzero_total) %>%
  pivot_wider(names_from = hemisphere, values_from = c(D2, n_nonzero_total))

tt_d2 <- t.test(pt$D2_RH, pt$D2_LH, paired = TRUE)
tt_ex <- t.test(log(pt$n_nonzero_total_RH), log(pt$n_nonzero_total_LH),
                paired = TRUE)
logf("Hemisphere: D2 RH-LH = ", sprintf("%.3f", tt_d2$estimate),
     ", p = ", fmt_p(tt_d2$p.value), "; extent RH/LH = ",
     sprintf("%+.1f%%", 100 * (exp(tt_ex$estimate) - 1)),
     ", p = ", fmt_p(tt_ex$p.value))
logf("D2 vs retained voxels: rho = ",
     sprintf("%.2f", spear(long$D2, long$n_nonzero)$rho))
logf("D2 vs TIV: rho = ",
     sprintf("%.2f", spear(long$D2, long$tiv)$rho),
     ", p = ", fmt_p(spear(long$D2, long$tiv)$p))

# ----------------------------- FIGURE 3 --------------------------------------

bracket_df <- function(d, yvar, models, measure_name) {
  rng <- range(d[[yvar]], na.rm = TRUE)
  step <- diff(rng) * 0.08
  m <- models %>%
    filter(measure == measure_name, model == "age + sex + TIV",
           contrast %in% c("iRBD vs HC", "PD vs HC"))
  m %>%
    mutate(x1 = 1, x2 = ifelse(contrast == "iRBD vs HC", 2, 3),
           y = rng[2] + step * ifelse(contrast == "iRBD vs HC", 1, 2.2),
           label = ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p)))
}

panel_group <- function(d, yvar, ylab, measure_name, scale = 1) {
  d <- d %>% mutate(yy = .data[[yvar]] / scale)
  br <- bracket_df(d, "yy", gm, measure_name)
  ggplot(d, aes(group, yy)) +
    geom_boxplot(aes(colour = group), outlier.shape = NA, width = 0.55,
                 linewidth = 0.4) +
    geom_point(aes(colour = group),
               position = position_jitter(width = 0.15, seed = 1),
               size = 0.9, alpha = 0.7) +
    geom_segment(data = br, aes(x = x1, xend = x2, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = br, aes(x = (x1 + x2) / 2, y = y, label = label),
              inherit.aes = FALSE, vjust = -0.4, size = 2.6) +
    facet_wrap(~ hemisphere, labeller = as_labeller(
      c(LH = "Left hemisphere", RH = "Right hemisphere"))) +
    scale_colour_manual(values = GROUP_COLS) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    labs(x = NULL, y = ylab) +
    theme_paper()
}

fig3 <- panel_group(long, "D2", "Correlation dimension D2", "D2") +
  labs(caption = "p-values: linear models adjusted for age, sex, and TIV")
save_fig(fig3, "Fig3_group_D2_extent", 120, 80)

# ----------------------------- TABLE 3 + FIGURE 4 ----------------------------

pair_data <- function(d, dx, sin) {
  d %>%
    filter(!is.na(.data[[dx]]), !is.na(.data[[sin]]), !is.na(D2z_LH)) %>%
    mutate(worse_right = .data[[dx]] < .data[[sin]],
           dat_z       = ifelse(worse_right, .data[[paste0(dx, "_2")]],
                                .data[[paste0(sin, "_2")]]),
           dat_sbr     = ifelse(worse_right, .data[[dx]], .data[[sin]]),
           dat_z_mean  = (.data[[paste0(dx, "_2")]] + .data[[paste0(sin, "_2")]]) / 2,
           d2z         = ifelse(worse_right, D2z_RH, D2z_LH),
           d2z_x       = ifelse(worse_right, D2z_LH, D2z_RH),
           d2z_mean    = (D2z_LH + D2z_RH) / 2,
           nvox        = ifelse(worse_right, n_nonzero_RH, n_nonzero_LH))
}

corr_rows <- list()
scat <- list()
for (g in c("PD", "iRBD")) {
  for (i in seq_len(nrow(REG))) {
    pd_ <- pair_data(wide %>% filter(group == g), REG$dx[i], REG$sin[i])
    rr <- REG$region[i]
    corr_rows[[length(corr_rows) + 1]] <- bind_rows(
      spear(pd_$d2z, pd_$dat_z) %>%
        mutate(analysis = "Primary: same side, Z"),
      spear(pd_$d2z_x, pd_$dat_z) %>%
        mutate(analysis = "Control: D2 less affected vs DAT more affected"),
      spear(pd_$d2z_mean, pd_$dat_z_mean) %>%
        mutate(analysis = "Control: means of hemispheres"),
      pspear(pd_$d2z, pd_$dat_sbr, pd_["age"]) %>%
        mutate(analysis = "Sensitivity: SBR, adjusted for age"),
      pspear(pd_$d2z, pd_$dat_z, pd_["nvox"]) %>%
        mutate(analysis = "Sensitivity: adjusted for retained voxels"),
      pspear(pd_$d2z, pd_$dat_z, pd_["tiv"]) %>%
        mutate(analysis = "Sensitivity: adjusted for TIV")
    ) %>% mutate(group = g, region = rr)
    
    scat[[length(scat) + 1]] <- pd_ %>%
      transmute(subject, group = g, region = rr, d2z, dat_z)
  }
}

corr <- bind_rows(corr_rows) %>%
  group_by(group, analysis) %>%
  mutate(p_fdr = p.adjust(p, "BH")) %>%
  ungroup()

t3 <- corr %>%
  mutate(`rho (95% CI)` = ifelse(is.na(lo), sprintf("%.2f", rho),
                                 sprintf("%.2f (%.2f to %.2f)", rho, lo, hi)),
         p = fmt_p(p),
         `p (FDR)` = fmt_p(p_fdr)) %>%
  select(group, analysis, region, n, `rho (95% CI)`, p, `p (FDR)`) %>%
  arrange(desc(group), analysis, region)

save_tab(t3 %>% filter(analysis == "Primary: same side, Z"),
         "Table3_D2_DAT_primary")
save_tab(t3, "TableS2_D2_DAT_all_pairings")

prim <- corr %>% filter(analysis == "Primary: same side, Z")
for (k in seq_len(nrow(prim))) {
  logf(sprintf("D2-DAT %s %-17s n=%d rho=%.2f p=%s FDR=%s",
               prim$group[k], as.character(prim$region[k]),
               prim$n[k], prim$rho[k], fmt_p(prim$p[k]), fmt_p(prim$p_fdr[k])))
}

scat <- bind_rows(scat) %>%
  mutate(group = factor(group, levels = c("iRBD", "PD")))
lab4 <- prim %>%
  filter(group == "PD") %>%
  mutate(label = sprintf("PD: %s = %.2f, FDR %s", RHO, rho, p_lab(p_fdr)))

fig4 <- ggplot(scat, aes(dat_z, d2z)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_point(data = filter(scat, group == "iRBD"), colour = GROUP_COLS["iRBD"],
             shape = 1, size = 1.2, alpha = 0.8) +
  geom_point(data = filter(scat, group == "PD"), colour = GROUP_COLS["PD"],
             size = 1.3, alpha = 0.85) +
  geom_smooth(data = filter(scat, group == "PD"), method = "lm", formula = y ~ x,
              se = TRUE, colour = GROUP_COLS["PD"], fill = GROUP_COLS["PD"],
              alpha = 0.15, linewidth = 0.5) +
  geom_text(data = lab4, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.05, vjust = 1.4, size = 2.5, inherit.aes = FALSE) +
  facet_wrap(~ region, nrow = 2) +
  HEADROOM +
  labs(x = "DAT-SPECT Z-score, more affected side",
       y = "D2 (age-normalised Z), same hemisphere",
       caption = "Filled: PD (fit line); open: iRBD") +
  theme_paper()
save_fig(fig4, "Fig4_D2_vs_DAT", 180, 120)

# ----------------------------- TABLE 4 + FIGURE 6 (UPDRS) --------------------

pdw <- wide %>% filter(group == "PD")
stri <- pair_data(pdw, "datscan_stri_dx", "datscan_stri_sin")

t4 <- map_dfr(names(UPDRS_VARS), function(v) {
  a <- spear(stri$d2z, stri[[v]])
  b <- spear((pdw$D2z_LH + pdw$D2z_RH) / 2, pdw[[v]])
  dz <- spear(stri$dat_z, stri[[v]])
  tibble(`MDS-UPDRS` = UPDRS_VARS[[v]],
         `D2 more affected side` = sprintf("%.2f (p = %s, n = %d)",
                                           a$rho, fmt_p(a$p), a$n),
         `D2 mean of hemispheres` = sprintf("%.2f (p = %s, n = %d)",
                                            b$rho, fmt_p(b$p), b$n),
         `DAT Z striatum` = sprintf("%.2f (p = %s, n = %d)",
                                    dz$rho, fmt_p(dz$p), dz$n))
})
save_tab(t4, "Table4_UPDRS")

t4b <- map_dfr(seq_len(nrow(REG)), function(i) {
  pdd <- pair_data(pdw, REG$dx[i], REG$sin[i])
  map_dfr(names(UPDRS_VARS), function(v) {
    spear(pdd$dat_z, pdd[[v]]) %>%
      mutate(region = REG$region[i], updrs = UPDRS_VARS[[v]])
  })
}) %>% mutate(p_fdr = p.adjust(p, "BH"))

save_tab(t4b %>% mutate(across(c(rho, lo, hi), ~ round(.x, 2)),
                        p = fmt_p(p), p_fdr = fmt_p(p_fdr)),
         "TableS4_DAT_vs_UPDRS_all_regions")

u_long <- stri %>%
  select(subject, d2z, all_of(names(UPDRS_VARS))) %>%
  pivot_longer(all_of(names(UPDRS_VARS)), names_to = "score") %>%
  mutate(score = factor(unname(UPDRS_VARS[score]), levels = unname(UPDRS_VARS)))

lab6 <- u_long %>%
  group_by(score) %>%
  summarise(s = list(spear(d2z, value)), .groups = "drop") %>%
  mutate(label = map_chr(s, ~ sprintf("%s = %.2f, %s", RHO, .x$rho,
                                      p_lab(.x$p))))

fig6 <- ggplot(u_long, aes(value, d2z)) +
  geom_point(colour = GROUP_COLS["PD"], size = 1.2, alpha = 0.85) +
  geom_text(data = lab6, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.05, vjust = 1.4, size = 2.5, inherit.aes = FALSE) +
  facet_wrap(~ score, nrow = 1, scales = "free_x") +
  HEADROOM +
  labs(x = "MDS-UPDRS score", y = "D2 (Z), more affected side") +
  theme_paper()
save_fig(fig6, "Fig6_D2_vs_UPDRS", 180, 75)

# ----------------------------- FIGURE 5 (LATERALITY) -------------------------

lat <- pdw %>%
  filter(!is.na(datscan_stri_dx), !is.na(body_R)) %>%
  mutate(sbr_asym   = datscan_stri_sin - datscan_stri_dx, # left - right
         motor_asym = body_R - body_L,                    # right body - left body
         d2_asym    = D2_LH - D2_RH)                      # left - right

s_a <- spear(lat$sbr_asym, lat$motor_asym)
s_b <- spear(lat$sbr_asym, lat$d2_asym)
side_sbr <- ifelse(lat$datscan_stri_dx < lat$datscan_stri_sin, "R", "L")
side_body <- ifelse(lat$body_L > lat$body_R, "R",
                    ifelse(lat$body_R > lat$body_L, "L", NA))
conc <- sum(side_sbr == side_body, na.rm = TRUE)
nconc <- sum(!is.na(side_body))
logf(sprintf("Laterality: concordant %d/%d; SBR vs motor rho=%.2f p=%s; SBR vs D2 rho=%.2f p=%s",
             conc, nconc, s_a$rho, fmt_p(s_a$p), s_b$rho, fmt_p(s_b$p)))

lat_reg <- map_dfr(seq_len(nrow(REG)), function(i) {
  d <- pdw %>% filter(!is.na(.data[[REG$dx[i]]]), !is.na(body_R))
  sa <- d[[REG$sin[i]]] - d[[REG$dx[i]]]
  bind_rows(spear(sa, d$body_R - d$body_L) %>% mutate(pair = "SBR vs motor"),
            spear(sa, d$D2_LH - d$D2_RH) %>% mutate(pair = "SBR vs D2")) %>%
    mutate(region = REG$region[i])
})
save_tab(lat_reg %>% mutate(across(c(rho, lo, hi), ~ round(.x, 2)),
                            p = fmt_p(p)), "TableS5_laterality")

f5a <- ggplot(lat, aes(sbr_asym, motor_asym)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_point(colour = GROUP_COLS["PD"], size = 1.3, alpha = 0.85) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              linewidth = 0.5, se = TRUE, alpha = 0.15) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 2.6,
           label = sprintf("%s = %.2f, %s\nconcordant side %d/%d",
                           RHO, s_a$rho, p_lab(s_a$p), conc, nconc)) +
  HEADROOM +
  labs(x = "Striatal SBR asymmetry (left - right)",
       y = "Motor asymmetry (right - left hemibody)") +
  theme_paper()

f5b <- ggplot(lat, aes(sbr_asym, d2_asym)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey70") +
  geom_point(colour = GROUP_COLS["PD"], size = 1.3, alpha = 0.85) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black",
              linewidth = 0.5, se = TRUE, alpha = 0.15) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.4, size = 2.6,
           label = sprintf("%s = %.2f, %s", RHO, s_b$rho, p_lab(s_b$p))) +
  HEADROOM +
  labs(x = "Striatal SBR asymmetry (left - right)",
       y = "D2 asymmetry (left - right)") +
  theme_paper()

fig5 <- (f5a | f5b) + plot_annotation(tag_levels = "A")
save_fig(fig5, "Fig5_laterality", 180, 80)

# ----------------------------- EHI CORRELATIONS ------------------------------

if (sum(!is.na(wide$ehi)) >= 5) {
  ehi_work <- wide %>%
    mutate(
      D2_mean  = (D2_LH + D2_RH) / 2,
      D2_asym  = D2_LH - D2_RH,
      D2z_asym = D2z_LH - D2z_RH,
      ext_asym = ext_LH - ext_RH
    )
  
  ehi_vars <- c(
    D2_LH    = "D2 (left hemisphere)",
    D2_RH    = "D2 (right hemisphere)",
    D2_mean  = "D2 (mean of hemispheres)",
    D2_asym  = "D2 asymmetry (LH - RH)",
    D2z_LH   = "D2 age-normalised Z (LH)",
    D2z_RH   = "D2 age-normalised Z (RH)",
    D2z_asym = "D2 Z asymmetry (LH - RH)",
    ext_LH   = "Tractogram extent (LH)",
    ext_RH   = "Tractogram extent (RH)",
    ext_asym = "Tractogram extent asymmetry (LH - RH)"
  )
  
  ehi_groups <- list(
    All  = ehi_work,
    HC   = filter(ehi_work, group == "HC"),
    iRBD = filter(ehi_work, group == "iRBD"),
    PD   = filter(ehi_work, group == "PD")
  )
  
  ehi_res <- imap_dfr(ehi_groups, function(gdf, gname) {
    imap_dfr(ehi_vars, function(vlabel, vname) {
      spear(gdf$ehi, gdf[[vname]]) %>%
        mutate(group = gname, variable = vlabel)
    })
  }) %>%
    group_by(group) %>%
    mutate(p_fdr = p.adjust(p, method = "BH")) %>%
    ungroup()
  
  t_ehi <- ehi_res %>%
    mutate(
      `rho (95% CI)` = ifelse(is.na(lo), sprintf("%.2f", rho),
                              sprintf("%.2f (%.2f to %.2f)", rho, lo, hi)),
      p = fmt_p(p),
      `p (FDR)` = fmt_p(p_fdr)
    ) %>%
    select(group, variable, n, `rho (95% CI)`, p, `p (FDR)`)
  
  save_tab(t_ehi, "TableS6_EHI_correlations")
  
  logf("EHI correlations computed (saved TableS6_EHI_correlations.csv)")
  for (k in seq_len(nrow(ehi_res))) {
    if (!is.na(ehi_res$p[k]) && ehi_res$p[k] < 0.05) {
      logf(sprintf("  EHI %s | %-34s n=%d rho=%.2f p=%s FDR=%s",
                   ehi_res$group[k], ehi_res$variable[k],
                   ehi_res$n[k], ehi_res$rho[k],
                   fmt_p(ehi_res$p[k]), fmt_p(ehi_res$p_fdr[k])))
    }
  }
} else {
  logf("EHI correlations skipped: fewer than 5 non-missing EHI values")
}

# ----------------------------- SUPPLEMENT ------------------------------------

# Fig. S1: threshold sensitivity (std box set)
thr <- fd_all %>%
  filter(box == "std") %>%
  mutate(Threshold = factor(paste0(pct, "th"), levels = c("90th", "95th", "99th")))

if (n_distinct(thr$pct) > 1) {
  mk <- function(v, lab) {
    ggplot(thr, aes(Threshold, .data[[v]])) +
      geom_boxplot(outlier.size = 0.6, width = 0.6) +
      labs(x = "Percentile threshold", y = lab) +
      theme_paper()
  }
  figs1 <- (mk("R2", expression(R^2)) | mk("RMSE", "RMSE") |
              mk("n_nonzero", "Retained voxels")) +
    plot_annotation(tag_levels = "A")
  save_fig(figs1, "FigS1_threshold_sensitivity", 180, 65)
  
  s1 <- thr %>%
    group_by(Threshold) %>%
    summarise(R2 = fmt_ms(R2, 4), RMSE = fmt_ms(RMSE, 3),
              `Retained voxels` = fmt_ms(n_nonzero, 0), .groups = "drop")
  save_tab(s1, "TableS1a_threshold_fit")
}

# Table S1b: group models for all available threshold x box-set combinations
s1b <- fd_all %>%
  left_join(wide %>% select(subject, age, sex, tiv), by = "subject") %>%
  group_by(pct, box, hemisphere) %>%
  group_modify(~ bind_rows(
    group_model(.x, "D2") %>%
      filter(contrast %in% c("iRBD vs HC", "PD vs HC", "PD vs iRBD")) %>%
      mutate(model = "age + sex"),
    group_model(.x, "D2", extra = "tiv") %>%
      filter(contrast %in% c("iRBD vs HC", "PD vs HC", "PD vs iRBD")) %>%
      mutate(model = "age + sex + TIV")
  )) %>%
  ungroup() %>%
  mutate(estimate = sprintf("%+.3f (%.3f to %.3f)", est, lo, hi), p = fmt_p(p)) %>%
  select(threshold = pct, box_set = box, model, hemisphere, contrast, n, estimate, p)
save_tab(s1b, "TableS1b_group_models_by_threshold_boxset")

#Fig. S2: D2, R2 and RMSE across thresholds 50th-99th percentile
# (input: FD_threshold_sweep.csv from fd_threshold_sweep.py; skipped if absent)
f_sweep <- inpath("FD_threshold_sweep.csv")
if (file.exists(f_sweep)) {
  sw <- read_csv(f_sweep, show_col_types = FALSE) %>%
    mutate(subject = norm_id(subject)) %>%
    filter(!subject %in% EXCLUDE) %>%
    pivot_longer(c(D2, R2, RMSE), names_to = "metric") %>%
    group_by(metric, percentile) %>%
    summarise(m = mean(value), .groups = "drop") %>%
    group_by(metric) %>%
    # one shared axis: each mean curve scaled to its own range (min-max)
    mutate(m_norm = (m - min(m)) / (max(m) - min(m))) %>%
    ungroup() %>%
    mutate(metric = factor(metric, levels = c("D2", "R2", "RMSE"),
                           labels = c("D2", "R\u00b2", "RMSE")))
  logf("FigS2 absolute ranges: ",
       paste(sw %>% group_by(metric) %>%
               summarise(r = sprintf("%s %.4f-%.4f", as.character(first(metric)),
                                     m[percentile == min(percentile)],
                                     m[percentile == max(percentile)])) %>%
               pull(r), collapse = "; "))
  figs_sweep <- ggplot(sw, aes(percentile, m_norm, colour = metric)) +
    geom_vline(xintercept = PRIMARY_PCT, linetype = "dashed", linewidth = 0.3,
               colour = "grey40") +
    annotate("text", x = PRIMARY_PCT - 0.7, y = 1.04, label = "95th percentile",
             hjust = 1, size = 2.8, colour = "grey30") +
    geom_line(linewidth = 0.7) +
    scale_colour_manual(values = c("D2" = "#0072B2", "R\u00b2" = "#E69F00",
                                   "RMSE" = "#555555"), name = NULL) +
    scale_x_continuous(breaks = c(50, 60, 70, 80, 90, 95, 100)) +
    scale_y_continuous(breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0.03, 0.08))) +
    labs(x = "Percentile threshold", y = "Normalised value (min\u2013max)") +
    theme_paper() +
    theme(legend.position = c(0.02, 0.5), legend.justification = c(0, 0.5),
          legend.background = element_blank())
  save_fig(figs_sweep, "FigS2_threshold_sweep", 120, 80)
}

# Fig. S3: fit quality by group
fq <- long %>%
  select(subject, group, hemisphere, R2, RMSE) %>%
  pivot_longer(c(R2, RMSE), names_to = "metric")

figs3 <- ggplot(fq, aes(group, value, colour = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.4) +
  geom_point(position = position_jitter(width = 0.15, seed = 1),
             size = 0.8, alpha = 0.7) +
  facet_grid(metric ~ hemisphere, scales = "free_y", labeller = labeller(
    metric = c(R2 = "R\u00b2", RMSE = "RMSE"),
    hemisphere = c(LH = "Left hemisphere", RH = "Right hemisphere"))) +
  scale_colour_manual(values = GROUP_COLS) +
  labs(x = NULL, y = NULL) +
  theme_paper()
save_fig(figs3, "FigS3_fit_quality", 120, 100)

fq_p <- fq %>%
  group_by(metric, hemisphere) %>%
  summarise(p_kruskal = kruskal.test(value, group)$p.value, .groups = "drop")
save_tab(fq_p %>% mutate(p_kruskal = fmt_p(p_kruskal)), "TableS1c_fit_quality_tests")

# Table S3: MRI-SPECT interval per subject
save_tab(wide %>%
           filter(!is.na(gap_days)) %>%
           select(subject, group, mri_date, spect_date, gap_days) %>%
           arrange(desc(abs(gap_days))), "TableS3_MRI_SPECT_interval")

logf("MRI-SPECT interval: median ", median(abs(wide$gap_days), na.rm = TRUE),
     " days; > 30 days in ", sum(abs(wide$gap_days) > 30, na.rm = TRUE), " of ",
     sum(!is.na(wide$gap_days)))






check_pd <- map_dfr(seq_len(nrow(REG)), function(i) {
  dx  <- REG$dx[i];  sin <- REG$sin[i]
  dx_z <- paste0(dx, "_2"); sin_z <- paste0(sin, "_2")
  
  d <- wide %>% filter(group == "PD", !is.na(.data[[dx]]), !is.na(.data[[sin]]))
  
  tibble(
    Region = as.character(REG$region[i]),
    # Metoda A: horší strana podle Z-skóre dané oblasti (pmin / pmax)
    by_Z_more   = fmt_ms(pmin(d[[dx_z]], d[[sin_z]]), 2),
    by_Z_less   = fmt_ms(pmax(d[[dx_z]], d[[sin_z]]), 2),
    # Metoda B: horší strana určena fixně podle celkového striata (SBR)
    by_Stri_more = fmt_ms(ifelse(d$datscan_stri_dx < d$datscan_stri_sin, d[[dx_z]], d[[sin_z]]), 2),
    by_Stri_less = fmt_ms(ifelse(d$datscan_stri_dx < d$datscan_stri_sin, d[[sin_z]], d[[dx_z]]), 2)
  )
})

print(check_pd, n = Inf)
