# Fractal Dimension Analysis


``` r
source("../scripts/make_figures_public.R")
```

------------------------------------------------------------------------

# Overview

This report accompanies the manuscript and summarizes the analytical
workflow, figures, and tables generated from the study dataset.

## Repository structure

``` text
scripts/           analysis scripts
data_files/        input data (not versioned)
output_files/      generated outputs
reports/           quarto reports
```

## Reproducibility

The main analysis script is:

``` r
source("../scripts/make_figures_public.R")
```

Patient-level data are not included in this repository.

# Cohort characteristics

## Demographics and clinical characteristics

<details>
<summary>Analysis code</summary>

> ``` r
> worse_z <- function(d, dx, sin) {
>   ifelse(d[[dx]] < d[[sin]], d[[paste0(dx, "_2")]], d[[paste0(sin, "_2")]])
> }
> better_z <- function(d, dx, sin) {
>   ifelse(d[[dx]] < d[[sin]], d[[paste0(sin, "_2")]], d[[paste0(dx, "_2")]])
> }
>
> wide <- wide %>%
>   mutate(
>     dat_stri_more_z      = worse_z(., "datscan_stri_dx", "datscan_stri_sin"),
>     dat_stri_less_z      = better_z(., "datscan_stri_dx", "datscan_stri_sin"),
>     dat_put_more_z       = worse_z(., "datscan_put_dx", "datscan_put_sin"),
>     dat_put_less_z       = better_z(., "datscan_put_dx", "datscan_put_sin"),
>     dat_cau_more_z       = worse_z(., "datscan_cau_dx", "datscan_cau_sin"),
>     dat_cau_less_z       = better_z(., "datscan_cau_dx", "datscan_cau_sin"),
>     dat_ant_put_more_z   = worse_z(., "datscan_ant_put_dx", "datscan_put_ant_sin"),
>     dat_ant_put_less_z   = better_z(., "datscan_ant_put_dx", "datscan_put_ant_sin"),
>     dat_post_put_more_z  = worse_z(., "datscan_put_post_dx", "datscan_put_post_sin"),
>     dat_post_put_less_z  = better_z(., "datscan_put_post_dx", "datscan_put_post_sin")
>   )
>
> fmt_opt <- function(x, d = 2) ifelse(all(is.na(x)), "", fmt_ms(x, d))
>
> t1 <- wide %>%
>   group_by(group) %>%
>   summarise(
>     n = n(),
>     `Age, years` = fmt_ms(age, 1),
>     `Sex, M/F` = paste0(sum(sex == "M", na.rm = TRUE), "/",
>                         sum(sex == "F", na.rm = TRUE)),
>     `TIV, ml` = fmt_opt(tiv, 1),
>     `EHI score` = fmt_opt(ehi, 1),
>     `MDS-UPDRS total` = fmt_opt(updrs_total, 1),
>     `MDS-UPDRS III` = fmt_opt(updrs_iii, 1),
>     `Tremor score` = fmt_opt(updrs_tremor, 1),
>     `DAT Z striatum, more affected side` = fmt_opt(dat_stri_more_z, 2),
>     `DAT Z striatum, less affected side` = fmt_opt(dat_stri_less_z, 2),
>     `DAT Z putamen, more affected side` = fmt_opt(dat_put_more_z, 2),
>     `DAT Z putamen, less affected side` = fmt_opt(dat_put_less_z, 2),
>     `DAT Z caudate nucleus, more affected side` = fmt_opt(dat_cau_more_z, 2),
>     `DAT Z caudate nucleus, less affected side` = fmt_opt(dat_cau_less_z, 2),
>     `DAT Z anterior putamen, more affected side` = fmt_opt(dat_ant_put_more_z, 2),
>     `DAT Z anterior putamen, less affected side` = fmt_opt(dat_ant_put_less_z, 2),
>     `DAT Z posterior putamen, more affected side` = fmt_opt(dat_post_put_more_z, 2),
>     `DAT Z posterior putamen, less affected side` = fmt_opt(dat_post_put_less_z, 2),
>     `MRI-SPECT interval, days (median [range])` =
>       ifelse(all(is.na(gap_days)), "",
>              sprintf("%.0f [%.0f to %.0f]", median(gap_days, na.rm = TRUE),
>                      min(gap_days, na.rm = TRUE), max(gap_days, na.rm = TRUE))),
>     .groups = "drop"
>   ) %>%
>   mutate(across(everything(), as.character)) %>%
>   pivot_longer(-group, names_to = "Characteristic") %>%
>   pivot_wider(names_from = group, values_from = value)
>
> kw_p <- function(x, g) {
>   ok <- !is.na(x) & !is.na(g)
>   if (sum(ok) > 3 && dplyr::n_distinct(g[ok]) > 1) {
>     kruskal.test(x[ok] ~ g[ok])$p.value
>   } else {
>     NA_real_
>   }
> }
>
> p_age       <- summary(aov(age ~ group, data = wide))[[1]][["Pr(>F)"]][1]
> p_sex       <- suppressWarnings(chisq.test(table(wide$group, wide$sex))$p.value)
> p_tiv       <- if (sum(!is.na(wide$tiv)) > 3) summary(aov(tiv ~ group, data = wide))[[1]][["Pr(>F)"]][1] else NA_real_
> p_ehi       <- kw_p(wide$ehi, wide$group)
> p_updrs_tot <- kw_p(wide$updrs_total, wide$group)
> p_updrs_iii <- kw_p(wide$updrs_iii, wide$group)
> p_tremor    <- kw_p(wide$updrs_tremor, wide$group)
>
> t1$p <- ""
> t1$p[t1$Characteristic == "Age, years"]       <- fmt_p(p_age)
> t1$p[t1$Characteristic == "Sex, M/F"]         <- fmt_p(p_sex)
> t1$p[t1$Characteristic == "TIV, ml"]          <- fmt_p(p_tiv)
> t1$p[t1$Characteristic == "EHI score"]        <- fmt_p(p_ehi)
> t1$p[t1$Characteristic == "MDS-UPDRS total"]  <- fmt_p(p_updrs_tot)
> t1$p[t1$Characteristic == "MDS-UPDRS III"]    <- fmt_p(p_updrs_iii)
> t1$p[t1$Characteristic == "Tremor score"]     <- fmt_p(p_tremor)
>
> save_tab(t1, "Table1_demographics")
> ```
</details>

    # A tibble: 19 × 5
       Characteristic                              HC             iRBD   PD    p    
       <chr>                                       <chr>          <chr>  <chr> <chr>
     1 n                                           48             26     49    <NA> 
     2 Age, years                                  57.1 ± 11.3    66.9 … 58.2… 0.001
     3 Sex, M/F                                    29/19          23/3   32/17 0.040
     4 TIV, ml                                     1478.9 ± 153.2 1551.… 1510… 0.175
     5 EHI score                                   84.3 ± 33.0    82.9 … 85.5… 0.970
     6 MDS-UPDRS total                             8.3 ± 5.4      18.3 … 40.7… < 0.…
     7 MDS-UPDRS III                               5.3 ± 3.9      10.0 … 28.3… < 0.…
     8 Tremor score                                1.4 ± 1.8      2.3 ±… 5.8 … < 0.…
     9 DAT Z striatum, more affected side          <NA>           -0.44… -2.7… <NA> 
    10 DAT Z striatum, less affected side          <NA>           -0.04… -2.0… <NA> 
    11 DAT Z putamen, more affected side           <NA>           -0.47… -3.1… <NA> 
    12 DAT Z putamen, less affected side           <NA>           -0.09… -2.4… <NA> 
    13 DAT Z caudate nucleus, more affected side   <NA>           -0.33… -1.8… <NA> 
    14 DAT Z caudate nucleus, less affected side   <NA>           0.05 … -1.1… <NA> 
    15 DAT Z anterior putamen, more affected side  <NA>           -0.48… -2.7… <NA> 
    16 DAT Z anterior putamen, less affected side  <NA>           0.05 … -2.0… <NA> 
    17 DAT Z posterior putamen, more affected side <NA>           -0.45… -3.5… <NA> 
    18 DAT Z posterior putamen, less affected side <NA>           -0.03… -2.7… <NA> 
    19 MRI-SPECT interval, days (median [range])   <NA>           -3 [-… -3 [… <NA> 

------------------------------------------------------------------------

# Group differences in fractal dimension

The figure below is generated by the analysis pipeline:
<details>

<summary>

Show analysis code
</summary>

``` r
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
```

</details>

![Figure 2](../output_files/figures/Fig3_group_D2_extent.png)

## Model estimates
<details>
<summary>

Show analysis code
</summary>

> ``` r
> group_model <- function(d, yvar, extra = NULL, log_y = FALSE) {
>   rhs <- paste(c("group", "age", "sex", extra), collapse = " + ")
>   out <- list()
>   for (ref in c("HC", "iRBD")) {
>     dd <- d %>%
>       mutate(group = relevel(factor(group, levels = c("HC", "iRBD", "PD")),
>                              ref = ref))
>     if (log_y) dd$y <- log(dd[[yvar]]) else dd$y <- dd[[yvar]]
>     m <- lm(as.formula(paste("y ~", rhs)), data = dd)
>     ci <- confint(m)
>     cf <- summary(m)$coefficients
>     for (g in setdiff(c("iRBD", "PD"), ref)) {
>       term <- paste0("group", g)
>       out[[length(out) + 1]] <- tibble(
>         contrast = paste(g, "vs", ref), est = cf[term, 1],
>         lo = ci[term, 1], hi = ci[term, 2], p = cf[term, 4], n = nobs(m))
>     }
>     if (ref == "HC") {
>       out[[length(out) + 1]] <- tibble(
>         contrast = "male vs female", est = cf["sexM", 1],
>         lo = ci["sexM", 1], hi = ci["sexM", 2], p = cf["sexM", 4], n = nobs(m))
>       out[[length(out) + 1]] <- tibble(
>         contrast = "age (per year)", est = cf["age", 1],
>         lo = ci["age", 1], hi = ci["age", 2], p = cf["age", 4], n = nobs(m))
>       if ("tiv" %in% extra && "tiv" %in% rownames(cf)) {
>         out[[length(out) + 1]] <- tibble(
>           contrast = "TIV (per mL)", est = cf["tiv", 1],
>           lo = ci["tiv", 1], hi = ci["tiv", 2], p = cf["tiv", 4], n = nobs(m))
>       }
>     }
>   }
>   res <- bind_rows(out)
>   if (log_y) {
>     res <- res %>% mutate(across(c(est, lo, hi), ~ 100 * (exp(.x) - 1)))
>   }
>   res
> }
>
> gm <- list()
> for (h in c("LH", "RH")) {
>   dh <- long %>% filter(hemisphere == h)
>   gm[[length(gm) + 1]] <- group_model(dh, "D2") %>%
>     mutate(measure = "D2", model = "age + sex", hemisphere = h)
>   gm[[length(gm) + 1]] <- group_model(dh, "D2", extra = "tiv") %>%
>     mutate(measure = "D2", model = "age + sex + TIV", hemisphere = h)
>   gm[[length(gm) + 1]] <- group_model(dh, "D2", extra = "log(n_nonzero)") %>%
>     mutate(measure = "D2", model = "age + sex + log(retained voxels)",
>            hemisphere = h)
>   gm[[length(gm) + 1]] <- group_model(dh, "D2", extra = c("tiv", "log(n_nonzero)")) %>%
>     mutate(measure = "D2", model = "age + sex + TIV + log(retained voxels)",
>            hemisphere = h)
>   gm[[length(gm) + 1]] <- group_model(dh, "n_nonzero_total", log_y = TRUE) %>%
>     mutate(measure = "Tractogram extent (% difference)", model = "age + sex",
>            hemisphere = h)
>   gm[[length(gm) + 1]] <- group_model(dh, "n_nonzero_total", extra = "tiv", log_y = TRUE) %>%
>     mutate(measure = "Tractogram extent (% difference)", model = "age + sex + TIV",
>            hemisphere = h)
> }
> gm <- bind_rows(gm)
>
> desc <- long %>%
>   group_by(hemisphere, group) %>%
>   summarise(D2 = fmt_ms(D2, 3),
>             `Extent, x1000 voxels` = fmt_ms(n_nonzero_total / 1000, 1),
>             `Retained voxels` = fmt_ms(n_nonzero, 0),
>             .groups = "drop")
> save_tab(desc, "Table2a_descriptives")
>
> t2 <- gm %>%
>   filter(!contrast %in% c("male vs female", "age (per year)") |
>            model %in% c("age + sex", "age + sex + TIV")) %>%
>   mutate(estimate = ifelse(grepl("Extent", measure),
>                            sprintf("%+.1f%% (%.1f to %.1f)", est, lo, hi),
>                            sprintf("%+.3f (%.3f to %.3f)", est, lo, hi)),
>          p = fmt_p(p)) %>%
>   select(measure, model, hemisphere, contrast, n, estimate, p)
> save_tab(t2, "Table2b_group_models")
> ```

</details>


    # A tibble: 58 × 7
       measure model           hemisphere contrast           n estimate        p    
       <chr>   <chr>           <chr>      <chr>          <dbl> <chr>           <chr>
     1 D2      age + sex       LH         iRBD vs HC       123 +0.011 (-0.024… 0.523
     2 D2      age + sex       LH         PD vs HC         123 +0.030 (0.003 … 0.030
     3 D2      age + sex       LH         male vs female   123 -0.026 (-0.052… 0.057
     4 D2      age + sex       LH         age (per year)   123 +0.000 (-0.001… 0.819
     5 D2      age + sex       LH         PD vs iRBD       123 +0.019 (-0.015… 0.277
     6 D2      age + sex + TIV LH         iRBD vs HC       122 +0.008 (-0.028… 0.672
     7 D2      age + sex + TIV LH         PD vs HC         122 +0.029 (0.002 … 0.035
     8 D2      age + sex + TIV LH         male vs female   122 -0.028 (-0.059… 0.080
     9 D2      age + sex + TIV LH         age (per year)   122 +0.000 (-0.001… 0.849
    10 D2      age + sex + TIV LH         TIV (per mL)     122 +0.000 (-0.000… 0.558
    # ℹ 48 more rows

# Association between D2 and DAT-SPECT

The figure below is generated by the analysis pipeline:
<details>

<summary>

Show analysis code
</summary>

``` r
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
```

</details>

![Figure 3. Association between D2 and
DAT-SPECT](../output_files/figures/Fig4_D2_vs_DAT.png)

## Correlation statistics

<details>

<summary>

Show analysis code
</summary>

>
> ``` r
> pair_data <- function(d, dx, sin) {
>   d %>%
>     filter(!is.na(.data[[dx]]), !is.na(.data[[sin]]), !is.na(D2z_LH)) %>%
>     mutate(worse_right = .data[[dx]] < .data[[sin]],
>            dat_z       = ifelse(worse_right, .data[[paste0(dx, "_2")]],
>                                 .data[[paste0(sin, "_2")]]),
>            dat_sbr     = ifelse(worse_right, .data[[dx]], .data[[sin]]),
>            dat_z_mean  = (.data[[paste0(dx, "_2")]] + .data[[paste0(sin, "_2")]]) / 2,
>            d2z         = ifelse(worse_right, D2z_RH, D2z_LH),
>            d2z_x       = ifelse(worse_right, D2z_LH, D2z_RH),
>            d2z_mean    = (D2z_LH + D2z_RH) / 2,
>            nvox        = ifelse(worse_right, n_nonzero_RH, n_nonzero_LH))
> }
>
> corr_rows <- list()
> scat <- list()
> for (g in c("PD", "iRBD")) {
>   for (i in seq_len(nrow(REG))) {
>     pd_ <- pair_data(wide %>% filter(group == g), REG$dx[i], REG$sin[i])
>     rr <- REG$region[i]
>     corr_rows[[length(corr_rows) + 1]] <- bind_rows(
>       spear(pd_$d2z, pd_$dat_z) %>%
>         mutate(analysis = "Primary: same side, Z"),
>       spear(pd_$d2z_x, pd_$dat_z) %>%
>         mutate(analysis = "Control: D2 less affected vs DAT more affected"),
>       spear(pd_$d2z_mean, pd_$dat_z_mean) %>%
>         mutate(analysis = "Control: means of hemispheres"),
>       pspear(pd_$d2z, pd_$dat_sbr, pd_["age"]) %>%
>         mutate(analysis = "Sensitivity: SBR, adjusted for age"),
>       pspear(pd_$d2z, pd_$dat_z, pd_["nvox"]) %>%
>         mutate(analysis = "Sensitivity: adjusted for retained voxels"),
>       pspear(pd_$d2z, pd_$dat_z, pd_["tiv"]) %>%
>         mutate(analysis = "Sensitivity: adjusted for TIV")
>     ) %>% mutate(group = g, region = rr)
>     
>     scat[[length(scat) + 1]] <- pd_ %>%
>       transmute(subject, group = g, region = rr, d2z, dat_z)
>   }
> }
>
> corr <- bind_rows(corr_rows) %>%
>   group_by(group, analysis) %>%
>   mutate(p_fdr = p.adjust(p, "BH")) %>%
>   ungroup()
>
> t3 <- corr %>%
>   mutate(`rho (95% CI)` = ifelse(is.na(lo), sprintf("%.2f", rho),
>                                  sprintf("%.2f (%.2f to %.2f)", rho, lo, hi)),
>          p = fmt_p(p),
>          `p (FDR)` = fmt_p(p_fdr)) %>%
>   select(group, analysis, region, n, `rho (95% CI)`, p, `p (FDR)`) %>%
>   arrange(desc(group), analysis, region)
> ```

</details>

    # A tibble: 10 × 7
       group analysis              region           n `rho (95% CI)`     p `p (FDR)`
       <chr> <chr>                 <chr>        <dbl> <chr>          <dbl>     <dbl>
     1 iRBD  Primary: same side, Z Striatum        26 -0.10 (-0.48 … 0.637     0.97 
     2 iRBD  Primary: same side, Z Caudate nuc…    26 -0.10 (-0.48 … 0.616     0.97 
     3 iRBD  Primary: same side, Z Putamen         26 0.01 (-0.39 t… 0.97      0.97 
     4 iRBD  Primary: same side, Z Anterior pu…    26 0.03 (-0.37 t… 0.877     0.97 
     5 iRBD  Primary: same side, Z Posterior p…    26 -0.18 (-0.54 … 0.386     0.97 
     6 PD    Primary: same side, Z Striatum        47 -0.36 (-0.60 … 0.012     0.02 
     7 PD    Primary: same side, Z Caudate nuc…    47 -0.42 (-0.64 … 0.003     0.009
     8 PD    Primary: same side, Z Putamen         47 -0.29 (-0.54 … 0.048     0.061
     9 PD    Primary: same side, Z Anterior pu…    38 -0.46 (-0.69 … 0.003     0.009
    10 PD    Primary: same side, Z Posterior p…    38 -0.26 (-0.54 … 0.118     0.118

# Laterality analyses

This section corresponds to Figure 4 of the manuscript.
<details>

<summary>

Show analysis code
</summary>

``` r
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
```

</details>

![Figure 4. Laterality
analyses](../output_files/figures/Fig5_laterality.png)

# Supplementary Material

## Figure S1. Threshold sensitivity

<details>

<summary>

Show analysis code
</summary>

``` r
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
```

</details>

![Figure S1](../output_files/figures/FigS1_threshold_sensitivity.png)

------------------------------------------------------------------------

## Figure S2

The underlying calculations were performed using the Python script:
`fd_threshold.py`.

<details>

<summary>

Show analysis code
</summary>

``` r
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
```

</details>

![Figure S2](../output_files/figures/FigS2_threshold_sweep.png)

------------------------------------------------------------------------

## Figure S3. Fit quality

<details>

<summary>

Show analysis code
</summary>

``` r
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
```

</details>

![Figure S3](../output_files/figures/FigS3_fit_quality.png)

# Session information

``` r
sessionInfo()
```

    R version 4.5.1 (2025-06-13 ucrt)
    Platform: x86_64-w64-mingw32/x64
    Running under: Windows 11 x64 (build 26300)

    Matrix products: default
      LAPACK version 3.12.1

    locale:
    [1] LC_COLLATE=Czech_Czechia.utf8  LC_CTYPE=Czech_Czechia.utf8   
    [3] LC_MONETARY=Czech_Czechia.utf8 LC_NUMERIC=C                  
    [5] LC_TIME=Czech_Czechia.utf8    

    time zone: Europe/Prague
    tzcode source: internal

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base     

    loaded via a namespace (and not attached):
     [1] crayon_1.5.3      vctrs_0.7.3       cli_3.6.5         knitr_1.50       
     [5] rlang_1.3.0       xfun_0.56         jsonlite_2.0.0    glue_1.8.0       
     [9] bit_4.6.0         htmltools_0.5.8.1 hms_1.1.3         rmarkdown_2.29   
    [13] evaluate_1.0.5    tibble_3.3.1      tzdb_0.5.0        fastmap_1.2.0    
    [17] yaml_2.3.10       lifecycle_1.0.5   compiler_4.5.1    pkgconfig_2.0.3  
    [21] rstudioapi_0.17.1 digest_0.6.37     R6_2.6.1          utf8_1.2.6       
    [25] tidyselect_1.2.1  readr_2.2.0       parallel_4.5.1    vroom_1.7.1      
    [29] pillar_1.11.0     magrittr_2.0.3    tools_4.5.1       bit64_4.6.0-1    
