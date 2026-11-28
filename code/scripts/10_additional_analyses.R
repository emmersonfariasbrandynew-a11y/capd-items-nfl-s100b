# 10_additional_analyses.R
# Additional descriptive and sensitivity analyses reported in the manuscript and Supplementary Material:
#   A01  Spearman correlation between NfL and S100B on days 1 and 5 and between their log changes (BCa CI).
#   A02  Distribution of FLACC scores, leave-one-out influence on FLACC-biomarker correlations, scatter plot.
#   A03  Number of children with a RASS score of -3 on each day.
#   A04-A07  Partial Spearman correlations adjusted separately for age (months), KDIGO stage, PRISM IV
#            (predicted risk of death, %) and duration of intravenous sedation (days): 4 total-score
#            correlations (BCa CI) and 16 between-marker differences (bootstrap-t CI), ranks recomputed in
#            each resample, no p values.
#   A08  Same 20 estimates after excluding, on each day, children with a RASS score of -3.
#   A09  Benjamini-Hochberg control across all 102 tests (sensitivity analysis to the family-wise plan).
#   A10-A12  Descriptive characteristics, comparison of included and comatose children (no tests), and
#            frequency of item scores.
# Requires the objects created by 00_setup.R and 00b_motor_deltarho.R and the outputs of scripts 01-09.
# Each output file is written once; existing files are kept, and covariate analyses are checkpointed per
# estimate, with fixed seeds, so that an interrupted run resumes with identical results.
# Part of the analysis code for the CAPD item-level NfL/S100B analysis (MIT License).

stopifnot(exists("CFG"), CFG$seed == 20260818, CFG$n_boot == 5000)
if (!exists("teste_delta_parcial")) source(file.path("scripts", "00b_motor_deltarho.R"))
suppressPackageStartupMessages({library(boot); library(ggplot2)})

D <- readRDS(file.path(DIR_OUT, "dados_artigo2.rds"))
VAR <- attr(D, "VAR"); ITENS_D1 <- attr(D, "ITENS_D1"); ITENS_D5 <- attr(D, "ITENS_D5")
ROTULO_ITEM <- attr(D, "ROTULO_ITEM")
A <- D[D$avaliavel_capd, ]; C <- D[!D$avaliavel_capd, ]
stopifnot(nrow(A) == 34, nrow(C) == 11)

needed <- c("idm", "KDIGO", "TSR", "SHOCTIP", "Pnm", "PRISMIV%", "PELOD2", "sedation time",
            "fentanyl EV dose", "morphinedose EV", "dceta EV", "dbenzo EV", "dprecedex", "Propofol dose")
missing_vars <- setdiff(needed, names(D))
if (length(missing_vars) > 0)
  stop("Variables required by 10_additional_analyses.R are absent from the dataset: ",
       paste(missing_vars, collapse = ", "), ". They are available under the restricted-access dataset.")

CK <- file.path(DIR_OUT, "checkpoint_additional"); dir.create(CK, showWarnings = FALSE)
done <- function(f) file.exists(file.path(DIR_OUT, f))
step <- function(key, expr) {
  f <- file.path(CK, paste0(key, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  r <- force(expr); saveRDS(r, f); r
}
boot_bca <- function(dat, estat, R = CFG$n_boot, seed = CFG$seed) {
  obs <- estat(dat, seq_len(nrow(dat))); set.seed(seed)
  bo <- boot::boot(dat, statistic = estat, R = R)
  ic <- c(NA, NA); tipo <- "BCa"
  ci <- try(boot::boot.ci(bo, type = "bca", conf = 0.95), silent = TRUE)
  if (!inherits(ci, "try-error") && !is.null(ci$bca)) ic <- ci$bca[4:5] else {
    cp <- try(boot::boot.ci(bo, type = "perc", conf = 0.95), silent = TRUE)
    if (!inherits(cp, "try-error")) { ic <- cp$percent[4:5]; tipo <- "percentile" }
  }
  if (all(is.na(ic))) tipo <- "unavailable"
  list(est = obs, ic_inf = ic[1], ic_sup = ic[2], tipo_ic = tipo, se = stats::sd(bo$t[, 1], na.rm = TRUE))
}
q <- function(x, d = 1) { x <- x[!is.na(x)]; if (!length(x)) "—" else
  sprintf(paste0("%.", d, "f [%.", d, "f–%.", d, "f]"), median(x), quantile(x, .25), quantile(x, .75)) }
qn <- function(x, d = 2) { x <- x[!is.na(x)]; if (!length(x)) "—" else
  sprintf(paste0("%.", d, "f [%.", d, "f–%.", d, "f] (n=%d)"), median(x), quantile(x, .25), quantile(x, .75), length(x)) }
nn <- function(cond, den = length(cond)) sprintf("%d/%d", sum(cond, na.rm = TRUE), den)
bio_var <- function(bio, m) if (bio == "NfL") (if (m == "D1") VAR$nfl_d1 else VAR$nfl_d5) else (if (m == "D1") VAR$s100b_d1 else VAR$s100b_d5)

## A01 Correlation between NfL and S100B
if (!done("A01_correlation_NfL_S100B.csv")) {
  dl_n <- log(A[[VAR$nfl_d5]]) - log(A[[VAR$nfl_d1]]); dl_s <- log(A[[VAR$s100b_d5]]) - log(A[[VAR$s100b_d1]])
  pairs <- list(list("Day 1", A[[VAR$nfl_d1]], A[[VAR$s100b_d1]]), list("Day 5", A[[VAR$nfl_d5]], A[[VAR$s100b_d5]]),
                list("Change, ln(day 5) - ln(day 1)", dl_n, dl_s))
  res <- do.call(rbind, lapply(pairs, function(p) {
    r <- boot_bca(data.frame(a = p[[2]], b = p[[3]]), function(d, i) sp(d$a[i], d$b[i]))
    data.frame(time_point = p[[1]], n = sum(complete.cases(p[[2]], p[[3]])), rho = r$est,
               ci_lower = r$ic_inf, ci_upper = r$ic_sup, ci_type = r$tipo_ic, se_boot = r$se)
  }))
  write.csv(res, file.path(DIR_OUT, "A01_correlation_NfL_S100B.csv"), row.names = FALSE)
}

## A02 FLACC distribution and leave-one-out influence
if (!done("A02_FLACC_leave_one_out.csv")) {
  freq <- do.call(rbind, lapply(c("D1", "D5"), function(m) {
    v <- A[[if (m == "D1") VAR$dor_d1 else VAR$dor_d5]]; tb <- table(factor(v, levels = 0:max(v)))
    data.frame(day = m, FLACC_score = names(tb), n = as.integer(tb))
  }))
  write.csv(freq, file.path(DIR_OUT, "A02_FLACC_frequency.csv"), row.names = FALSE)
  loo <- list(); pts <- list()
  for (m in c("D1", "D5")) for (bio in c("NfL", "S100B")) {
    fl <- A[[if (m == "D1") VAR$dor_d1 else VAR$dor_d5]]; bv <- A[[bio_var(bio, m)]]
    rl <- sapply(seq_along(fl), function(i) sp(fl[-i], bv[-i]))
    loo[[length(loo) + 1]] <- data.frame(day = m, biomarker = bio, n = length(fl), rho = sp(fl, bv),
      rho_loo_min = min(rl), rho_loo_max = max(rl), FLACC_levels = length(unique(fl)))
    pts[[length(pts) + 1]] <- data.frame(day = m, biomarker = bio, FLACC = fl, value = bv)
  }
  g <- ggplot(do.call(rbind, pts), aes(FLACC, value)) + geom_jitter(width = 0.12, height = 0, alpha = 0.7) +
    facet_grid(biomarker ~ day, scales = "free_y") + theme_bw() + labs(x = "FLACC score", y = "Plasma concentration (ng/mL)")
  ggsave(file.path(DIR_FIG, "FIG_A02_FLACC_scatter.png"), g, width = 7, height = 5.5, dpi = 300)
  write.csv(do.call(rbind, loo), file.path(DIR_OUT, "A02_FLACC_leave_one_out.csv"), row.names = FALSE)
}

## A03 RASS -3 counts
if (!done("A03_RASS_minus3_counts.csv")) {
  r <- data.frame(measure = c("RASS -3 on day 1", "RASS -3 on day 5", "RASS -3 on either day"),
    n = c(sum(A[[VAR$rass_d1]] == -3), sum(A[[VAR$rass_d5]] == -3), sum(A[[VAR$rass_d1]] == -3 | A[[VAR$rass_d5]] == -3)),
    N = nrow(A))
  write.csv(r, file.path(DIR_OUT, "A03_RASS_minus3_counts.csv"), row.names = FALSE)
}

## A04-A08 Sensitivity analyses: 4 total-score correlations and 16 between-marker differences
sens <- function(tag, file, data_for_day, partial = NULL) {
  if (done(file)) return(invisible())
  lin <- list()
  for (m in c("D1", "D5")) {
    S <- data_for_day(m); vcapd <- if (m == "D1") VAR$capd_d1 else VAR$capd_d5
    for (bio in c("NfL", "S100B")) {
      lin[[length(lin) + 1]] <- step(paste0(tag, "_H1_", m, "_", bio), {
        if (is.null(partial)) {
          dat <- data.frame(x = S[[vcapd]], y = S[[bio_var(bio, m)]])
          rs <- boot_bca(dat, function(d, i) sp(d$x[i], d$y[i]))
        } else {
          dat <- data.frame(x = S[[vcapd]], y = S[[bio_var(bio, m)]], z = S[[partial]])
          rs <- boot_bca(dat, function(d, i) sp_parcial(d$x[i], d$y[i], d$z[i]))
        }
        data.frame(layer = "total score", day = m, target = bio, n = nrow(dat), unadjusted = sp(dat$x, dat$y),
                   estimate = rs$est, ci_lower = rs$ic_inf, ci_upper = rs$ic_sup, se = rs$se, ci_type = rs$tipo_ic, status = "ok")
      })
    }
    its <- if (m == "D1") ITENS_D1 else ITENS_D5
    for (i in 1:8) {
      lin[[length(lin) + 1]] <- step(paste0(tag, "_H2_", m, "_Q", i), {
        r <- if (is.null(partial)) teste_delta_rho(S[[its[i]]], S[[bio_var("NfL", m)]], S[[bio_var("S100B", m)]], sobreposto = TRUE)
             else teste_delta_parcial(S[[its[i]]], S[[bio_var("NfL", m)]], S[[bio_var("S100B", m)]], S[[partial]])
        data.frame(layer = "item difference", day = m, target = paste0("Q", i, " ", ROTULO_ITEM[i]), n = r$n,
                   unadjusted = NA_real_, estimate = r$delta, ci_lower = r$ic_inf, ci_upper = r$ic_sup, se = r$se_obs,
                   ci_type = if (is.na(r$ic_inf)) "unavailable" else "bootstrap-t", status = r$estado)
      })
    }
  }
  write.csv(do.call(rbind, lin), file.path(DIR_OUT, file), row.names = FALSE)
}
all_children <- function(m) A
sens("age", "A04_adjusted_age.csv", all_children, partial = "idm")
sens("kdigo", "A05_adjusted_KDIGO.csv", all_children, partial = "KDIGO")
sens("prism", "A06_adjusted_PRISMIV.csv", all_children, partial = "PRISMIV%")
sens("sedation", "A07_adjusted_sedation_duration.csv", all_children, partial = "sedation time")
sens("rass", "A08_excluding_RASS_minus3.csv", function(m) A[A[[if (m == "D1") VAR$rass_d1 else VAR$rass_d5]] != -3, ])

## A09 Benjamini-Hochberg control across all 102 tests
if (!done("A09_global_BH_102_tests.csv")) {
  rd <- function(f) read.csv(file.path(DIR_OUT, f), stringsAsFactors = FALSE)
  H1 <- rd("T6_H1_numerico.csv"); H4 <- rd("T16_H4_numerico.csv"); H2 <- rd("T9_H2_numerico.csv")
  H4b <- rd("T15_H4b_numerico.csv"); H5 <- rd("T12_H5_numerico.csv")
  g <- rbind(
    data.frame(family = "H1", test = H1$Comparacao, p = H1$p_bruto, adjusted_within_family = H1$p_holm, method_family = "Holm"),
    data.frame(family = "H4", test = H4$Biomarcador, p = H4$p_bruto, adjusted_within_family = H4$p_holm, method_family = "Holm"),
    data.frame(family = "H2", test = paste(H2$Momento, H2$Item), p = H2$p_bootstrap_t, adjusted_within_family = H2$q_BH, method_family = "BH"),
    data.frame(family = "H4b", test = paste(H4b$Biomarcador, H4b$Item), p = H4b$p_bruto, adjusted_within_family = H4b$q_BH, method_family = "BH"),
    data.frame(family = "H5", test = paste(H5$Momento, H5$Biomarcador, H5$Item, H5$Comparador), p = H5$p_bootstrap_t, adjusted_within_family = H5$q_BH, method_family = "BH"))
  stopifnot(nrow(g) == 102, !anyNA(g$p))
  g$q_BH_global <- p.adjust(g$p, method = "BH", n = 102); g$q_global_below_0.10 <- g$q_BH_global < 0.10
  write.csv(g, file.path(DIR_OUT, "A09_global_BH_102_tests.csv"), row.names = FALSE)
  write.csv(aggregate(cbind(n_tests = 1, q_global_below_0.10) ~ family, data = g, FUN = sum),
            file.path(DIR_OUT, "A09_global_BH_summary.csv"), row.names = FALSE)
}

## A10-A12 Descriptive extractions (no tests)
if (!done("A12_item_score_frequency.csv")) {
  N <- nrow(A); ag <- A[["capd_anchor"]]
  shock <- c(`1` = "hypovolemic", `2` = "cardiogenic", `3` = "septic", `4` = "obstructive")
  drugs <- list(c("Fentanyl, µg/kg/h", "fentanyl use", "fentanyl EV dose"), c("Morphine, µg/kg/h", "morphine use", "morphinedose EV"),
                c("Ketamine, µg/kg/min", "cetamina", "dceta EV"), c("Midazolam, mg/kg/h", "benzo", "dbenzo EV"),
                c("Dexmedetomidine, µg/kg/h", "precedx", "dprecedex"), c("Propofol, mg/kg/h", "Propofol", "Propofol dose"))
  lin <- list(c("Age, months", q(A$idm)), c("Age 0-6 months", nn(ag == "0-6m", N)), c("Age >6-12 months", nn(ag == ">6-12m", N)),
              c("Age >12-24 months", nn(ag == ">12-24m", N)), c("Age >24 months", nn(ag == ">24m", N)),
              c("PRISM IV, predicted risk of death (%)", q(A[["PRISMIV%"]])), c("PELOD-2, points", q(A$PELOD2, 0)),
              c("Pneumonia", nn(A$Pnm == 1, N)), c("Pediatric acute respiratory distress syndrome", nn(A$sdra == 1, N)),
              c("Sepsis", nn(A$sepsis == 1, N)), c("Shock, any type", nn(A$SHOCK == 1, N)))
  for (k in names(shock)) lin[[length(lin) + 1]] <- c(paste("Shock,", shock[[k]]), nn(A$SHOCTIP == as.numeric(k), N))
  for (k in 0:3) lin[[length(lin) + 1]] <- c(paste("KDIGO stage", k), nn(A$KDIGO == k, N))
  lin <- c(lin, list(c("Kidney replacement therapy", nn(A$TSR == 1, N)), c("Duration of sedation, days", q(A[["sedation time"]])),
    c("RASS day 1", q(A[[VAR$rass_d1]], 0)), c("RASS day 5", q(A[[VAR$rass_d5]], 0)),
    c("WAT-1 day 1", q(A[[VAR$wat1_d1]], 0)), c("WAT-1 day 5", q(A[[VAR$wat1_d5]], 0)),
    c("WAT-1 >=3 day 1", nn(A[[VAR$wat1_d1]] >= 3, N)), c("WAT-1 >=3 day 5", nn(A[[VAR$wat1_d5]] >= 3, N)),
    c("WAT-1 >3 day 1", nn(A[[VAR$wat1_d1]] > 3, N)), c("WAT-1 >3 day 5", nn(A[[VAR$wat1_d5]] > 3, N)),
    c("FLACC day 1", q(A[[VAR$dor_d1]], 0)), c("FLACC day 5", q(A[[VAR$dor_d5]], 0))))
  for (d in drugs) { used <- A[[d[2]]] == 1
    lin[[length(lin) + 1]] <- c(paste(d[1], "- use"), nn(used, N))
    lin[[length(lin) + 1]] <- c(paste(d[1], "- dose among exposed"), q(A[[d[3]]][used], 2)) }
  write.csv(data.frame(variable = sapply(lin, `[`, 1), analytic_sample_n34 = sapply(lin, `[`, 2)),
            file.path(DIR_OUT, "A10_descriptives.csv"), row.names = FALSE)

  cmp <- function(X) { M <- nrow(X); n_agents <- rowSums(sapply(drugs, function(d) X[[d[2]]] == 1), na.rm = TRUE)
    out <- c(q(X$idm), nn(X$sexo == 1, M), q(X[["PRISMIV%"]]), q(X$PELOD2, 0), nn(X$sepsis == 1, M), nn(X$SHOCTIP == 3, M),
             sapply(0:3, function(k) nn(X$KDIGO == k, M)), nn(X$KDIGO >= 1, M), nn(X$TSR == 1, M), qn(X[["sedation time"]], 1))
    for (d in drugs) out <- c(out, nn(X[[d[2]]] == 1, M), qn(X[[d[3]]][X[[d[2]]] == 1]))
    c(out, qn(n_agents, 0), nn(X$obitooverall == 1, M)) }
  labels <- c("Age, months", "Sex code 1", "PRISM IV, %", "PELOD-2", "Sepsis", "Septic shock", paste("KDIGO stage", 0:3), "KDIGO stage >=1",
              "Kidney replacement therapy", "Duration of sedation, days",
              as.vector(rbind(paste(sapply(drugs, `[`, 1), "- use"), paste(sapply(drugs, `[`, 1), "- dose among exposed"))),
              "Number of sedative or analgesic agents", "In-hospital death")
  write.csv(data.frame(variable = labels, analytic_sample_n34 = cmp(A), comatose_days1_and_5_n11 = cmp(C)),
            file.path(DIR_OUT, "A11_included_vs_comatose.csv"), row.names = FALSE)

  fr <- do.call(rbind, lapply(c("D1", "D5"), function(m) { its <- if (m == "D1") ITENS_D1 else ITENS_D5
    do.call(rbind, lapply(1:8, function(i) { tb <- table(factor(A[[its[i]]], levels = 0:4))
      data.frame(day = m, item = paste0("Q", i), label = ROTULO_ITEM[i], t(as.integer(tb))) })) }))
  names(fr)[4:8] <- paste0("score_", 0:4)
  write.csv(fr, file.path(DIR_OUT, "A12_item_score_frequency.csv"), row.names = FALSE)
}
cat("Additional analyses completed\n")
