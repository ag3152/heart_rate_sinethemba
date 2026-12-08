library(dplyr)
library(tidyr)
library(lavaan)
library(ggplot2)
library(jsonlite)



# DATA

data <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE,
                 na.strings = c("", "NA", "NaN"))
child_data <- read.csv(child_file_path, check.names = FALSE, stringsAsFactors = FALSE,
                       na.strings = c("", "NA", "NaN"))

stopifnot(!anyNA(data$ParticipantID), !anyNA(child_data$ParticipantID),
          !anyDuplicated(data$ParticipantID), !anyDuplicated(child_data$ParticipantID))

# Match symptom items by ParticipantID
child_data <- child_data[match(data$ParticipantID, child_data$ParticipantID), , drop = FALSE]
stopifnot(identical(as.character(data$ParticipantID), as.character(child_data$ParticipantID)))

phys_vars <- unlist(lapply(1:3, function(t) c(
  paste0("hr0_baseline_T", t), paste0("hr0_task_T", t),
  paste0("log_HFBpower_T", t), paste0("log_HFBpower_T", t, "_task"))))
ucla_vars <- paste0("UCLATQ_", 1:13, "_T1A")
required_vars <- c("ParticipantID", "child_age_T1A", "childsex_T1B", "TR_death_T1B",
                   "hosp_T1B", "int_inj_T1B", phys_vars, ucla_vars)
stopifnot(all(required_vars %in% names(data)))

numeric_vars <- c("child_age_T1A", "int_inj_T1B", phys_vars, ucla_vars)
data <- data %>% mutate(across(all_of(numeric_vars), as.numeric))
stopifnot(all(vapply(data[numeric_vars], function(x) all(is.finite(x) | is.na(x)), logical(1))))



## 1.1 PTSS scores

old_scores <- c("CPSStotal_prorated_nomiss_T1A", "CPSStotal_prorated_nomiss_T2A", "CPSS_total_T3")
score_audit <- list()

for (t in 1:3) {
  item_names <- paste0("CPSS_", 1:20, "_T", t, "A")
  stopifnot(all(item_names %in% names(child_data)))
  items <- child_data[item_names]
  items[] <- lapply(items, as.numeric)
  stopifnot(all(as.matrix(items) %in% c(0, 1, 2, 3, 4, NA)))

  n_items <- rowSums(!is.na(items))
  score <- rowMeans(items, na.rm = TRUE) * 20
  score[n_items == 0] <- NA_real_
  data[[paste0("CPSS_T", t)]] <- score
  data[[paste0("CPSS_items_T", t)]] <- n_items

  old_score <- as.numeric(data[[old_scores[t]]])
  score_audit[[t]] <- data.frame(
    wave = t, available = sum(!is.na(score)), partial = sum(n_items > 0 & n_items < 20),
    changed_overlapping = sum(abs(old_score - score) > 1e-4, na.rm = TRUE),
    newly_available = sum(is.na(old_score) & !is.na(score)),
    newly_missing = sum(!is.na(old_score) & is.na(score)))
}

score_audit <- bind_rows(score_audit)
print(score_audit)



## 1.2 Trauma severity, cumulative trauma and sex

# Was anyone killed in the incident?
data$death_bin <- case_when(
  grepl("^No", data$TR_death_T1B) ~ 0,
  grepl("^Yes", data$TR_death_T1B) ~ 1,
  TRUE ~ NA_real_)

# Hospital stay: less than two nights = 0; two or more nights = 1
data$hospital_bin <- case_when(
  grepl("^0|^5", data$hosp_T1B) ~ 0,
  grepl("^2|^8", data$hosp_T1B) ~ 1,
  TRUE ~ NA_real_)

# Trauma severity (0-3)
data$trauma_severity <- data$death_bin + data$hospital_bin + data$int_inj_T1B

# Female = 0, male = 1
data$childsex_recode <- case_when(
  grepl("^Female", data$childsex_T1B) ~ 0,
  grepl("^Male", data$childsex_T1B) ~ 1,
  TRUE ~ NA_real_)

# Number of prior event types; all 13 items required
ucla <- data[ucla_vars]
stopifnot(all(as.matrix(ucla) %in% c(0, 1, NA)))
data$cumulative_trauma <- ifelse(rowSums(is.na(ucla)) == 0, rowSums(ucla), NA_real_)



## 1.3 Reactivity scores

# Log task/rest ratio for both measures
for (t in 1:3) {
  rest_HR <- data[[paste0("hr0_baseline_T", t)]]
  task_HR <- data[[paste0("hr0_task_T", t)]]
  stopifnot(all(rest_HR > 0 | is.na(rest_HR)), all(task_HR > 0 | is.na(task_HR)))

  data[[paste0("HR_reactivity_T", t)]] <- log(task_HR) - log(rest_HR)
  data[[paste0("HRV_reactivity_T", t)]] <-
    data[[paste0("log_HFBpower_T", t, "_task")]] - data[[paste0("log_HFBpower_T", t)]]

  # Percentage alternatives for sensitivity analyses
  data[[paste0("HR_percentage_T", t)]] <- 100 * (task_HR - rest_HR) / rest_HR
  data[[paste0("HF_percentage_T", t)]] <- 100 * expm1(data[[paste0("HRV_reactivity_T", t)]])
}



## 1.4 Analytic samples and outliers

n_enrolled <- nrow(data)
data <- data %>%
  filter(!(is.na(hr0_baseline_T1) & is.na(hr0_baseline_T2) & is.na(hr0_baseline_T3)))
cat("Number excluded without ECG data:", n_enrolled - nrow(data), "\n")

# Original screening variables and +/-3 SD rule
vars_outliers <- c(paste0("CPSS_T", 1:3), phys_vars)
outlier_df <- data %>%
  mutate(across(all_of(vars_outliers),
                ~abs(.x - mean(.x, na.rm = TRUE)) > 3 * sd(.x, na.rm = TRUE),
                .names = "{.col}_is_outlier"))

outlier_participants <- outlier_df %>%
  mutate(any_outlier = if_any(ends_with("_is_outlier"), ~replace_na(.x, FALSE))) %>%
  filter(any_outlier)

outlier_details <- outlier_participants %>%
  select(ParticipantID, ends_with("_is_outlier")) %>%
  pivot_longer(-ParticipantID, names_to = "variable", values_to = "is_outlier") %>%
  filter(is_outlier) %>%
  mutate(variable = sub("_is_outlier$", "", variable)) %>%
  select(ParticipantID, variable)

outlier_ids <- unique(outlier_details$ParticipantID)
data$outlier <- data$ParticipantID %in% outlier_ids
data_no_outliers <- data %>% filter(!outlier)

cat("Full ECG cohort:", nrow(data), "\n")
cat("No-outlier cohort:", nrow(data_no_outliers), "\n")
print(outlier_details %>% count(ParticipantID, name = "n_outlier_vars"))



# DESCRIPTIVE STATISTICS

cat("Mean age:", round(mean(data$child_age_T1A, na.rm = TRUE), 2),
    "(SD =", round(sd(data$child_age_T1A, na.rm = TRUE), 2), ")\n")
print(table(factor(data$childsex_recode, levels = c(0, 1), labels = c("Female", "Male")),
            useNA = "ifany"))

vars_of_interest <- c(paste0("CPSS_T", 1:3), phys_vars,
                       paste0("HR_reactivity_T", 1:3), paste0("HRV_reactivity_T", 1:3))
summary_stats <- bind_rows(lapply(vars_of_interest, function(v) {
  x <- data[[v]]
  data.frame(variable = v, n = sum(!is.na(x)), mean = mean(x, na.rm = TRUE),
             sd = sd(x, na.rm = TRUE))
}))
print(summary_stats)

clinical_counts <- bind_rows(lapply(1:3, function(t) {
  x <- data[[paste0("CPSS_T", t)]]
  data.frame(wave = t, n = sum(!is.na(x)), above_cutoff = sum(x >= 31, na.rm = TRUE),
             percentage = 100 * mean(x >= 31, na.rm = TRUE))
}))
print(clinical_counts)

# Paired t-tests: task vs. rest
paired_tests <- bind_rows(lapply(c("HR", "HF"), function(measure) {
  bind_rows(lapply(1:3, function(t) {
    task <- if (measure == "HR") data[[paste0("hr0_task_T", t)]] else
      data[[paste0("log_HFBpower_T", t, "_task")]]
    rest <- if (measure == "HR") data[[paste0("hr0_baseline_T", t)]] else
      data[[paste0("log_HFBpower_T", t)]]
    test <- t.test(task, rest, paired = TRUE)
    n <- sum(complete.cases(task, rest))
    data.frame(measure = measure, wave = t, n = n, difference = unname(test$estimate),
               se = sd(task - rest, na.rm = TRUE) / sqrt(n), t = unname(test$statistic),
               df = unname(test$parameter), p = test$p.value,
               lower = test$conf.int[1], upper = test$conf.int[2])
  }))
}))
print(paired_tests)

write.csv(summary_stats, file.path(output_dir, "descriptives.csv"), row.names = FALSE)
write.csv(clinical_counts, file.path(output_dir, "clinical_counts.csv"), row.names = FALSE)
write.csv(paired_tests, file.path(output_dir, "paired_tests.csv"), row.names = FALSE)



# CORRELATIONS

vars <- c(paste0("CPSS_T", 1:3), paste0("hr0_baseline_T", 1:3),
           paste0("hr0_task_T", 1:3), paste0("HR_reactivity_T", 1:3),
           paste0("log_HFBpower_T", 1:3), paste0("log_HFBpower_T", 1:3, "_task"),
           paste0("HRV_reactivity_T", 1:3))
covars <- c("child_age_T1A", "childsex_recode", "trauma_severity")

# Spearman correlations between covariates and study variables
covariate_correlations <- bind_rows(lapply(covars, function(cov) {
  bind_rows(lapply(vars, function(v) {
    pair_data <- data_no_outliers[c(cov, v)]
    pair_data <- pair_data[complete.cases(pair_data), , drop = FALSE]
    test <- cor.test(pair_data[[1]], pair_data[[2]], method = "spearman", exact = FALSE)
    data.frame(covariate = cov, variable = v, n = nrow(pair_data),
               r = unname(test$estimate), p = test$p.value)
  }))
}))

# Partial Spearman correlations, using pairwise complete cases
n_vars <- length(vars)
pcor_mat <- pval_mat <- n_mat <- matrix(NA_real_, n_vars, n_vars, dimnames = list(vars, vars))
partial_correlations <- list()

for (i in seq_len(n_vars)) {
  for (j in seq_len(i - 1)) {
    pair_data <- data_no_outliers[c(vars[i], vars[j], covars)]
    pair_data <- pair_data[complete.cases(pair_data), , drop = FALSE]
    n <- nrow(pair_data)
    k <- length(covars)
    if (n <= k + 2) next

    # Rank within each pair before adjusting for covariates
    ranked <- as.data.frame(lapply(pair_data, rank, ties.method = "average"))
    X <- cbind(1, as.matrix(ranked[covars]))
    r <- cor(lm.fit(X, ranked[[1]])$residuals, lm.fit(X, ranked[[2]])$residuals)
    p <- 2 * pt(-abs(r * sqrt((n - k - 2) / (1 - r^2))), df = n - k - 2)

    pcor_mat[i, j] <- pcor_mat[j, i] <- r
    pval_mat[i, j] <- pval_mat[j, i] <- p
    n_mat[i, j] <- n_mat[j, i] <- n
    partial_correlations[[length(partial_correlations) + 1]] <-
      data.frame(a = vars[i], b = vars[j], n = n, r = r, p = p)
  }
}
partial_correlations <- bind_rows(partial_correlations)

format_cor <- function(r, p, n) {
  if (is.na(r)) return(NA_character_)
  stars <- ifelse(is.na(p), "", ifelse(p < .001, "***",
                  ifelse(p < .01, "**", ifelse(p < .05, "*", ""))))
  paste0(sprintf("%.2f", r), stars, " [", n, "]")
}

pcor_table <- matrix(NA_character_, n_vars, n_vars, dimnames = list(vars, vars))
for (i in seq_len(n_vars)) {
  for (j in seq_len(n_vars)) {
    pcor_table[i, j] <- if (i == j) "—" else format_cor(pcor_mat[i, j], pval_mat[i, j], n_mat[i, j])
  }
}

print(pcor_table)
write.csv(data.frame(Variable = vars, pcor_table, check.names = FALSE),
          file.path(output_dir, "Partial_Correlations_Table.csv"), row.names = FALSE)
write.csv(partial_correlations, file.path(output_dir, "partial_spearman.csv"), row.names = FALSE)
write.csv(covariate_correlations, file.path(output_dir, "covariate_spearman.csv"), row.names = FALSE)



# STANDARDISATION

# One full-cohort mean and SD per repeated measure, used at every wave
mu_HR <- mean(unlist(data[paste0("HR_reactivity_T", 1:3)]), na.rm = TRUE)
sd_HR <- sd(unlist(data[paste0("HR_reactivity_T", 1:3)]), na.rm = TRUE)
mu_HRV <- mean(unlist(data[paste0("HRV_reactivity_T", 1:3)]), na.rm = TRUE)
sd_HRV <- sd(unlist(data[paste0("HRV_reactivity_T", 1:3)]), na.rm = TRUE)
mu_CPSS <- mean(unlist(data[paste0("CPSS_T", 1:3)]), na.rm = TRUE)
sd_CPSS <- sd(unlist(data[paste0("CPSS_T", 1:3)]), na.rm = TRUE)

scaling <- list(ptss = list(mean = mu_CPSS, sd = sd_CPSS),
                hr = list(mean = mu_HR, sd = sd_HR), hf = list(mean = mu_HRV, sd = sd_HRV))

for (t in 1:3) {
  data[[paste0("CPSS_T", t, "_z")]] <- (data[[paste0("CPSS_T", t)]] - mu_CPSS) / sd_CPSS
  data[[paste0("HR_reactivity_T", t, "_z")]] <- (data[[paste0("HR_reactivity_T", t)]] - mu_HR) / sd_HR
  data[[paste0("HRV_reactivity_T", t, "_z")]] <- (data[[paste0("HRV_reactivity_T", t)]] - mu_HRV) / sd_HRV
}

for (pair in list(c("child_age_T1A", "child_age_T1A_z"),
                  c("trauma_severity", "trauma_severity_z"),
                  c("cumulative_trauma", "cumulative_trauma_z"))) {
  x <- data[[pair[1]]]
  scaling[[pair[1]]] <- list(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
  data[[pair[2]]] <- (x - scaling[[pair[1]]]$mean) / scaling[[pair[1]]]$sd
}

for (measure in c("HR_percentage", "HF_percentage")) {
  x <- unlist(data[paste0(measure, "_T", 1:3)])
  key <- if (measure == "HR_percentage") "hrpct" else "hfpct"
  scaling[[key]] <- list(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
  for (t in 1:3) {
    data[[paste0(measure, "_T", t, "_z")]] <-
      (data[[paste0(measure, "_T", t)]] - scaling[[key]]$mean) / scaling[[key]]$sd
  }
}

# Take the reduced sample after scaling; do not standardise its waves again
data_no_outliers <- data %>% filter(!outlier)

data_lavaan <- data %>%
  transmute(ParticipantID, outlier,
            ptss1 = CPSS_T1_z, ptss2 = CPSS_T2_z, ptss3 = CPSS_T3_z,
            hr1 = HR_reactivity_T1_z, hr2 = HR_reactivity_T2_z, hr3 = HR_reactivity_T3_z,
            hf1 = HRV_reactivity_T1_z, hf2 = HRV_reactivity_T2_z, hf3 = HRV_reactivity_T3_z,
            hr1_c = HR_reactivity_T1_z, hf1_c = HRV_reactivity_T1_z, ptss1_c = CPSS_T1_z,
            age_c = child_age_T1A_z, sex = childsex_recode,
            severity_c = trauma_severity_z, cumulative_c = cumulative_trauma_z)
data_lavaan_no_out <- data_lavaan %>% filter(!outlier)

basecov <- c("age_c", "sex", "severity_c")
allcov <- c(basecov, "cumulative_c")



# MISSINGNESS

missingness_results <- list()
for (v in c(paste0("CPSS_T", 1:3), paste0("hr0_baseline_T", 1:3))) {
  missing_data <- data_lavaan
  missing_data$missing <- as.numeric(is.na(data[[v]]))
  if (length(unique(missing_data$missing)) < 2) next
  fit_missing <- glm(missing ~ age_c + sex + severity_c, data = missing_data, family = binomial())
  estimates <- coef(summary(fit_missing))
  missingness_results[[v]] <- data.frame(
    variable = v, predictor = rownames(estimates)[-1], b = estimates[-1, 1],
    se = estimates[-1, 2], p = estimates[-1, 4], n = nobs(fit_missing))
}
missingness_results <- bind_rows(missingness_results)
print(missingness_results)
write.csv(missingness_results, file.path(output_dir, "missingness.csv"), row.names = FALSE)



# LGCMs


## Model estimation and parameter reporting

fit_results <- list()
fits <- list()

fit_one <- function(name, dat, measure, covars = character(), distal = FALSE,
                    baseline = FALSE, free_loading = FALSE) {
  dd <- dat
  workscale <- 10
  for (t in 1:3) dd[[paste0("Y", t)]] <- dd[[paste0(measure, t)]] * workscale

  predictors <- covars
  if (distal) {
    dd$PTSS3 <- dd$ptss3
    predictors <- c(covars, if (baseline) "ptss1_c")
  }
  keep <- if (length(predictors)) complete.cases(dd[predictors]) else rep(TRUE, nrow(dd))
  dd <- dd[keep, , drop = FALSE]

  model_linear <- '
    i =~ 1*Y1 + 1*Y2 + 1*Y3
    s =~ 0*Y1 + 2*Y2 + 5*Y3

    i ~ 1
    s ~ 1
    i ~~ i
    s ~~ s
    i ~~ s

    Y1 ~ 0*1
    Y2 ~ 0*1
    Y3 ~ 0*1
    Y1 ~~ Y1
    Y2 ~~ Y2
    Y3 ~~ Y3
  '
  if (free_loading) {
    model_linear <- sub("s =~ 0*Y1 + 2*Y2 + 5*Y3",
                         "s =~ 0*Y1 + l2*Y2 + 1*Y3", model_linear, fixed = TRUE)
  }
  if (length(covars)) {
    model_linear <- paste(model_linear,
                           paste("i ~", paste(covars, collapse = " + ")),
                           paste("s ~", paste(covars, collapse = " + ")), sep = "\n")
  }
  if (distal) {
    model_linear <- paste(model_linear,
                           paste("PTSS3 ~ i + s +", paste(predictors, collapse = " + ")),
                           "PTSS3 ~ 1", "PTSS3 ~~ PTSS3", sep = "\n")
  }

  # Starting values only; variances remain freely estimated
  yy <- dd[paste0("Y", 1:3)]
  cc <- cov(yy, use = "pairwise.complete.obs")
  bb <- (cc[1, 3] - cc[1, 2]) / 3
  aa <- cc[1, 2] - 2 * bb
  ss <- (cc[2, 3] - aa - 7 * bb) / 10
  aa <- max(aa, .05 * cc[1, 1])
  ss <- max(ss, .001 * mean(diag(cc)))
  bb <- max(min(bb, .8 * sqrt(aa * ss)), -.8 * sqrt(aa * ss))
  time <- c(0, 2, 5)
  rr <- pmax(diag(cc) - (aa + 2 * time * bb + time^2 * ss), .05 * diag(cc))
  mu <- coef(lm(colMeans(yy, na.rm = TRUE) ~ time))
  starts <- c(sprintf("i ~~ start(%.10f)*i", aa), sprintf("s ~~ start(%.10f)*s", ss),
              sprintf("i ~~ start(%.10f)*s", bb), sprintf("i ~ start(%.10f)*1", mu[1]),
              sprintf("s ~ start(%.10f)*1", mu[2]))
  for (j in 1:3) starts <- c(starts, sprintf("Y%d ~~ start(%.10f)*Y%d", j, rr[j], j))
  lines <- trimws(strsplit(model_linear, "\n", fixed = TRUE)[[1]])
  lines <- lines[nzchar(lines) & !grepl("^(i ~~ i|s ~~ s|i ~~ s|i ~ 1|s ~ 1|Y[123] ~~ Y[123])$", lines)]
  syntax <- paste(c(lines, starts), collapse = "\n")

  warnings <- character()
  estimate_model <- function(optim_method) {
    tryCatch(withCallingHandlers(
      growth(syntax, data = dd, missing = "fiml", estimator = "MLR", fixed.x = TRUE,
             optim.method = optim_method,
             control = if (optim_method == "BFGS") list(iter.max = 3000) else list()),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) e)
  }
  fit <- estimate_model("nlminb")
  if (!inherits(fit, "error") && !lavInspect(fit, "converged")) {
    warnings <- c(warnings, "NLMINB did not converge; refitted the same model with BFGS.")
    fit <- estimate_model("BFGS")
  }
  if (!inherits(fit, "error") && !lavInspect(fit, "converged")) {
    fit <- simpleError("Both optimisers failed to converge")
  }
  if (inherits(fit, "error")) {
    fit_results[[name]] <<- list(error = conditionMessage(fit), syntax = syntax, warnings = warnings)
    return(invisible(NULL))
  }

  pe <- parameterEstimates(fit, standardized = TRUE, ci = TRUE)
  pe <- pe[, setdiff(names(pe), c("std.lv", "std.nox")), drop = FALSE]
  fm <- fitMeasures(fit)

  # Reverse the internal x10 scaling; reported b, SE and CI use common-z units
  units <- function(v) ifelse(v %in% c("i", "s", "Y1", "Y2", "Y3"), workscale, 1)
  multiplier <- rep(1, nrow(pe))
  multiplier[pe$op == "~"] <- units(pe$rhs[pe$op == "~"]) / units(pe$lhs[pe$op == "~"])
  multiplier[pe$op == "~1"] <- 1 / units(pe$lhs[pe$op == "~1"])
  multiplier[pe$op == "~~"] <- 1 / (units(pe$lhs[pe$op == "~~"]) * units(pe$rhs[pe$op == "~~"]))
  for (v in c("est", "se", "ci.lower", "ci.upper")) pe[[v]] <- pe[[v]] * multiplier

  theta <- lavInspect(fit, "theta")
  psi <- lavInspect(fit, "est")$psi
  lv <- lavInspect(fit, "cov.lv")
  vv <- vcov(fit)
  diagnostics <- list(
    converged = lavInspect(fit, "converged"),
    min_theta = min(diag(theta)[1:3]) / workscale^2,
    distal_residual = if (distal) theta["PTSS3", "PTSS3"] else NA_real_,
    min_lv_eigen = min(eigen(lv, symmetric = TRUE)$values),
    min_residual_lv_eigen = min(eigen(psi[c("i", "s"), c("i", "s")], symmetric = TRUE)$values) / workscale^2,
    max_gradient = max(abs(lavInspect(fit, "gradient"))),
    min_parameter_vcov_eigen = if (is.null(vv) || anyNA(vv)) NA_real_ else
      min(eigen(vv, symmetric = TRUE)$values))
  diagnostics$admissible <- isTRUE(diagnostics$converged) &&
    is.finite(diagnostics$min_theta) && diagnostics$min_theta >= -1e-6 &&
    diagnostics$min_residual_lv_eigen >= -1e-6 && all(is.finite(pe$se)) &&
    is.finite(diagnostics$min_parameter_vcov_eigen) && diagnostics$min_parameter_vcov_eigen >= -1e-6 &&
    (!distal || (is.finite(diagnostics$distal_residual) && diagnostics$distal_residual >= -1e-6))

  fit_results[[name]] <<- list(n = lavInspect(fit, "nobs"), workscale = workscale,
                               pe = pe, fit = as.list(fm), diagnostics = diagnostics,
                               warnings = warnings, syntax = syntax,
                               r2 = as.list(lavInspect(fit, "r2")))
  fits[[name]] <<- fit
  invisible(fit)
}



## 1. PTSS LGCM

for (sample in c("full", "no_outliers")) {
  dat <- if (sample == "full") data_lavaan else data_lavaan_no_out
  fit_one(paste0(sample, "_ptss_unconditional"), dat, "ptss")
  fit_one(paste0(sample, "_ptss_T1_predictors"), dat, "ptss", c("hr1_c", "hf1_c", allcov))
}



## 2. HR LGCM and six-month PTSS

for (sample in c("full", "no_outliers")) {
  dat <- if (sample == "full") data_lavaan else data_lavaan_no_out
  fit_one(paste0(sample, "_hr_adjusted"), dat, "hr", allcov)
  fit_one(paste0(sample, "_hr_distal"), dat, "hr", allcov, distal = TRUE)
}



## 3. HF-HRV LGCM and six-month PTSS

for (sample in c("full", "no_outliers")) {
  dat <- if (sample == "full") data_lavaan else data_lavaan_no_out
  fit_one(paste0(sample, "_hf_adjusted"), dat, "hf", allcov)
  fit_one(paste0(sample, "_hf_distal"), dat, "hf", allcov, distal = TRUE)
}



# SENSITIVITY ANALYSES


## Cumulative trauma and baseline PTSS

for (sample in c("full", "no_outliers")) {
  dat <- if (sample == "full") data_lavaan else data_lavaan_no_out
  fit_one(paste0(sample, "_ptss_T1_predictors_base"), dat, "ptss", c("hr1_c", "hf1_c", basecov))
  for (measure in c("hr", "hf")) {
    fit_one(paste(sample, measure, "distal_base", sep = "_"), dat, measure, basecov, distal = TRUE)
    fit_one(paste(sample, measure, "distal_baseline_adjusted", sep = "_"),
             dat, measure, allcov, distal = TRUE, baseline = TRUE)
  }
}



## Free second-wave loading

# Endpoint loadings 0 and 1: slope represents total T1-T3 change
for (sample in c("full", "no_outliers")) {
  dat <- if (sample == "full") data_lavaan else data_lavaan_no_out
  fit_one(paste0(sample, "_ptss_latent_basis"), dat, "ptss", free_loading = TRUE)
  fit_one(paste0(sample, "_ptss_T1_predictors_latent_basis"),
           dat, "ptss", c("hr1_c", "hf1_c", allcov), free_loading = TRUE)
}



## Symptom-item completion

# Keep the primary outlier exclusions and scaling constants
for (min_items in c(16, 20)) {
  dd <- data_lavaan
  for (t in 1:3) {
    dd[[paste0("ptss", t)]][data[[paste0("CPSS_items_T", t)]] < min_items] <- NA_real_
  }
  dd$ptss1_c <- dd$ptss1
  fit_one(paste0("no_outliers_ptss_min", min_items), dd[!dd$outlier, ],
           "ptss", c("hr1_c", "hf1_c", allcov))
}



## HR percentage change

hr_percentage <- data_lavaan
for (t in 1:3) hr_percentage[[paste0("hr", t)]] <- data[[paste0("HR_percentage_T", t, "_z")]]
hr_percentage$hr1_c <- hr_percentage$hr1

for (sample in c("full", "no_outliers")) {
  dd <- if (sample == "full") hr_percentage else hr_percentage[!hr_percentage$outlier, ]
  fit_one(paste0(sample, "_HR_percentage_ptss"), dd, "ptss", c("hr1_c", "hf1_c", allcov))
  fit_one(paste0(sample, "_HR_percentage_growth"), dd, "hr", allcov)
  fit_one(paste0(sample, "_HR_percentage_distal"), dd, "hr", allcov, distal = TRUE)
}



## HF-HRV calculation checks

# Percentage change in original HF power
hf_percentage <- data_lavaan
for (t in 1:3) hf_percentage[[paste0("hf", t)]] <- data[[paste0("HF_percentage_T", t, "_z")]]
hf_percentage$hf1_c <- hf_percentage$hf1
dd <- hf_percentage[!hf_percentage$outlier, ]
fit_one("no_outliers_original_power_pct_ptss", dd, "ptss", c("hr1_c", "hf1_c", allcov))
fit_one("no_outliers_original_power_pct_growth", dd, "hf", allcov)
fit_one("no_outliers_original_power_pct_distal", dd, "hf", allcov, distal = TRUE)

# Historical percentage of logged values: comparison only, not percentage HF power
legacy_hf <- data_lavaan
legacy_values <- lapply(1:3, function(t) {
  100 * data[[paste0("HRV_reactivity_T", t)]] / data[[paste0("log_HFBpower_T", t)]]
})
x <- unlist(legacy_values)
stopifnot(all(is.finite(x) | is.na(x)))
legacy_hf_scaling <- list(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
for (t in 1:3) {
  legacy_hf[[paste0("hf", t)]] <- (legacy_values[[t]] - legacy_hf_scaling$mean) / legacy_hf_scaling$sd
}
legacy_hf$hf1_c <- legacy_hf$hf1
dd <- legacy_hf[!legacy_hf$outlier, ]
fit_one("no_outliers_legacy_percent_logs_distal", dd, "hf", allcov, distal = TRUE)
fit_one("no_outliers_legacy_percent_logs_ptss", dd, "ptss", c("hr1_c", "hf1_c", allcov))



# TRAJECTORIES IN UNSTANDARDISED UNITS

trajectory_means <- list()

for (name in c("full_ptss_T1_predictors", "no_outliers_ptss_T1_predictors",
                "full_hr_adjusted", "no_outliers_hr_adjusted",
                "full_hf_adjusted", "no_outliers_hf_adjusted")) {
  x <- fit_results[[name]]
  if (!isTRUE(x$diagnostics$admissible)) stop("Cannot plot inadmissible model: ", name)
  fit <- fits[[name]]
  measure <- if (grepl("_ptss_", name)) "ptss" else if (grepl("_hr_", name)) "hr" else "hf"
  dat <- if (startsWith(name, "full_")) data_lavaan else data_lavaan_no_out
  covars <- if (measure == "ptss") c("hr1_c", "hf1_c", allcov) else allcov
  dd <- dat[complete.cases(dat[covars]), , drop = FALSE]
  stopifnot(nrow(dd) == x$n)

  par <- coef(fit)
  vv <- vcov(fit)
  xm <- colMeans(dd[covars])
  gi <- gs <- setNames(rep(0, length(par)), names(par))
  gi["i~1"] <- 1
  gs["s~1"] <- 1
  gi[paste0("i~", covars)] <- xm
  gs[paste0("s~", covars)] <- xm
  time <- c(0, 2, 5)

  # Average predictions over the fitted sample's observed covariates
  marginal_growth <- list()
  for (factor in c("i", "s")) {
    g <- if (factor == "i") gi else gs
    b <- sum(g * par) / x$workscale
    se <- sqrt(pmax(0, drop(g %*% vv %*% g))) / x$workscale
    marginal_growth[[factor]] <- list(est = b, se = se,
      ci.lower = b - qnorm(.975) * se, ci.upper = b + qnorm(.975) * se,
      pvalue = if (se > 0) 2 * pnorm(-abs(b / se)) else NA_real_)
  }
  fit_results[[name]]$marginal_growth <- marginal_growth
  fit_results[[name]]$plot_target <- list(covariate_means = as.list(xm),
    description = "Model-estimated means averaged over the analytic sample's observed covariates; fixed-x target")

  sc <- scaling[[measure]]
  G <- t(vapply(time, function(t) gi + t * gs, numeric(length(par))))
  estimated <- as.vector(G %*% par) / x$workscale * sc$sd + sc$mean
  estimated_se <- sqrt(pmax(0, diag(G %*% vv %*% t(G)))) / x$workscale * sc$sd

  # Reference means correspond to female sex and zero standardised predictors
  reference <- outer(time, rep(0, length(par)))
  reference[, match("i~1", names(par))] <- 1
  reference[, match("s~1", names(par))] <- time
  reference_mean <- as.vector(reference %*% par) / x$workscale * sc$sd + sc$mean
  reference_se <- sqrt(diag(reference %*% vv %*% t(reference))) / x$workscale * sc$sd

  observed <- sapply(1:3, function(t) mean(dd[[paste0(measure, t)]], na.rm = TRUE)) * sc$sd + sc$mean
  n <- sapply(1:3, function(t) sum(!is.na(dd[[paste0(measure, t)]])))
  observed_se <- sapply(1:3, function(t) sd(dd[[paste0(measure, t)]], na.rm = TRUE)) * sc$sd / sqrt(n)

  trajectory_means[[name]] <- data.frame(time = time, n = n, observed = observed,
    obs_se = observed_se, fitted = reference_mean, fit_se = reference_se,
    marginal_fitted = estimated, marginal_fit_se = estimated_se)
  write.csv(trajectory_means[[name]], file.path(output_dir, paste0(name, "_means.csv")), row.names = FALSE)
}



## Observed and model-estimated means

plot_models <- c("no_outliers_ptss_T1_predictors", "no_outliers_hr_adjusted", "no_outliers_hf_adjusted")
y_labels <- c("CPSS score", "HR reactivity\n(ln task/rest)", "HF-HRV reactivity\n(ln task/rest)")
plot_captions <- character()

for (i in seq_along(plot_models)) {
  name <- plot_models[i]
  a <- trajectory_means[[name]]
  plot_data <- bind_rows(
    data.frame(time = a$time - .045, mean = a$observed, se = a$obs_se,
                series = "Observed mean (95% CI)"),
    data.frame(time = a$time + .045, mean = a$marginal_fitted, se = a$marginal_fit_se,
                series = "Model-estimated mean (95% CI)")) %>%
    mutate(series = factor(series, levels = c("Observed mean (95% CI)", "Model-estimated mean (95% CI)")),
           lower = mean - qnorm(.975) * se, upper = mean + qnorm(.975) * se)

  p <- ggplot(plot_data, aes(x = time, y = mean, colour = series, shape = series,
                             linetype = series, group = series)) +
    geom_line(linewidth = .8) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = .09, linewidth = .5) +
    geom_point(size = 2.8) +
    scale_colour_manual(values = c("grey35", "blue"), name = NULL) +
    scale_shape_manual(values = c(1, 15), name = NULL) +
    scale_linetype_manual(values = c("dashed", "solid"), name = NULL) +
    scale_x_continuous(breaks = c(0, 2, 5)) +
    labs(x = "Months since first assessment", y = y_labels[i]) +
    theme_minimal(base_size = 14) +
    theme(legend.position = "top", panel.grid.minor = element_blank())

  print(p)
  ggsave(file.path(output_dir, paste0("Figure_S", i, ".png")), p,
          width = 9.74, height = 4.46, dpi = 300, bg = "white")
  ggsave(file.path(output_dir, paste0("Figure_S", i, ".pdf")), p,
          width = 9.74, height = 4.46)

  units_label <- if (i == 1) "CPSS total-score units" else "unstandardised ln(task/rest) units"
  plot_captions[i] <- paste0("Figure S", i, ". Observed and model-estimated means in ", units_label,
    ". Open grey circles show available-case means (T1/T2/T3 n = ", paste(a$n, collapse = "/"),
    "); blue squares show means averaged over the fitted sample's observed covariates (N = ",
    fit_results[[name]]$n, "). Both series have pointwise 95% CIs. Observed CIs use SD/sqrt(n); ",
    "model-estimated CIs use robust delta-method SEs conditional on the observed covariates. ",
    "Symbols are offset for visibility; both series refer to 0, 2 and 5 months since T1. ",
    "Available-case means may differ from FIML estimates. ",
    if (i == 1) "The PTSS model includes T1 HR/HF-HRV reactivity and all four covariates. " else
      "Covariates are age, sex, index-event severity and cumulative trauma. ",
    "Tabled growth-factor intercepts refer to female sex and zero standardised predictors.")
}
writeLines(plot_captions, file.path(output_dir, "Figure_captions.txt"))



# RESULTS AND OUTPUTS

diagnostics <- bind_rows(lapply(names(fit_results), function(name) {
  x <- fit_results[[name]]
  if (!is.null(x$error)) {
    return(data.frame(model = name, n = NA, converged = FALSE, admissible = FALSE,
                       min_residual = NA, min_growth_eigen = NA, max_gradient = NA, error = x$error))
  }
  data.frame(model = name, n = x$n, converged = x$diagnostics$converged,
             admissible = x$diagnostics$admissible, min_residual = x$diagnostics$min_theta,
             min_growth_eigen = x$diagnostics$min_residual_lv_eigen,
             max_gradient = x$diagnostics$max_gradient, error = "")
}))

parameters <- bind_rows(lapply(names(fit_results), function(name) {
  x <- fit_results[[name]]
  if (!is.null(x$error)) return(NULL)
  cbind(model = name, n = x$n, admissible = x$diagnostics$admissible, x$pe)
}))

fit_statistics <- bind_rows(lapply(names(fit_results), function(name) {
  x <- fit_results[[name]]
  if (!is.null(x$error)) return(NULL)
  fm <- unlist(x$fit)
  data.frame(model = name, n = x$n, admissible = x$diagnostics$admissible,
             chisq = unname(fm["chisq.scaled"]), df = unname(fm["df.scaled"]),
             p = unname(fm["pvalue.scaled"]), CFI = unname(fm["cfi.robust"]),
             TLI = unname(fm["tli.robust"]), RMSEA = unname(fm["rmsea.robust"]),
             RMSEA_lower = unname(fm["rmsea.ci.lower.robust"]),
             RMSEA_upper = unname(fm["rmsea.ci.upper.robust"]), SRMR = unname(fm["srmr"]))
}))

audit <- list(enrolled = n_enrolled, cohort = nrow(data), no_outliers = nrow(data_no_outliers),
               outliers = length(outlier_ids),
               wave_ecg_n = colSums(!is.na(data[paste0("hr0_baseline_T", 1:3)])),
               waves_per_person = as.list(table(rowSums(!is.na(data[paste0("hr0_baseline_T", 1:3)])))),
               scaling = scaling, legacy_hf_scaling = legacy_hf_scaling,
               source_md5 = unname(tools::md5sum(file_path)),
               child_source_md5 = unname(tools::md5sum(child_file_path)))

write.csv(diagnostics, file.path(output_dir, "diagnostics.csv"), row.names = FALSE)
write.csv(parameters, file.path(output_dir, "model_parameters_common_z.csv"), row.names = FALSE)
write.csv(fit_statistics, file.path(output_dir, "model_fit.csv"), row.names = FALSE)
write.csv(score_audit, file.path(output_dir, "score_audit.csv"), row.names = FALSE)
write.csv(outlier_details, file.path(output_dir, "outlier_details_private.csv"), row.names = FALSE)
write.csv(data.frame(ParticipantID = data$ParticipantID, excluded = data$outlier),
          file.path(output_dir, "exclusion_audit_private.csv"), row.names = FALSE)
write_json(list(audit = audit, results = fit_results), file.path(output_dir, "results.json"),
            auto_unbox = TRUE, pretty = TRUE, na = "null", digits = 12)
saveRDS(fits, file.path(output_dir, "fitted_models_private.rds"))
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))

print(diagnostics, row.names = FALSE)
for (name in names(fit_results)) {
  x <- fit_results[[name]]
  cat("\n", name, "\n")
  if (!is.null(x$error)) {
    cat(x$error, "\n")
    next
  }
  cat("N =", x$n, "; admissible =", x$diagnostics$admissible, "\n")
  if (length(x$warnings)) cat(paste(x$warnings, collapse = "\n"), "\n")
  if (!isTRUE(x$diagnostics$admissible)) cat("Diagnostic output only; this solution is not interpreted.\n")
  print(x$pe[x$pe$op %in% c("~", "~1", "~~"),
             c("lhs", "op", "rhs", "est", "se", "ci.lower", "ci.upper", "pvalue")], row.names = FALSE)
}

