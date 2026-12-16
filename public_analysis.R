# Public reproducibility analysis for the revised CBC-D manuscript.
# Run Rscript public_analysis.R with the released CSV files next to this file.
# Requires R and the survival package.

args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
entry <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
if (is.null(entry) && length(args)) entry <- sub("^--file=", "", args[1L])
analysis_root <- if (is.null(entry)) getwd() else dirname(normalizePath(entry, mustWork = TRUE))
required <- c("analysis_dataset.csv", "selected_CBC_long.csv", "reference_mean.csv", "reference_covariance.csv")
analysis_input <- analysis_root
if (!all(file.exists(file.path(analysis_input, required))) &&
    all(file.exists(file.path(analysis_root, "data", required)))) {
  analysis_input <- file.path(analysis_root, "data")
}
missing <- required[!file.exists(file.path(analysis_input, required))]
if (length(missing)) stop("Missing public input: ", paste(missing, collapse = ", "))
analysis_output <- file.path(analysis_root, "results", "paper_analysis")


# Survival models and prediction metrics

fit <- function(a, terms) {
  if ("D_late" %in% terms) {
    a <- survSplit(Surv(time, event) ~ ., a, cut = 12, episode = "period")
    a$D_late <- a$D_z * (a$period == 2)
    return(coxph(reformulate(terms, "Surv(tstart, time, event)"), a, x = TRUE))
  }
  coxph(reformulate(terms, "Surv(time, event)"), a, x = TRUE)
}
# Cumulative/dynamic AUC and IPCW Brier score with marginal censoring KM.
weights <- function(a, h) {
  g <- survfit(Surv(time, 1 - event) ~ 1, a)
  at <- findInterval(a$time, g$time, left.open = TRUE)
  case <- a$event == 1 & a$time <= h
  control <- a$time > h
  w1 <- w0 <- numeric(nrow(a))
  w1[case] <- 1 / c(1, g$surv)[at[case] + 1L]
  w0[control] <- 1 / c(1, g$surv)[findInterval(h, g$time) + 1L]
  list(case = w1, control = w0)
}
score <- function(p, w) {
  idx <- order(p)
  group <- cumsum(!duplicated(p[idx]))
  grouped <- rowsum(cbind(w$case[idx], w$control[idx]), group)
  a <- grouped[, 1]
  b <- grouped[, 2]
  c(AUC = sum(a * (cumsum(b) - b / 2)) / (sum(a) * sum(b)),
    Brier = mean(w$case * (1 - p)^2 + w$control * p^2))
}
predict_risk <- function(f, a, horizons) {
  if ("D_late" %in% names(coef(f))) {
    bh <- basehaz(f, centered = FALSE)
    early <- c(0, bh$hazard)[findInterval(pmin(horizons, 12), bh$time) + 1L]
    total <- c(0, bh$hazard)[findInterval(horizons, bh$time) + 1L]
    a$D_late <- 0
    relative_risk <- predict(f, newdata = a, type = "risk", reference = "zero")
    late_risk <- relative_risk * exp(a$D_z * coef(f)[["D_late"]])
    return(-expm1(-outer(relative_risk, early) - outer(late_risk, total - early)))
  }
  bh <- basehaz(f)
  hazard <- c(0, bh$hazard)[findInterval(horizons, bh$time) + 1L]
  -expm1(-outer(predict(f, newdata = a, type = "risk", reference = "sample"), hazard))
}

# D is scaled by the primary cohort SD. Time is measured in months.
time_specific_D <- function(a, covariates, endpoint) {
  f <- coxph(reformulate(c(covariates, "D_z", "tt(D_z)"), "Surv(time, event)"), a,
             tt = function(x, t, ...) x * log(t / 12))
  marker <- c("D_z", "tt(D_z)")
  b <- coef(f)[marker]
  covariance <- vcov(f)[marker, marker]
  months <- c(6, 12, 24, 36)
  contrast <- cbind(1, log(months / 12))
  log_hr <- drop(contrast %*% b)
  se <- sqrt(rowSums((contrast %*% covariance) * contrast))
  data.frame(endpoint, months, HR = exp(log_hr), lower = exp(log_hr - 1.96 * se),
             upper = exp(log_hr + 1.96 * se), interaction_p = summary(f)$coef["tt(D_z)", 5])
}


# Primary analyses and internal validation

# Reanalysis of the cervical cancer CBC-D manuscript. Run from the project root.
library(survival)
if (!exists("analysis_root", inherits = FALSE)) analysis_root <- getwd()
if (!exists("analysis_output", inherits = FALSE)) analysis_output <- file.path(analysis_root, "results", "reviewer_reanalysis")
out <- analysis_output
if (!exists("analysis_input", inherits = FALSE)) analysis_input <- file.path(analysis_root, "data")
data_path <- function(name) file.path(analysis_input, name)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
d <- read.csv(data_path("analysis_dataset.csv"))
mu <- read.csv(data_path("reference_mean.csv"))
cv <- read.csv(data_path("reference_covariance.csv"))
features <- mu$feature
cbc <- d[paste0("baseline_", features)]
names(cbc) <- features
distance <- function(keep, center = mu$mean, covariance = as.matrix(cv[features])) {
  j <- match(keep, features)
  sqrt(mahalanobis(cbc[keep], center[j], covariance[j, j, drop = FALSE]))
}
D <- distance(features)
if (!is.null(d$D_base)) stopifnot(max(abs(D - d$D_base)) < 1e-6)
d$D_base <- D
d$baseline_NLR <- d$baseline_ANC / d$baseline_ALC
stopifnot(all(is.finite(d$baseline_NLR) & d$baseline_NLR > 0))
draws <- read.csv(data_path("selected_CBC_long.csv"))
draws$D_CBC <- sqrt(mahalanobis(draws[features], mu$mean, as.matrix(cv[features])))
min_hb <- subset(draws, timepoint == "baseline" & selection_rule == "minimum_Hb")
stopifnot(nrow(min_hb) == nrow(d), !anyDuplicated(min_hb$study_id))
min_hb <- min_hb[match(d$study_id, min_hb$study_id), ]
stopifnot(!anyNA(min_hb$study_id))
d$D_base_minHb <- min_hb$D_CBC
d$minHb_Hb <- min_hb$Hb
d$minHb_NLR <- min_hb$ANC / min_hb$ALC
d$D_z <- as.numeric(scale(D))
d$log_NLR <- log(d$baseline_NLR)
clinical <- c("age", "stage_group", "histology_group")
conventional <- c(clinical, "baseline_Hb", "log_NLR")
specs <- list(clinical = clinical, Hb_NLR = conventional, D = c(clinical, "D_z"),
              Hb_NLR_D = c(conventional, "D_z"),
              Hb_NLR_D_time_split = c(conventional, "D_z", "D_late"),
              all_CBC_separately = c(clinical, paste0("baseline_", features)))
lr <- function(small, large) {
  a <- logLik(small)
  b <- logLik(large)
  pchisq(2 * (b - a), attr(b, "df") - attr(a, "df"), lower.tail = FALSE)
}
effect <- function(f, term) {
  z <- summary(f)$coef[term, ]
  setNames(unname(c(exp(z[1]), exp(z[1] - 1.96*z[3]), exp(z[1] + 1.96*z[3]), z[5])), c("HR", "lower", "upper", "p"))
}

# Compare the Figure 2 OS model on the same cohort after dropping MPV and RDW.
os <- transform(d, time = os_months, event = os_event)
D_without_MPV_RDW <- distance(setdiff(features, c("MPV", "RDW")))
stopifnot(all(complete.cases(os[c("time", "event", conventional, "D_z")])),
          all(is.finite(D_without_MPV_RDW)), sd(D_without_MPV_RDW) > 0)
os_without_MPV_RDW <- transform(os, D_z = as.numeric(scale(D_without_MPV_RDW)))
os_component_HRs <- rbind(
  data.frame(analysis = "eight_CBC", D_SD = sd(D), time_specific_D(os, conventional, "OS")),
  data.frame(analysis = "exclude_MPV_RDW", D_SD = sd(D_without_MPV_RDW),
             time_specific_D(os_without_MPV_RDW, conventional, "OS"))
)
save_table(data.frame(os_component_HRs, N = nrow(os), events = sum(os$event)),
           "time_hr_OS_MPV_RDW_sensitivity")

horizons <- c(12, 24, 36)
B <- as.integer(Sys.getenv("CBC_REVIEW_BOOTSTRAPS", "1000"))
set.seed(20261208)
results <- comparisons <- effects <- time_hr <- calibration <- sensitivities <- weekly <- diagnostics <- delivered_time_hr <- list()
stopifnot(length(B) == 1L, !is.na(B), B > 1L)
for (endpoint in c("OS", "PFS")) {
  a <- transform(d, time = d[[paste0(tolower(endpoint), "_months")]],
                      event = d[[paste0(tolower(endpoint), "_event")]])
  stopifnot(all(a$time > 0), all(complete.cases(a[c("time", "event", setdiff(unlist(specs), "D_late"))])))
  w <- lapply(horizons, function(h) weights(a, h))
  observed <- array(NA_real_, c(2, length(horizons), length(specs)))
  bias <- array(NA_real_, c(dim(observed), B))
  apparent_delta <- array(NA_real_, c(2, length(horizons), 3, B))
  oob_sum <- array(0, c(nrow(a), length(horizons), length(specs)))
  oob_n <- integer(nrow(a))
  fits <- lapply(specs, function(terms) fit(a, terms))
  for (j in seq_along(fits)) {
    p <- predict_risk(fits[[j]], a, horizons)
    for (k in seq_along(horizons)) observed[, k, j] <- score(p[, k], w[[k]])
  }
  rejected <- 0L
  for (b in seq_len(B)) {
    repeat {
      idx <- sample.int(nrow(a), replace = TRUE)
      train <- a[idx, ]
      warned <- FALSE
      bootstrap_fits <- withCallingHandlers(
        lapply(specs, function(terms) fit(train, terms)),
        warning = function(w) {
          if (grepl("coefficient may be infinite|did not converge|ran out of iterations",
                    conditionMessage(w), ignore.case = TRUE)) {
            warned <<- TRUE
            invokeRestart("muffleWarning")
          }
        }
      )
      valid <- vapply(bootstrap_fits, function(f) all(is.finite(coef(f))), logical(1))
      if (!warned && all(valid)) break
      rejected <- rejected + 1L
      if (rejected > max(10L, ceiling(B * .05))) stop("Too many unstable bootstrap fits for ", endpoint)
    }
    oob <- setdiff(seq_len(nrow(a)), idx)
    wt <- lapply(horizons, function(h) weights(train, h))
    apparent <- observed
    for (j in seq_along(specs)) {
      f <- bootstrap_fits[[j]]
      p <- predict_risk(f, a, horizons)
      for (k in seq_along(horizons)) {
        apparent[, k, j] <- score(p[idx, k], wt[[k]])
        bias[, k, j, b] <- apparent[, k, j] - score(p[, k], w[[k]])
      }
      oob_sum[oob, , j] <- oob_sum[oob, , j] + p[oob, ]
    }
    oob_n[oob] <- oob_n[oob] + 1L
    apparent_delta[, , , b] <- sweep(apparent[, , 4:6], 1:2, apparent[, , 2])
  }
  stopifnot(all(is.finite(bias)), all(oob_n > 0))
  diagnostics[[endpoint]] <- data.frame(endpoint, successful_draws = B, rejected_draws = rejected)
  corrected <- observed - apply(bias, 1:3, mean)
  for (j in seq_along(specs)) {
    for (k in seq_along(horizons)) {
      h <- horizons[k]
      results[[length(results) + 1L]] <- data.frame(endpoint, model = names(specs)[j],
        months = h, cases = sum(w[[k]]$case > 0), controls = sum(w[[k]]$control > 0),
        metric = c("AUC", "Brier"), apparent = observed[, k, j], corrected = corrected[, k, j])
      p <- oob_sum[, k, j] / oob_n
      group <- ceiling(5 * rank(p, ties.method = "first") / length(p))
      for (g in 1:5) {
        at <- group == g
        km <- survfit(Surv(time, event) ~ 1, a[at, ])
        calibration[[length(calibration) + 1L]] <- data.frame(endpoint,
          model = names(specs)[j], months = h, quintile = g, N = sum(at),
          mean_oob_risk = mean(p[at]), observed_KM_risk = 1 - summary(km, times = h, extend = TRUE)$surv)
      }
    }
  }
  for (j in 4:6) for (k in seq_along(horizons)) {
    # Center the paired apparent-bootstrap interval on the optimism-corrected
    # estimate. This is an approximate interval, not a nested bootstrap.
    delta <- corrected[, k, j] - corrected[, k, 2]
    q <- t(apply(apparent_delta[, k, j - 3L, ], 1, quantile, c(.025, .975)))
    shift <- delta - (observed[, k, j] - observed[, k, 2])
    comparisons[[length(comparisons) + 1L]] <- data.frame(endpoint, model = names(specs)[j], months = horizons[k],
      metric = c("AUC", "Brier"), delta, approx_lower = q[, 1] + shift, approx_upper = q[, 2] + shift)
  }
  full <- fits[[4]]
  effects[[endpoint]] <- data.frame(endpoint, N = full$n, events = full$nevent,
    logLik_clinical = as.numeric(logLik(fits[[1]])), logLik_Hb_NLR = as.numeric(logLik(fits[[2]])),
    logLik_D = as.numeric(logLik(fits[[3]])), logLik_Hb_NLR_D = as.numeric(logLik(full)),
    add_D_to_Hb_NLR_LR_p = lr(fits[[2]], full), t(effect(full, "D_z")),
    add_time_split_D_to_Hb_NLR_LR_p = lr(fits[[2]], fits[[5]]),
    D_PH_p = cox.zph(full, transform = "log")$table["D_z", "p"],
    D_nonlinear_LR_p = lr(full, fit(a, c(conventional, "splines::ns(D_z, df = 3)"))))
  # Pointwise D HRs under the same log-time specification in Figure 2 and Table S10.
  time_hr[[endpoint]] <- time_specific_D(a, conventional, endpoint)
  delivered_time_hr[[endpoint]] <- time_specific_D(
    a, c(conventional, "EQD2_Apoint_Gy", "treatment_duration_days"), endpoint
  )
  alt_specs <- list(all_CBC_separately = paste0("baseline_", features),
                    exclude_MPV_RDW = setdiff(features, c("MPV", "RDW")))
  for (feature in features) alt_specs[[paste0("exclude_", feature)]] <- setdiff(features, feature)
  for (name in names(alt_specs)) {
    if (name == "all_CBC_separately") {
      f <- fit(a, c(clinical, alt_specs[[name]]))
      e <- rep(NA_real_, 4)
      names(e) <- c("HR", "lower", "upper", "p")
    } else {
      a$alternate_D <- as.numeric(scale(distance(alt_specs[[name]])))
      f <- fit(a, c(conventional, "alternate_D"))
      e <- effect(f, "alternate_D")
    }
    sensitivities[[length(sensitivities) + 1L]] <- data.frame(endpoint, analysis = name,
      N = f$n, events = f$nevent, t(e), D_PH_p = NA_real_, AIC = AIC(f), AUC36_apparent = score(predict_risk(f, a, 36)[, 1], w[[3]])[1])
  }
  for (scenario in c("clinical_plus_D", "completion", "start_same_495", "completion_with_delivered_RT", "minimum_Hb_clinical", "minimum_Hb")) {
    q <- a
    terms <- specs[[4]]
    if (scenario %in% c("clinical_plus_D", "minimum_Hb_clinical")) terms <- specs[[3]]
    if (scenario == "start_same_495") q$time <- q$time + q$treatment_duration_days / 30.4375
    if (scenario == "completion_with_delivered_RT") terms <- c(terms, "EQD2_Apoint_Gy", "treatment_duration_days")
    if (scenario %in% c("minimum_Hb_clinical", "minimum_Hb")) {
      q$D_z <- (q$D_base_minHb - mean(D)) / sd(D)
      q$baseline_Hb <- q$minHb_Hb
      q$log_NLR <- log(q$minHb_NLR)
    }
    f <- fit(q, terms)
    sensitivities[[length(sensitivities) + 1L]] <- data.frame(endpoint, analysis = scenario,
      N = f$n, events = f$nevent, t(effect(f, "D_z")),
      D_PH_p = cox.zph(f, transform = "log")$table["D_z", "p"], AIC = AIC(f),
      AUC36_apparent = score(predict_risk(f, q, 36)[, 1], weights(q, 36))[1])
  }
  for (week in paste0("week", 2:4)) {
    draw <- subset(draws, timepoint == week & selection_rule == "primary_latest")
    q <- a[match(draw$study_id, a$study_id), ]
    q$week_D <- as.numeric(scale(draw$D_CBC))
    f <- fit(q, c(specs[[4]], "week_D"))
    weekly[[length(weekly) + 1L]] <- data.frame(endpoint, week, N = f$n, events = f$nevent,
      draw_day_min = if (is.null(draw$exact_day_from_start)) NA_real_ else min(draw$exact_day_from_start),
      draw_day_max = if (is.null(draw$exact_day_from_start)) NA_real_ else max(draw$exact_day_from_start),
      extra_LR_p = lr(fit(q, specs[[4]]), f), t(effect(f, "week_D")))
  }
  message(endpoint, " complete")
}
for (name in c("results", "comparisons", "effects", "time_hr", "calibration", "sensitivities", "weekly", "diagnostics")) {
  save_table(do.call(rbind, get(name)), name)
}
save_table(data.frame(feature = features, reference_mean = mu$mean, reference_SD = sqrt(diag(as.matrix(cv[features]))),
  cohort_mean = colMeans(cbc), cohort_SD = vapply(cbc, sd, numeric(1)),
  cohort_median = vapply(cbc, median, numeric(1))), "reference_comparison")

save_table(do.call(rbind, delivered_time_hr), "time_hr_adjusted_EQD2_and_duration")
association_rows <- do.call(rbind, sensitivities)
save_table(association_rows[association_rows$analysis %in% c("clinical_plus_D", "completion"),
  c("endpoint", "analysis", "N", "events", "HR", "lower", "upper", "p", "D_PH_p")],
  "table2_baseline_D")


# Alternative NHANES reference groups

# Reproduce the alternative-reference estimates in Table S8 from aggregate NHANES moments.
reference_files <- c("NHANES_reference_group_means.csv", "NHANES_reference_group_covariances.csv")
available <- file.exists(vapply(reference_files, data_path, character(1)))
if (any(available) && !all(available)) stop("Both NHANES reference-group CSVs are needed.")
if (all(available)) {
  reference_means <- read.csv(data_path(reference_files[1]))
  reference_cov <- read.csv(data_path(reference_files[2]), check.names = FALSE)
  keys <- c("reference", "age_band", "N", "feature")
  stopifnot(identical(reference_means[keys], reference_cov[keys]))

  distance_from_group <- function(cbc, ref, band) {
    j <- which(reference_means$reference == ref & reference_means$age_band == band)
    j <- j[match(features, reference_means$feature[j])]
    stopifnot(!anyNA(j))
    sqrt(mahalanobis(cbc, reference_means$mean[j], as.matrix(reference_cov[j, features])))
  }
  ref_groups <- unique(reference_means$reference)
  models <- list()
  for (ref in ref_groups) {
    ref_n <- sum(unique(reference_means[reference_means$reference == ref, c("age_band", "N")])$N)
    age_bands <- if (ref == "age_matched_healthy") {
      as.character(cut(d$age, c(20, 40, 60, Inf), right = FALSE, labels = c("20-39", "40-59", "60+")))
    } else {
      rep(unique(reference_means$age_band[reference_means$reference == ref]), nrow(d))
    }
    stopifnot(length(age_bands) == nrow(d), !anyNA(age_bands))
    ref_D <- numeric(nrow(d))
    for (band in unique(age_bands)) {
      use <- age_bands == band
      ref_D[use] <- distance_from_group(cbc[use, , drop = FALSE], ref, band)
    }
    if (ref == "age_matched_healthy") {
      os <- transform(d, D_z = as.numeric(scale(ref_D)), time = os_months, event = os_event)
      save_table(data.frame(reference = ref, N = nrow(os), events = sum(os$event),
                            D_SD = sd(ref_D), time_specific_D(os, conventional, "OS")),
                 "time_hr_OS_age_specific_reference")
    }
    for (endpoint in c("OS", "PFS")) {
      a <- transform(d, D_z = as.numeric(scale(ref_D)),
                     time = d[[paste0(tolower(endpoint), "_months")]],
                     event = d[[paste0(tolower(endpoint), "_event")]])
      m <- fit(a, c(conventional, "D_z"))
      ci <- exp(confint(m)["D_z", ])
      models[[length(models) + 1L]] <- data.frame(endpoint, reference = ref, ref_n,
        rho_with_original = cor(ref_D, d$D_base, method = "spearman"),
        HR = exp(coef(m)[["D_z"]]), lower = ci[1], upper = ci[2], p = summary(m)$coef["D_z", 5])
    }
  }
  save_table(do.call(rbind, models), "alternative_references")
} else {
  message("Alternative NHANES references skipped because their two aggregate CSVs are absent.")
}


# Temporal validation using the two published treatment eras.
if ("treatment_era" %in% names(d)) {
  cutoff_at <- function(marker, w) {
    idx <- order(marker, decreasing = TRUE)
    g <- rowsum(cbind(w$case[idx], w$control[idx]), cumsum(!duplicated(marker[idx])))
    youden <- cumsum(g[, 1]) / sum(g[, 1]) - cumsum(g[, 2]) / sum(g[, 2])
    candidates <- seq_len(nrow(g) - 1L)
    best <- candidates[which.max(youden[candidates])]
    values <- unique(marker[idx])
    mean(values[c(best, best + 1L)])
  }
  a <- d
  stopifnot(all(a$treatment_era %in% c("2001-2012", "2013-2024")))
  early <- a$treatment_era == "2001-2012"
  stopifnot(sum(early) == 198L, sum(!early) == 297L)
  model_names <- c("Hb_NLR", "Hb_NLR_D", "Hb_NLR_D_time_split")
  temporal <- deltas <- cutoff_models <- list()
  set.seed(20261208)
  for (endpoint in c("OS", "PFS")) {
    prefix <- tolower(endpoint)
    a$time <- a[[paste0(prefix, "_months")]]
    a$event <- a[[paste0(prefix, "_event")]]
    train <- a[early, ]
    test <- a[!early, ]
    if (endpoint == "OS") {
      cutoffs <- do.call(rbind, lapply(c(12, 36, 60), function(h) {
        w <- weights(train, h)
        data.frame(derivation_months = h, cases = sum(w$case > 0), controls = sum(w$control > 0),
                   cutoff = cutoff_at(train$D_base, w))
      }))
      cutoff <- cutoffs$cutoff[cutoffs$derivation_months == 36]
    }
    test$D_high <- as.integer(test$D_base > cutoff)
    cutoff_fit <- fit(test, c(conventional, "D_high"))
    ci <- exp(confint(cutoff_fit)["D_high", ])
    cutoff_models[[endpoint]] <- data.frame(endpoint, N = cutoff_fit$n, events = cutoff_fit$nevent,
      HR = exp(coef(cutoff_fit)[["D_high"]]), lower = ci[1], upper = ci[2],
      p = summary(cutoff_fit)$coef["D_high", 5])
    predictions <- lapply(specs[model_names], function(terms) predict_risk(fit(train, terms), test, horizons))
    for (j in seq_along(horizons)) {
      h <- horizons[j]
      w <- weights(test, h)
      observed <- sapply(predictions, function(p) score(p[, j], w))
      temporal[[length(temporal) + 1L]] <- data.frame(endpoint, model = colnames(observed), months = h,
        validation_cases = sum(w$case > 0), validation_controls = sum(w$control > 0),
        AUC = unname(observed["AUC", ]), Brier = unname(observed["Brier", ]))
      paired <- replicate(1000, {
        idx <- sample.int(nrow(test), replace = TRUE)
        w_boot <- weights(test[idx, ], h)
        score(predictions$Hb_NLR_D_time_split[idx, j], w_boot) - score(predictions$Hb_NLR[idx, j], w_boot)
      })
      limits <- apply(paired, 1, quantile, c(.025, .975))
      delta <- observed[, "Hb_NLR_D_time_split"] - observed[, "Hb_NLR"]
      deltas[[length(deltas) + 1L]] <- data.frame(endpoint, months = h, delta_AUC = delta[["AUC"]],
        lower = limits[1, "AUC"], upper = limits[2, "AUC"], delta_Brier = delta[["Brier"]],
        Brier_lower = limits[1, "Brier"], Brier_upper = limits[2, "Brier"])
    }
  }
  save_table(do.call(rbind, temporal), "temporal_validation")
  save_table(do.call(rbind, deltas), "temporal_validation_delta")
  save_table(cutoffs, "temporal_candidate_cutoffs")
  save_table(do.call(rbind, cutoff_models), "temporal_cutoff_validation")
} else {
  message("Temporal validation skipped because treatment_era is absent.")
}

# Descriptive analyses

roc_bootstraps <- B
roc_seed <- 20261106L
censoring_survival <- function(time, event) {
  fit <- survfit(Surv(time, 1 - event) ~ 1)
  function(at, left_limit = FALSE) {
    index <- findInterval(at, fit$time)
    if (left_limit) {
      exact <- index > 0
      exact[exact] <- at[exact] == fit$time[index[exact]]
      index[exact] <- index[exact] - 1L
    }
    c(1, fit$surv)[index + 1L]
  }
}

roc_weights <- function(time, event, horizon) {
  censoring_km <- censoring_survival(time, event)
  cases <- event == 1 & time <= horizon
  controls <- time > horizon
  case_weights <- control_weights <- numeric(length(time))

  case_censoring_probability <- censoring_km(time[cases], left_limit = TRUE)
  horizon_censoring_probability <- censoring_km(horizon)

  if (!any(cases) || !any(controls) || any(case_censoring_probability <= 0) || horizon_censoring_probability <= 0) {
    stop("Invalid case/control sample for time-dependent ROC analysis.")
  }

  case_weights[cases] <- 1 / case_censoring_probability
  control_weights[controls] <- 1 / horizon_censoring_probability

  list(
    case = case_weights,
    control = control_weights,
    cases = sum(cases),
    controls = sum(controls),
    censored = sum(!cases & !controls)
  )
}

weighted_roc <- function(marker, weights) {
  marker_values <- sort(unique(marker), decreasing = TRUE)
  grouped_weights <- rowsum(
    cbind(weights$case, weights$control),
    match(marker, marker_values),
    reorder = TRUE
  )

  sensitivity <- c(0, cumsum(grouped_weights[, 1]) / sum(grouped_weights[, 1]))
  false_positive_rate <- c(0, cumsum(grouped_weights[, 2]) / sum(grouped_weights[, 2]))
  cutoffs <- c(Inf, (head(marker_values, -1) + tail(marker_values, -1)) / 2, -Inf)
  specificity <- 1 - false_positive_rate
  youden <- sensitivity + specificity - 1

  candidates <- which(is.finite(cutoffs) & youden == max(youden[is.finite(cutoffs)]))
  best <- candidates[which.max(specificity[candidates])]

  list(
    AUC = sum(diff(false_positive_rate) * (head(sensitivity, -1) + tail(sensitivity, -1)) / 2),
    cutoff = cutoffs[best],
    sensitivity = sensitivity[best],
    specificity = specificity[best]
  )
}

bootstrap_roc <- function(time, event, marker, horizon, seed) {
  set.seed(seed)
  auc <- cutoff <- rep(NA_real_, roc_bootstraps)

  for (bootstrap_index in seq_len(roc_bootstraps)) {
    sample_index <- sample.int(length(time), length(time), replace = TRUE)
    estimate <- tryCatch({
      weights <- roc_weights(time[sample_index], event[sample_index], horizon)
      weighted_roc(marker[sample_index], weights)
    }, error = function(e) NULL)

    if (!is.null(estimate)) {
      auc[bootstrap_index] <- estimate$AUC
      cutoff[bootstrap_index] <- estimate$cutoff
    }
  }

  if (mean(is.finite(auc)) < 0.95) {
    stop("More than 5% of ROC bootstrap samples failed.")
  }
  list(AUC = auc, cutoff = cutoff)
}

# Baseline D AUC at 12-60 months.
auc_horizon_results <- list()
auc_bootstrap_36 <- NULL

for (horizon in c(12, 24, 36, 48, 60)) {
  horizon_weights <- roc_weights(d$os_months, d$os_event, horizon)
  estimate <- weighted_roc(d$D_base, horizon_weights)
  # The 36-month bootstrap is the primary analysis and uses roc_seed.
  # Other horizons use the same seeds as the manuscript analysis.
  bootstrap_seed <- if (horizon == 36) roc_seed else roc_seed + 500L + horizon
  bootstrap <- bootstrap_roc(
    d$os_months, d$os_event, d$D_base,
    horizon, bootstrap_seed
  )

  if (horizon == 36) {
    auc_bootstrap_36 <- bootstrap
  }

  auc_horizon_results[[as.character(horizon)]] <- data.frame(
    OS_horizon_months = horizon,
    N = nrow(d),
    deaths_by_horizon = horizon_weights$cases,
    surviving_beyond_horizon = horizon_weights$controls,
    censored_before_horizon = horizon_weights$censored,
    AUC = estimate$AUC,
    CI_low = quantile(bootstrap$AUC, 0.025, na.rm = TRUE),
    CI_high = quantile(bootstrap$AUC, 0.975, na.rm = TRUE)
  )
}

save_table(do.call(rbind, auc_horizon_results), "baseline_D_time_dependent_OS_AUC")

save_table(data.frame(
  reference_horizon = 36, successful_draws = sum(is.finite(auc_bootstrap_36$cutoff)),
  selected_cutoff = weighted_roc(d$D_base, roc_weights(d$os_months, d$os_event, 36))$cutoff,
  median_cutoff = median(auc_bootstrap_36$cutoff, na.rm = TRUE),
  lower = unname(quantile(auc_bootstrap_36$cutoff, .025, na.rm = TRUE)),
  upper = unname(quantile(auc_bootstrap_36$cutoff, .975, na.rm = TRUE))
), "cutoff_bootstrap")

paired <- do.call(rbind, lapply(paste0("week", 2:4), function(week) {
  obs <- subset(draws, timepoint == week & selection_rule == "primary_latest")
  stopifnot(!anyDuplicated(obs$study_id), all(obs$study_id %in% d$study_id))
  baseline <- d$D_base[match(obs$study_id, d$study_id)]
  data.frame(week, n = nrow(obs), baseline_median = median(baseline), week_median = median(obs$D_CBC),
    p = wilcox.test(obs$D_CBC, baseline, paired = TRUE, exact = FALSE)$p.value)
}))
paired$holm_p <- p.adjust(paired$p, "holm")
save_table(paired, "paired_baseline_week_CBC")


# Exploratory cutoff comparisons

# Separate the effects of categorizing D and categorizing the comparator markers.
library(survival)
if (!exists("analysis_root", inherits = FALSE)) analysis_root <- getwd()
if (!exists("analysis_output", inherits = FALSE)) analysis_output <- file.path(analysis_root, "results", "reviewer_reanalysis")
dir.create(analysis_output, recursive = TRUE, showWarnings = FALSE)
if (!exists("analysis_input", inherits = FALSE)) analysis_input <- file.path(analysis_root, "data")
data_path <- function(name) file.path(analysis_input, name)
d <- read.csv(data_path("analysis_dataset.csv"))
mu <- read.csv(data_path("reference_mean.csv"))
cv <- read.csv(data_path("reference_covariance.csv"))
features <- mu$feature
d$D_base <- sqrt(mahalanobis(d[paste0("baseline_", features)], mu$mean, as.matrix(cv[features])))
d$baseline_NLR <- d$baseline_ANC / d$baseline_ALC
d$D_z <- as.numeric(scale(d$D_base))
d$high_D <- as.integer(d$D_base > 3.60157833984888)
d$low_Hb <- as.integer(d$baseline_Hb < 11)
d$high_NLR <- as.integer(d$baseline_NLR >= 3)
d$log_NLR <- log(d$baseline_NLR)

clinical <- c("age", "stage_group", "histology_group")
adjustment <- list(
  manuscript = c(clinical, "EQD2_Apoint_Gy", "treatment_duration_days"),
  pretreatment = clinical
)
comparators <- list(cutoffs = c("low_Hb", "high_NLR"), continuous = c("baseline_Hb", "log_NLR"))
rows <- list()
for (endpoint in c("OS", "PFS")) {
  d$time <- d[[paste0(tolower(endpoint), "_months")]]
  d$event <- d[[paste0(tolower(endpoint), "_event")]]
  for (scope in names(adjustment)) for (form in names(comparators)) {
    terms <- c(adjustment[[scope]], comparators[[form]])
    for (marker in c("high_D", "D_z")) {
      f <- coxph(reformulate(c(terms, marker), "Surv(time, event)"), d)
      stopifnot(f$n == 495L)
      ci <- exp(confint(f)[marker, ])
      rows[[length(rows) + 1L]] <- data.frame(endpoint, adjustment = scope, Hb_NLR = form,
        D_term = marker, N = f$n, events = f$nevent, HR = exp(coef(f)[[marker]]),
        lower = ci[1], upper = ci[2], p = summary(f)$coef[marker, 5])
    }
  }
}
write.csv(do.call(rbind, rows), file.path(analysis_output, "cutoff_model_comparison.csv"), row.names = FALSE)


# Figures

calibration <- read.csv(file.path(out, "calibration.csv"))
models <- c("Hb_NLR", "Hb_NLR_D", "Hb_NLR_D_time_split")
labels <- c("Clinical + Hb + NLR", "+ CBC D (constant effect)", "+ CBC D (time-varying effect)")
colors <- c("#124C80", "#A54C0D", "#17735C")
point <- c(16, 17, 15)
line <- c(1, 5, 3)
png(file.path(out, "Figure_S1_calibration.png"), width = 2700, height = 1930, res = 260)
layout(rbind(1:3, 4:6, rep(7, 3)), heights = c(1, 1, .25))
par(mar = c(3.05, 3.2, 2.7, .85), mgp = c(2, .48, 0), family = "sans", las = 1)
pct <- function(x) paste0(round(100 * x), "%")
for (ep in c("OS", "PFS")) {
  end <- calibration[calibration$endpoint == ep & calibration$model %in% models, ]
  limit <- if (ep == "OS") .30 else .60
  stopifnot(max(end$mean_oob_risk, end$observed_KM_risk) <= limit)
  ticks <- seq(0, limit, length.out = 4)
  for (h in c(12, 24, 36)) {
    plot(NA_real_, xlim = c(-.013 * limit, limit), ylim = c(-.013 * limit, limit),
         xaxs = "i", yaxs = "i", axes = FALSE, asp = 1, xlab = "", ylab = "")
    abline(v = ticks, h = ticks, col = "#EBEDF0")
    abline(a = 0, b = 1, col = "#737A85", lty = 2, lwd = 1.1)
    axis(1, ticks, pct(ticks), cex.axis = .86, col = "#73808B", tck = -.018)
    axis(2, ticks, pct(ticks), cex.axis = .86, col = "#73808B", tck = -.018)
    box(col = "#73808B")
    title(main = sprintf("%s at %d months", ep, h), line = .95, cex.main = 1.02)
    mtext("Predicted event risk", side = 1, line = 1.65, cex = .84)
    mtext("Observed event risk", side = 2, line = 2.05, cex = .84, las = 0)
    for (j in seq_along(models)) {
      q <- end[end$months == h & end$model == models[j], ]
      q <- q[order(q$quintile), ]
      stopifnot(nrow(q) == 5)
      lines(q$mean_oob_risk, q$observed_KM_risk, col = colors[j], lty = line[j], lwd = 2.7)
    }
    for (j in seq_along(models)) {
      q <- end[end$months == h & end$model == models[j], ]
      points(q$mean_oob_risk, q$observed_KM_risk, pch = point[j], col = colors[j], cex = 1.12)
    }
  }
}
par(mar = rep(0, 4))
plot.new()
legend("center", legend = c(labels, "Perfect calibration"), col = c(colors, "#737A85"),
       lty = c(line, 2), lwd = c(2.7, 2.7, 2.7, 1.1), pch = c(point, NA),
       ncol = 2, bty = "n", x.intersp = .85, y.intersp = 1.25, cex = .9)
dev.off()

png(file.path(out, "Figure_1_D_by_week.png"), width = 1440, height = 950, res = 180)
par(mar = c(4.4, 4.5, 1.2, 1.1))
plot_weeks <- subset(draws, selection_rule == "primary_latest")
plot_weeks$timepoint <- factor(plot_weeks$timepoint, c("baseline", "week2", "week3", "week4"),
                               labels = c("Baseline", "Week 2", "Week 3", "Week 4"))
boxplot(D_CBC ~ timepoint, data = plot_weeks, col = c("#DCEAF7", "#B2D3EF", "#7DB2DE", "#4D90C3"),
        border = "#164B72", las = 1, xlab = "CBC sampling window", ylab = "Mahalanobis distance")
dev.off()

hr <- read.csv(file.path(out, "time_hr.csv"))
png(file.path(out, "Figure_2_time_specific_HR.png"), width = 1700, height = 800, res = 185)
par(mfrow = c(1, 2), mar = c(4.2, 4.35, 2.5, 1.2), mgp = c(2.35, .7, 0))
for (ep in c("OS", "PFS")) {
  q <- hr[hr$endpoint == ep, ]
  plot(q$months, q$HR, log = "y", type = "n", ylim = c(.48, 1.82), xaxt = "n",
       yaxt = "n", xlab = "Months after treatment completion", ylab = "Adjusted HR per SD higher D", main = ep)
  axis(1, at = q$months)
  axis(2, at = c(.5, .75, 1, 1.25, 1.5, 1.75), las = 1)
  abline(h = 1, lty = 2, col = "#818A95")
  arrows(q$months, q$lower, q$months, q$upper, angle = 90, code = 3, length = .055, col = "#124C80")
  lines(q$months, q$HR, col = "#124C80")
  points(q$months, q$HR, pch = 19, col = "#124C80")
}
dev.off()

# D alone and the original in-cohort cutoff, for the descriptive supplement.
roc <- roc_weights(d$os_months, d$os_event, 36)
ord <- order(d$D_base, decreasing = TRUE)
r <- rowsum(cbind(roc$case[ord], roc$control[ord]), cumsum(!duplicated(d$D_base[ord])))
png(file.path(out, "Figure_S2_D_only_ROC.png"), width = 1650, height = 790, res = 175)
par(mfrow = c(1, 2), mar = c(4.25, 4.1, 2.3, 1.1), mgp = c(2.35, .7, 0))
plot(c(0, cumsum(r[, 2]) / sum(r[, 2])), c(0, cumsum(r[, 1]) / sum(r[, 1])),
     type = "s", xlab = "False-positive rate", ylab = "True-positive rate",
     main = "36-month OS", xlim = c(0, 1), ylim = c(0, 1), col = "#124C80", lwd = 2)
abline(0, 1, lty = 2, col = "grey55")
legend("bottomright", sprintf("D alone | AUC %.3f", weighted_roc(d$D_base, roc)$AUC), bty = "n")
hist(auc_bootstrap_36$cutoff, breaks = 24, col = "#B2D3EF", border = "white",
     main = "Bootstrap cutoff estimates", xlab = "D cutoff")
abline(v = 3.60157833984888, lty = 2, lwd = 2, col = "#A54C0D")
dev.off()

cut <- read.csv(file.path(out, "cutoff_model_comparison.csv"))
cut <- subset(cut, adjustment == "pretreatment" & Hb_NLR == "continuous" & D_term == "high_D")
d$D_group <- factor(d$high_D, levels = c(0, 1), labels = c("D at or below 3.602", "D above 3.602"))
png(file.path(out, "Figure_S3_exploratory_cutoff.png"), width = 1750, height = 1360, res = 190)
layout(rbind(1:2, c(3, 3)), heights = c(1, .73))
par(mar = c(4.2, 4.05, 2.35, 1), mgp = c(2.15, .7, 0))
for (ep in c("OS", "PFS")) {
  time <- d[[paste0(tolower(ep), "_months")]]
  event <- d[[paste0(tolower(ep), "_event")]]
  km <- survfit(Surv(time, event) ~ D_group, d)
  plot(km, xlim = c(0, 60), ylim = c(.38, 1), mark.time = FALSE,
       col = c("#124C80", "#A54C0D"), lwd = 2.2, lty = 1:2,
       xlab = "Months after treatment completion", ylab = "Survival probability", main = ep)
  legend("bottomleft", levels(d$D_group), col = c("#124C80", "#A54C0D"), lty = 1:2, lwd = 2, bty = "n")
}
par(mar = c(4.3, 5.5, 2.8, 2))
plot(cut$HR, c(2, 1), xlim = c(.7, 3.35), ylim = c(.52, 2.48), log = "x", yaxt = "n",
     xlab = "Adjusted HR (95% CI)", ylab = "", pch = 19, col = "#124C80",
     main = "D above vs at or below 3.602")
axis(2, at = c(2, 1), labels = cut$endpoint, las = 1)
abline(v = 1, lty = 2, col = "grey55")
arrows(cut$lower, c(2, 1), cut$upper, c(2, 1), angle = 90, code = 3, length = .055, col = "#124C80")
text(cut$HR, c(2, 1) + .19, sprintf("%.2f (%.2f–%.2f)", cut$HR, cut$lower, cut$upper), cex = .9)
dev.off()


writeLines(capture.output(sessionInfo()), file.path(analysis_output, "sessionInfo.txt"))
message("Results: ", analysis_output)
