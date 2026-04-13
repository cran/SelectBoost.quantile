extract_support_mask <- function(object, tau = NULL, c0 = min(object$c0_seq), threshold = 0.8) {
  freq <- extract_tau_component(object, "frequencies", tau = tau)
  idx <- which.min(abs(object$c0_seq - c0))
  freq[idx, ] >= threshold
}

selection_score_weights <- function(abs_beta) {
  abs_beta <- as.numeric(abs_beta)
  names(abs_beta) <- names(abs_beta)
  positive <- abs_beta[is.finite(abs_beta) & abs_beta > 0]
  if (!length(positive)) {
    return(stats::setNames(rep(1, length(abs_beta)), names(abs_beta)))
  }

  ref <- stats::quantile(positive, probs = 0.9, names = FALSE, type = 7)
  if (!is.finite(ref) || ref <= 0) {
    return(stats::setNames(rep(1, length(abs_beta)), names(abs_beta)))
  }
  stats::setNames(sqrt(pmin(1, abs_beta / ref)), names(abs_beta))
}

compute_selection_score <- function(mean_frequency, baseline) {
  beta <- abs(baseline[names(mean_frequency)])
  beta[!is.finite(beta)] <- 0
  mean_frequency * selection_score_weights(beta)
}

selectboost_summary_single <- function(freq,
                                       c0_seq,
                                       threshold,
                                       enforce_monotone,
                                       tau,
                                       baseline = NULL,
                                       selection_metric = c("hybrid", "frequency")) {
  selection_metric <- match.arg(selection_metric)
  if (enforce_monotone) {
    freq_dimnames <- dimnames(freq)
    freq <- vapply(
      seq_len(ncol(freq)),
      function(j) cummin(freq[, j]),
      numeric(nrow(freq))
    )
    freq <- matrix(
      freq,
      nrow = length(c0_seq),
      ncol = ncol(freq),
      dimnames = freq_dimnames
    )
  }

  mean_frequency <- sort(colMeans(freq), decreasing = TRUE)
  selection_score <- if (identical(selection_metric, "hybrid") && !is.null(baseline)) {
    sort(compute_selection_score(mean_frequency, baseline = baseline), decreasing = TRUE)
  } else {
    mean_frequency
  }
  stable_support <- names(selection_score)[selection_score >= threshold]
  threshold_c0 <- vapply(
    seq_len(ncol(freq)),
    function(j) {
      idx <- which(freq[, j] < threshold)[1]
      if (is.na(idx)) {
        min(c0_seq)
      } else if (idx == 1L) {
        c0_seq[[1]]
      } else {
        c0_seq[[idx - 1L]]
      }
    },
    numeric(1)
  )
  names(threshold_c0) <- colnames(freq)

  structure(
    list(
      tau = tau,
      threshold = threshold,
      enforce_monotone = enforce_monotone,
      selection_metric = selection_metric,
      stable_support = stable_support,
      mean_frequency = mean_frequency,
      selection_score = selection_score,
      threshold_c0 = sort(threshold_c0, decreasing = TRUE),
      frequencies = freq
    ),
    class = "summary.selectboost_quantile"
  )
}

#' @export
print.selectboost_quantile <- function(x, ...) {
  cat("SelectBoost-style quantile regression sketch\n")
  cat("  tau:", paste(format(x$tau), collapse = ", "), "\n")
  cat("  perturbation replicates:", x$B, "\n")
  cat("  c0 thresholds:", length(x$c0_seq), "\n")
  cat("  predictors:", length(x$predictors), "\n")
  cat("  grouping:", x$group, "\n")
  if (!is.null(x$max_group_size)) {
    cat("  max group size:", x$max_group_size, "\n")
  }
  cat(
    "  screening:",
    format_screening_summary(
      screen = x$screen,
      screened_predictors = x$screened_predictors,
      predictors = x$predictors
    ),
    "\n"
  )
  if (isTRUE(x$subsamples > 1L)) {
    cat(
      "  stability selection:",
      x$subsamples,
      "draws at fraction",
      format(x$sample_fraction, digits = 3),
      if (isTRUE(x$complementary_pairs)) "(complementary pairs)" else "",
      "\n"
    )
  }
  if (!is.null(x$lambda_tuning)) {
    if (inherits(x$lambda_tuning, "tuned_lambda_quantile_multi")) {
      selected <- vapply(x$lambda_tuning$results, function(res) res$factor, numeric(1))
      cat("  tuned lambda factors:", paste(format(selected, digits = 4), collapse = ", "), "\n")
    } else {
      cat(
        sprintf(
          "  tuned lambda factor: %s (%s, %s)\n",
          format(x$lambda_tuning$factor, digits = 4),
          x$lambda_tuning$method,
          x$lambda_tuning$rule
        )
      )
    }
  } else {
    cat("  lambda:", format_lambda_summary(x$lambda), "\n")
  }
  if (length(x$dropped)) {
    cat("  dropped constants:", paste(x$dropped, collapse = ", "), "\n")
  }

  if (is_multi_tau(x)) {
    for (label in names(x$frequencies)) {
      mean_freq <- sort(colMeans(x$frequencies[[label]]), decreasing = TRUE)
      cat(" ", label, ": top mean selection frequencies\n", sep = "")
      print(round(utils::head(mean_freq, 4), 3))
    }
  } else {
    mean_freq <- sort(colMeans(x$frequencies), decreasing = TRUE)
    cat("  top mean selection frequencies:\n")
    print(round(utils::head(mean_freq, 6), 3))
  }
  invisible(x)
}

#' Summarize a SelectBoost-style quantile fit
#'
#' @param object A [`selectboost_quantile()`] fit.
#' @param threshold Frequency threshold used to define the reported stable
#'   support.
#' @param tau Optional quantile level to summarize when the fit contains multiple
#'   `tau` values. When omitted, a multi-summary is returned.
#' @param enforce_monotone Should the frequency paths be post-processed into a
#'   non-increasing function of the perturbation strength?
#' @param selection_metric Summary score used to define the stable support.
#'   `"frequency"` thresholds the pathwise mean selection frequency, while
#'   `"hybrid"` downweights frequently selected variables whose fitted baseline
#'   effect size remains weak.
#' @param ... Unused.
#'
#' @return An object of class `"summary.selectboost_quantile"` or
#'   `"summary.selectboost_quantile_multi"`.
#' @export
summary.selectboost_quantile <- function(object,
                                         threshold = 0.55,
                                         tau = NULL,
                                         enforce_monotone = TRUE,
                                         selection_metric = c("hybrid", "frequency"),
                                         ...) {
  selection_metric <- match.arg(selection_metric)
  if (!is_multi_tau(object) || !is.null(tau)) {
    tau_index <- resolve_tau_index(object, tau = tau)
    tau_value <- object$tau[[tau_index]]
    freq <- extract_tau_component(object, "frequencies", tau = tau_value)
    baseline <- extract_tau_component(object, "baseline", tau = tau_value)
    return(
      selectboost_summary_single(
        freq = freq,
        c0_seq = object$c0_seq,
        threshold = threshold,
        enforce_monotone = enforce_monotone,
        tau = tau_value,
        baseline = baseline,
        selection_metric = selection_metric
      )
    )
  }

  results <- stats::setNames(
    lapply(
      object$tau,
      function(tau_value) {
        summary.selectboost_quantile(
          object,
          threshold = threshold,
          tau = tau_value,
          enforce_monotone = enforce_monotone,
          selection_metric = selection_metric
        )
      }
    ),
    tau_labels(object$tau)
  )

  structure(
    list(
      tau = object$tau,
      threshold = threshold,
      enforce_monotone = enforce_monotone,
      selection_metric = selection_metric,
      results = results
    ),
    class = "summary.selectboost_quantile_multi"
  )
}

#' @export
print.summary.selectboost_quantile <- function(x, ...) {
  cat("Tau:", format(x$tau), "\n")
  cat("Stable support threshold:", format(x$threshold), "\n")
  cat("Selection metric:", x$selection_metric, "\n")
  if (length(x$stable_support)) {
    cat("Variables above the threshold:\n")
    print(x$stable_support)
  } else {
    cat("No variables exceed the threshold.\n")
  }
  top_values <- if (identical(x$selection_metric, "hybrid")) x$selection_score else x$mean_frequency
  cat("Top summary scores:\n")
  print(round(utils::head(top_values, 10), 3))
  invisible(x)
}

#' @export
print.summary.selectboost_quantile_multi <- function(x, ...) {
  cat("SelectBoost quantile summary\n")
  cat("  tau values:", paste(format(x$tau), collapse = ", "), "\n")
  cat("  selection metric:", x$selection_metric, "\n")
  for (label in names(x$results)) {
    res <- x$results[[label]]
    cat(" ", label, ": ", length(res$stable_support), " variables above threshold\n", sep = "")
  }
  invisible(x)
}

#' Plot selection-frequency paths
#'
#' @param x A [`selectboost_quantile()`] fit.
#' @param tau Optional quantile level to plot for multi-`tau` fits. Defaults to
#'   the first available `tau`.
#' @param vars Optional subset of variables to plot. Defaults to the six
#'   variables with the highest mean selection frequency.
#' @param ... Passed to [graphics::matplot()].
#'
#' @return Invisibly returns the plotted frequency matrix.
#' @export
plot.selectboost_quantile <- function(x, tau = NULL, vars = NULL, ...) {
  tau_index <- resolve_tau_index(x, tau = tau)
  tau_value <- x$tau[[tau_index]]
  freq <- extract_tau_component(x, "frequencies", tau = tau_value)
  if (is.null(vars)) {
    vars <- names(sort(colMeans(freq), decreasing = TRUE))[seq_len(min(6, ncol(freq)))]
  }
  freq <- freq[, vars, drop = FALSE]
  graphics::matplot(
    x = x$c0_seq,
    y = freq,
    type = "b",
    lty = 1,
    pch = 19,
    xlab = "c0",
    ylab = "Selection frequency",
    ylim = c(0, 1),
    main = format_tau_label(tau_value),
    ...
  )
  graphics::legend(
    "topright",
    legend = colnames(freq),
    col = seq_len(ncol(freq)),
    lty = 1,
    pch = 19,
    bty = "n"
  )
  invisible(freq)
}

#' Extract coefficients from a SelectBoost-style quantile fit
#'
#' @param object A [`selectboost_quantile()`] fit.
#' @param tau Optional quantile level to extract for multi-`tau` fits. When
#'   omitted, a named list is returned.
#' @param c0 Threshold along the perturbation path. The closest available `c0`
#'   value is used when `threshold` is not `NULL`.
#' @param threshold Optional minimum selection frequency required for inclusion.
#'   When `NULL`, all baseline coefficients are returned.
#' @param include_intercept Should the intercept be included?
#' @param standardized Should coefficients be returned on the standardized model
#'   scale instead of the original predictor scale?
#' @param ... Unused.
#'
#' @return A named numeric vector or a named list of such vectors.
#' @export
coef.selectboost_quantile <- function(object,
                                      tau = NULL,
                                      c0 = min(object$c0_seq),
                                      threshold = NULL,
                                      include_intercept = TRUE,
                                      standardized = FALSE,
                                      ...) {
  if (is_multi_tau(object) && is.null(tau)) {
    return(
      stats::setNames(
        lapply(
          object$tau,
          function(tau_value) {
            stats::coef(
              object,
              tau = tau_value,
              c0 = c0,
              threshold = threshold,
              include_intercept = include_intercept,
              standardized = standardized
            )
          }
        ),
        tau_labels(object$tau)
      )
    )
  }

  tau_value <- object$tau[[resolve_tau_index(object, tau = tau)]]
  field <- if (standardized) "baseline_standardized" else "baseline"
  coef_vec <- extract_tau_component(object, field, tau = tau_value)

  keep <- rep(TRUE, length(object$predictors))
  names(keep) <- object$predictors
  if (!is.null(threshold)) {
    keep <- extract_support_mask(object, tau = tau_value, c0 = c0, threshold = threshold)
  }
  coef_names <- object$predictors[keep]
  if (include_intercept) {
    coef_names <- c("(Intercept)", coef_names)
  }
  coef_vec[coef_names]
}

#' Extract selected support at a frequency threshold
#'
#' @param object A [`selectboost_quantile()`] fit.
#' @param tau Optional quantile level to extract for multi-`tau` fits. When
#'   omitted, a named list is returned.
#' @param c0 Threshold along the perturbation path. The closest available `c0`
#'   value is used when `selection_metric = "frequency"`.
#' @param threshold Minimum summary score required for inclusion.
#' @param selection_metric Support score used to define the returned support.
#'   `"hybrid"` reuses the summary-level hybrid stability/effect-size score,
#'   while `"frequency"` applies the threshold directly to the selection
#'   frequency at the requested `c0`.
#' @param include_intercept Should the intercept be included in the returned
#'   support?
#'
#' @return A character vector or a named list of character vectors.
#' @export
support_selectboost_quantile <- function(object,
                                         tau = NULL,
                                         c0 = min(object$c0_seq),
                                         threshold = 0.55,
                                         selection_metric = c("hybrid", "frequency"),
                                         include_intercept = FALSE) {
  selection_metric <- match.arg(selection_metric)
  if (is_multi_tau(object) && is.null(tau)) {
    return(
      stats::setNames(
        lapply(
          object$tau,
          function(tau_value) {
            support_selectboost_quantile(
              object,
              tau = tau_value,
              c0 = c0,
              threshold = threshold,
              selection_metric = selection_metric,
              include_intercept = include_intercept
            )
          }
        ),
        tau_labels(object$tau)
      )
    )
  }

  tau_value <- object$tau[[resolve_tau_index(object, tau = tau)]]
  support <- if (identical(selection_metric, "hybrid")) {
    summary(
      object,
      tau = tau_value,
      threshold = threshold,
      selection_metric = selection_metric
    )$stable_support
  } else {
    keep <- extract_support_mask(object, tau = tau_value, c0 = c0, threshold = threshold)
    names(keep)[keep]
  }
  if (include_intercept) {
    support <- c("(Intercept)", support)
  }
  support
}

#' Predict from a SelectBoost-style quantile fit
#'
#' @param object A [`selectboost_quantile()`] fit.
#' @param newdata New data used for prediction. Required.
#' @param tau Optional quantile level to predict for multi-`tau` fits. When
#'   omitted, predictions for all fitted `tau` values are returned.
#' @param c0 Threshold along the perturbation path. The closest available `c0`
#'   value is used when `threshold` is not `NULL`.
#' @param threshold Optional selection-frequency threshold used to zero-out
#'   unstable coefficients before prediction. When `NULL`, the full baseline fit
#'   is used.
#' @param ... Unused.
#'
#' @return A numeric vector for single-`tau` predictions or a matrix with one
#'   column per `tau`.
#' @export
predict.selectboost_quantile <- function(object,
                                         newdata,
                                         tau = NULL,
                                         c0 = min(object$c0_seq),
                                         threshold = NULL,
                                         ...) {
  x_new <- build_prediction_matrix(object, newdata)
  predict_one_tau <- function(tau_value) {
    coef_vec <- extract_tau_component(object, "baseline", tau = tau_value)
    if (!is.null(threshold)) {
      keep <- extract_support_mask(object, tau = tau_value, c0 = c0, threshold = threshold)
      coef_vec[object$predictors[!keep]] <- 0
    }
    coef_vec <- coef_vec[c("(Intercept)", object$predictors)]
    drop(cbind("(Intercept)" = 1, x_new) %*% coef_vec)
  }

  if (!is_multi_tau(object) || !is.null(tau)) {
    tau_value <- object$tau[[resolve_tau_index(object, tau = tau)]]
    return(predict_one_tau(tau_value))
  }

  preds <- vapply(object$tau, predict_one_tau, numeric(nrow(x_new)))
  colnames(preds) <- tau_labels(object$tau)
  preds
}

#' @export
print.tuned_lambda_quantile <- function(x, ...) {
  cat("Quantile-lasso tuning\n")
  cat("  tau:", format(x$tau), "\n")
  cat("  method:", x$method, "\n")
  cat("  rule:", x$rule, "\n")
  cat("  lambda inflation:", format(x$lambda_inflation, digits = 4), "\n")
  if (!is.na(x$folds[[1]])) {
    cat("  folds:", x$folds, "\n")
    cat("  repeats:", x$repeats, "\n")
  }
  cat("  selected factor:", format(x$factor, digits = 4), "\n")
  cat("  score:", format(x$score, digits = 5), "\n")
  if (is.finite(x$se)) {
    cat("  standard error:", format(x$se, digits = 5), "\n")
  }
  invisible(x)
}

#' @export
print.tuned_lambda_quantile_multi <- function(x, ...) {
  cat("Quantile-lasso tuning\n")
  cat("  tau values:", paste(format(x$tau), collapse = ", "), "\n")
  for (label in names(x$results)) {
    res <- x$results[[label]]
    cat(
      " ",
      label,
      ": factor ",
      format(res$factor, digits = 4),
      ", score ",
      format(res$score, digits = 5),
      ", rule ",
      res$rule,
      "\n",
      sep = ""
    )
  }
  invisible(x)
}

#' @export
summary.tuned_lambda_quantile <- function(object, ...) {
  data.frame(
    tau = object$tau,
    factor = object$factors,
    score = unname(object$scores),
    se = unname(object$se_scores),
    rule = object$rule,
    lambda_inflation = object$lambda_inflation,
    selected = object$factors == object$selected_factor,
    row.names = NULL
  )
}

#' @export
summary.tuned_lambda_quantile_multi <- function(object, ...) {
  do.call(
    rbind,
    lapply(
      object$results,
      function(res) {
        summary.tuned_lambda_quantile(res)
      }
    )
  )
}

format_lambda_summary <- function(lambda) {
  if (is.null(lambda)) {
    return("quantreg default")
  }
  if (is.list(lambda)) {
    return("per-tau list")
  }
  lambda <- as.numeric(lambda)
  if (length(lambda) <= 3L) {
    return(paste(format(round(lambda, 4), nsmall = 4), collapse = ", "))
  }
  sprintf(
    "vector[%d], range [%0.4f, %0.4f]",
    length(lambda),
    min(lambda),
    max(lambda)
  )
}

format_screening_summary <- function(screen, screened_predictors, predictors) {
  screened_n <- length(screened_predictors %||% predictors)
  total_n <- length(predictors)
  if (identical(screen, "none") || screened_n >= total_n) {
    return("none")
  }
  sprintf("%s (%d/%d retained)", screen, screened_n, total_n)
}
