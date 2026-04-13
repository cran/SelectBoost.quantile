#' Default validation scenarios for quantile-selection benchmarks
#'
#' `default_quantile_benchmark_scenarios()` returns a named list of simulation
#' scenarios covering moderate and strong correlation, block dependence,
#' high-dimensional designs, and misspecified noise. The output is designed to
#' feed directly into [`benchmark_quantile_selection()`].
#'
#' @param tau Quantile levels to include in the validation grid. Each regime is
#'   expanded over these values.
#' @param regimes Character vector selecting which regimes to include.
#'
#' @return A named list of scenario specifications.
#'
#' @examples
#' scenarios <- default_quantile_benchmark_scenarios(
#'   tau = c(0.25, 0.5),
#'   regimes = c("moderate_corr", "heavy_tail")
#' )
#' names(scenarios)
#'
#' @export
default_quantile_benchmark_scenarios <- function(tau = c(0.25, 0.5, 0.75),
                                                 regimes = c(
                                                   "moderate_corr",
                                                   "high_corr",
                                                   "block_corr",
                                                   "high_dim",
                                                   "heavy_tail",
                                                   "heteroskedastic"
                                                 )) {
  tau <- normalize_tau(tau)
  regimes <- match.arg(
    regimes,
    choices = c(
      "moderate_corr",
      "high_corr",
      "block_corr",
      "high_dim",
      "heavy_tail",
      "heteroskedastic"
    ),
    several.ok = TRUE
  )

  templates <- list(
    moderate_corr = list(
      n = 120,
      p = 40,
      active = 1:6,
      beta = c(2, 1.75, -1.5, 1.25, -1, 0.75),
      rho = 0.6,
      correlation = "toeplitz",
      error = "gaussian"
    ),
    high_corr = list(
      n = 120,
      p = 40,
      active = 1:6,
      beta = c(2, 1.75, -1.5, 1.25, -1, 0.75),
      rho = 0.85,
      correlation = "toeplitz",
      error = "gaussian"
    ),
    block_corr = list(
      n = 120,
      p = 48,
      active = 1:6,
      beta = c(2, 1.75, -1.5, 1.25, -1, 0.75),
      rho = 0.8,
      correlation = "block",
      block_size = 8,
      error = "gaussian"
    ),
    high_dim = list(
      n = 80,
      p = 120,
      active = 1:6,
      beta = c(2, 1.75, -1.5, 1.25, -1, 0.75),
      rho = 0.7,
      correlation = "toeplitz",
      error = "gaussian"
    ),
    heavy_tail = list(
      n = 120,
      p = 40,
      active = 1:6,
      beta = c(2, 1.75, -1.5, 1.25, -1, 0.75),
      rho = 0.6,
      correlation = "toeplitz",
      error = "student",
      error_df = 3
    ),
    heteroskedastic = list(
      n = 120,
      p = 40,
      active = 1:6,
      beta = c(2, 1.75, -1.5, 1.25, -1, 0.75),
      rho = 0.6,
      correlation = "toeplitz",
      error = "heteroskedastic",
      heteroskedastic_strength = 1
    )
  )

  scenarios <- vector("list", length(regimes) * length(tau))
  names(scenarios) <- character(length(scenarios))
  idx <- 1L

  for (regime in regimes) {
    template <- templates[[regime]]
    for (tau_i in tau) {
      scenario_name <- paste0(regime, "_tau_", benchmark_tau_suffix(tau_i))
      scenario <- c(template, list(tau = tau_i, name = scenario_name))
      scenarios[[idx]] <- scenario
      names(scenarios)[idx] <- scenario_name
      idx <- idx + 1L
    }
  }

  scenarios
}

#' Benchmark quantile-selection methods on correlated designs
#'
#' `benchmark_quantile_selection()` runs a reproducible simulation study over a
#' set of scenarios and compares three selectors:
#'
#' - `"lasso"`: plain `quantreg::rq.fit.lasso()` support,
#' - `"lasso_tuned"`: quantile lasso with [`tune_lambda_quantile()`],
#' - `"selectboost"`: stable support extracted from [`selectboost_quantile()`].
#'
#' Each row in the returned benchmark table records support recovery, false
#' discoveries, runtime, and failure status for one scenario, replication, and
#' method.
#'
#' @param scenarios Named list of scenario specifications. Each entry is passed
#'   to [`simulate_quantile_data()`]. Use
#'   [`default_quantile_benchmark_scenarios()`] for a ready-made validation
#'   grid.
#' @param methods Methods to benchmark. Supported values are `"lasso"`,
#'   `"lasso_tuned"`, and `"selectboost"`.
#' @param replications Number of Monte Carlo replications per scenario.
#' @param threshold Selection-frequency threshold used when extracting the
#'   stable support from `selectboost_quantile()`.
#' @param selection_metric Summary score used when extracting the stable support
#'   from `selectboost_quantile()`. `"hybrid"` combines stability and fitted
#'   effect size, while `"frequency"` uses mean path frequency alone.
#' @param selectboost_args Additional named arguments passed to
#'   [`selectboost_quantile()`] for the `"selectboost"` method.
#' @param tuned_args Additional named arguments passed to
#'   [`tune_lambda_quantile()`] for the `"lasso_tuned"` method.
#' @param lasso_args Additional named arguments passed to
#'   [`quantile_lasso_selector()`] for the `"lasso"` method.
#' @param standardize Should the lasso baselines use the same standardized
#'   design as `selectboost_quantile()`?
#' @param eps Numerical tolerance used to turn coefficients into selections.
#' @param seed Optional random seed.
#' @param verbose Should progress messages be emitted?
#'
#' @return An object of class `"benchmark_quantile_selection"` with raw
#'   per-replication results in `results`.
#'
#' @examples
#' scenarios <- default_quantile_benchmark_scenarios(
#'   tau = 0.5,
#'   regimes = "moderate_corr"
#' )
#' bench <- benchmark_quantile_selection(
#'   scenarios = scenarios,
#'   replications = 1,
#'   selectboost_args = list(B = 2, step_num = 1, tune_lambda = "bic", nlambda = 3),
#'   tuned_args = list(method = "bic", nlambda = 3),
#'   verbose = FALSE,
#'   seed = 1
#' )
#' summary(bench)
#'
#' @export
benchmark_quantile_selection <- function(
  scenarios = default_quantile_benchmark_scenarios(),
  methods = c("lasso", "lasso_tuned", "selectboost"),
  replications = 20,
  threshold = 0.55,
  selection_metric = c("hybrid", "frequency"),
  selectboost_args = list(
    B = 20,
    step_num = 0.25,
    screen = "auto",
    tune_lambda = "cv",
    lambda_rule = "one_se",
    lambda_inflation = 1.25,
    nlambda = 12,
    folds = 5,
    repeats = 1,
    subsamples = 25,
    sample_fraction = 0.5,
    complementary_pairs = TRUE,
    max_group_size = 15,
    verbose = FALSE
  ),
  tuned_args = list(
    method = "cv",
    rule = "one_se",
    lambda_inflation = 1.25,
    nlambda = 12,
    folds = 5,
    repeats = 1,
    verbose = FALSE
  ),
  lasso_args = list(),
  standardize = TRUE,
  eps = 1e-6,
  seed = NULL,
  verbose = interactive()
) {
  call <- match.call()
  methods <- normalize_benchmark_methods(methods)
  selection_metric <- match.arg(selection_metric)
  scenarios <- validate_benchmark_scenarios(scenarios)

  if (length(replications) != 1L ||
      !is.finite(replications) ||
      replications < 1L ||
      replications != as.integer(replications)) {
    stop("`replications` must be a positive integer.", call. = FALSE)
  }
  if (length(threshold) != 1L || !is.finite(threshold) || threshold < 0 || threshold > 1) {
    stop("`threshold` must be a scalar in [0, 1].", call. = FALSE)
  }

  with_preserved_seed(seed, {
    rows <- vector("list", length(scenarios) * replications * length(methods))
    row_idx <- 1L

    for (scenario_name in names(scenarios)) {
      scenario <- scenarios[[scenario_name]]
      if (verbose) {
        message("benchmark_quantile_selection: scenario ", scenario_name)
      }

      for (rep in seq_len(replications)) {
        simulation_seed <- sample.int(.Machine$integer.max, 1L)
        sim_args <- scenario
        sim_args$name <- NULL
        sim_args$seed <- simulation_seed
        sim <- do.call(simulate_quantile_data, sim_args)

        for (method in methods) {
          if (verbose) {
            message(
              sprintf(
                "benchmark_quantile_selection: %s replication %d/%d method %s",
                scenario_name,
                rep,
                replications,
                method
              )
            )
          }

          support_fit <- benchmark_method_support(
            method = method,
            sim = sim,
            threshold = threshold,
            selection_metric = selection_metric,
            selectboost_args = selectboost_args,
            tuned_args = tuned_args,
            lasso_args = lasso_args,
            standardize = standardize,
            eps = eps
          )
          metrics <- compute_support_metrics(
            support = support_fit$support,
            truth = sim$active,
            runtime_sec = support_fit$runtime_sec,
            success = support_fit$success
          )

          rows[[row_idx]] <- data.frame(
            scenario = scenario_name,
            replication = rep,
            simulation_seed = simulation_seed,
            tau = sim$tau,
            method = method,
            n = nrow(sim$x),
            p = ncol(sim$x),
            rho = sim$rho,
            correlation = sim$correlation,
            error = sim$error,
            truth_size = length(sim$active),
            support_size = metrics$support_size,
            tp = metrics$tp,
            fp = metrics$fp,
            fn = metrics$fn,
            tpr = metrics$tpr,
            precision = metrics$precision,
            fdr = metrics$fdr,
            runtime_sec = metrics$runtime_sec,
            success = support_fit$success,
            error_message = support_fit$error_message %||% NA_character_,
            support = I(list(metrics$support)),
            stringsAsFactors = FALSE
          )
          row_idx <- row_idx + 1L
        }
      }
    }

    structure(
      list(
        results = do.call(rbind, rows),
        scenarios = scenarios,
        methods = methods,
        replications = replications,
        threshold = threshold,
        selection_metric = selection_metric,
        seed = seed,
        call = call
      ),
      class = "benchmark_quantile_selection"
    )
  })
}

#' @export
print.benchmark_quantile_selection <- function(x, ...) {
  cat("Quantile-selection benchmark\n")
  cat("  scenarios:", length(x$scenarios), "\n")
  cat("  replications:", x$replications, "\n")
  cat("  methods:", paste(x$methods, collapse = ", "), "\n")
  cat("  rows:", nrow(x$results), "\n")

  summary_table <- summary(x)
  keep <- c(
    "scenario",
    "tau",
    "method",
    "mean_tpr",
    "mean_fdr",
    "failure_rate",
    "support_stability",
    "mean_runtime_sec"
  )
  print(utils::head(summary_table[, keep, drop = FALSE], 10), row.names = FALSE)
  if (nrow(summary_table) > 10L) {
    cat("  full summary available via summary(x)\n")
  }
  invisible(x)
}

#' Summarize a quantile-selection benchmark
#'
#' @param object A [`benchmark_quantile_selection()`] object.
#' @param ... Unused.
#'
#' @return A data frame with one row per scenario, quantile level, and method.
#' @export
summary.benchmark_quantile_selection <- function(object, ...) {
  results <- object$results
  groups <- split(
    results,
    list(
      results$scenario,
      results$tau,
      results$method
    ),
    drop = TRUE
  )

  summary_rows <- lapply(
    groups,
    function(group) {
      data.frame(
        scenario = group$scenario[[1]],
        tau = group$tau[[1]],
        method = group$method[[1]],
        replications = nrow(group),
        mean_tp = safe_mean(group$tp),
        mean_fp = safe_mean(group$fp),
        mean_fn = safe_mean(group$fn),
        mean_support_size = safe_mean(group$support_size),
        mean_tpr = safe_mean(group$tpr),
        mean_precision = safe_mean(group$precision),
        mean_fdr = safe_mean(group$fdr),
        mean_runtime_sec = mean(group$runtime_sec),
        sd_runtime_sec = stats::sd(group$runtime_sec),
        failure_rate = mean(!group$success),
        support_stability = mean_pairwise_jaccard(group$support[group$success]),
        stringsAsFactors = FALSE
      )
    }
  )

  out <- do.call(rbind, summary_rows)
  rownames(out) <- NULL
  out[order(out$scenario, out$tau, out$method), , drop = FALSE]
}

normalize_benchmark_methods <- function(methods) {
  methods <- unique(as.character(methods))
  choices <- c("lasso", "lasso_tuned", "selectboost")
  if (!length(methods) || any(!methods %in% choices)) {
    stop(
      sprintf(
        "`methods` must be drawn from: %s",
        paste(choices, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  methods
}

validate_benchmark_scenarios <- function(scenarios) {
  if (!is.list(scenarios) || !length(scenarios)) {
    stop("`scenarios` must be a non-empty list.", call. = FALSE)
  }

  scenario_names <- names(scenarios)
  if (is.null(scenario_names)) {
    scenario_names <- rep("", length(scenarios))
  }

  expanded <- list()
  for (i in seq_along(scenarios)) {
    scenario <- scenarios[[i]]
    if (!is.list(scenario)) {
      stop("Each benchmark scenario must be a named list.", call. = FALSE)
    }

    base_name <- scenario_names[[i]]
    if (!nzchar(base_name)) {
      base_name <- scenario$name %||% paste0("scenario_", i)
    }

    if (is.null(scenario$tau)) {
      stop("Each benchmark scenario must define `tau`.", call. = FALSE)
    }

    tau <- normalize_tau(scenario$tau)
    for (tau_i in tau) {
      name_i <- if (length(tau) == 1L) {
        base_name
      } else {
        paste0(base_name, "_tau_", benchmark_tau_suffix(tau_i))
      }
      scenario_i <- scenario
      scenario_i$tau <- tau_i
      scenario_i$name <- name_i
      expanded[[name_i]] <- scenario_i
    }
  }

  expanded
}

benchmark_method_support <- function(method,
                                     sim,
                                     threshold,
                                     selection_metric,
                                     selectboost_args,
                                     tuned_args,
                                     lasso_args,
                                     standardize,
                                     eps) {
  support <- character(0)
  success <- TRUE
  error_message <- NULL
  timing <- system.time(
    tryCatch(
      {
        support <- switch(
          method,
          lasso = benchmark_plain_lasso_support(
            x = sim$x,
            y = sim$y,
            tau = sim$tau,
            lasso_args = lasso_args,
            standardize = standardize,
            eps = eps
          ),
          lasso_tuned = benchmark_tuned_lasso_support(
            x = sim$x,
            y = sim$y,
            tau = sim$tau,
            tuned_args = tuned_args,
            standardize = standardize,
            eps = eps
          ),
          selectboost = benchmark_selectboost_support(
            x = sim$x,
            y = sim$y,
            tau = sim$tau,
            threshold = threshold,
            selection_metric = selection_metric,
            selectboost_args = selectboost_args,
            standardize = standardize,
            eps = eps
          )
        )
      },
      error = function(e) {
        success <<- FALSE
        error_message <<- conditionMessage(e)
      }
    )
  )

  list(
    support = sort(unique(as.character(support))),
    runtime_sec = unname(timing[["elapsed"]]),
    success = success,
    error_message = error_message
  )
}

benchmark_plain_lasso_support <- function(x,
                                          y,
                                          tau,
                                          lasso_args,
                                          standardize,
                                          eps) {
  prepared <- prepare_design(x, y, standardize = standardize)
  args <- list(
    x = prepared$x_model,
    y = prepared$y,
    tau = tau,
    lambda = NULL
  )
  args[names(lasso_args)] <- lasso_args

  coef_model <- do.call(quantile_lasso_selector, args)
  coef_model <- align_coefficients(coef_model, prepared$names)
  coef_original <- back_transform_coefficients(
    coef_model,
    center = prepared$center,
    scale = prepared$scale,
    standardize = standardize
  )
  support_from_coefficients(coef_original, eps = eps)
}

benchmark_tuned_lasso_support <- function(x,
                                          y,
                                          tau,
                                          tuned_args,
                                          standardize,
                                          eps) {
  tune_defaults <- list(
    x = x,
    y = y,
    tau = tau,
    standardize = standardize,
    eps = eps,
    verbose = FALSE
  )
  tune_defaults[names(tuned_args)] <- tuned_args
  tuned <- do.call(tune_lambda_quantile, tune_defaults)

  prepared <- prepare_design(x, y, standardize = standardize)
  coef_model <- quantile_lasso_selector(
    x = prepared$x_model,
    y = prepared$y,
    tau = tau,
    lambda = tuned$lambda
  )
  coef_model <- align_coefficients(coef_model, prepared$names)
  coef_original <- back_transform_coefficients(
    coef_model,
    center = prepared$center,
    scale = prepared$scale,
    standardize = standardize
  )
  support_from_coefficients(coef_original, eps = eps)
}

benchmark_selectboost_support <- function(x,
                                          y,
                                          tau,
                                          threshold,
                                          selection_metric,
                                          selectboost_args,
                                          standardize,
                                          eps) {
  sb_defaults <- list(
    x = x,
    y = y,
    tau = tau,
    standardize = standardize,
    eps = eps,
    verbose = FALSE
  )
  sb_defaults[names(selectboost_args)] <- selectboost_args
  fit <- do.call(selectboost_quantile, sb_defaults)
  summary(
    fit,
    threshold = threshold,
    tau = tau,
    selection_metric = selection_metric
  )$stable_support
}

support_from_coefficients <- function(coef, eps = 1e-6) {
  keep <- abs(coef[names(coef) != "(Intercept)"]) > eps
  names(keep)[keep]
}

compute_support_metrics <- function(support, truth, runtime_sec, success = TRUE) {
  support <- sort(unique(as.character(support)))
  truth <- sort(unique(as.character(truth)))

  if (!isTRUE(success)) {
    return(
      list(
        support = support,
        support_size = NA_real_,
        tp = NA_real_,
        fp = NA_real_,
        fn = NA_real_,
        tpr = NA_real_,
        precision = NA_real_,
        fdr = NA_real_,
        runtime_sec = runtime_sec
      )
    )
  }

  tp <- length(intersect(support, truth))
  fp <- length(setdiff(support, truth))
  fn <- length(setdiff(truth, support))
  support_size <- length(support)

  list(
    support = support,
    support_size = support_size,
    tp = tp,
    fp = fp,
    fn = fn,
    tpr = if (length(truth)) tp / length(truth) else NA_real_,
    precision = if (support_size) tp / support_size else NA_real_,
    fdr = if (support_size) fp / support_size else 0,
    runtime_sec = runtime_sec
  )
}

mean_pairwise_jaccard <- function(supports) {
  if (length(supports) < 2L) {
    return(NA_real_)
  }

  pairs <- utils::combn(seq_along(supports), 2L)
  values <- apply(
    pairs,
    2L,
    function(idx) {
      left <- unique(as.character(supports[[idx[[1L]]]]))
      right <- unique(as.character(supports[[idx[[2L]]]]))
      union_size <- length(union(left, right))
      if (!union_size) {
        return(1)
      }
      length(intersect(left, right)) / union_size
    }
  )
  mean(values)
}

safe_mean <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }
  mean(x, na.rm = TRUE)
}

benchmark_tau_suffix <- function(tau) {
  tau_chr <- formatC(tau, digits = 4, format = "f")
  tau_chr <- sub("0+$", "", tau_chr)
  tau_chr <- sub("\\.$", "", tau_chr)
  gsub("\\.", "_", tau_chr)
}
