#' SelectBoost-style quantile regression
#'
#' `selectboost_quantile()` adapts the core SelectBoost workflow to sparse
#' quantile regression:
#'
#' 1. build a centered, unit-norm design as in `SelectBoost::boost.normalize()`,
#' 2. compute correlation neighborhoods along a `c0` path,
#' 3. fit a directional distribution to each variable's sign-aligned
#'    neighborhood in the sample hyperplane,
#' 4. draw perturbed predictors from those fitted directional models,
#' 5. refit penalized quantile regression and aggregate selection frequencies.
#'
#' This version keeps the public API stable while separating the internals into
#' explicit preprocessing, grouping, directional perturbation, and tuning
#' stages.
#'
#' @param x Numeric design matrix or a formula.
#' @param y Numeric response vector when `x` is a matrix.
#' @param tau Quantile level in `(0, 1)`. Can be a vector.
#' @param B Number of perturbation replicates for each `c0` threshold.
#' @param c0_seq Optional decreasing sequence of correlation thresholds. When
#'   `NULL`, it is computed from empirical correlation quantiles using
#'   `step_num`.
#' @param step_num Step size used to build the default `c0` path.
#' @param group Grouping rule used to convert the absolute correlation matrix and
#'   threshold `c0` into a list of neighborhoods, one per variable. Can be a
#'   function or the name of one. Functions must accept `(abs_corr, c0)`.
#' @param max_group_size Optional cap on the size of each correlation
#'   neighborhood. When supplied, only the strongest absolute correlations are
#'   retained within each variable's group.
#' @param screen Screening rule applied before the SelectBoost loop. `"auto"`
#'   enables tau-aware rank screening when `p > n`, `"none"` disables screening,
#'   and `"quantile_rank"` always uses the built-in rank-score screen. Functions
#'   must accept `(x, y, tau, screen_size)`.
#' @param screen_size Optional number of predictors retained after screening.
#' @param lambda Optional lasso penalty supplied to
#'   [quantreg::rq.fit.lasso()]. A scalar applies a common slope penalty, while
#'   a full penalty vector can also be supplied. When `tau` has length greater
#'   than one, `lambda` can also be a list with one entry per `tau`.
#' @param tune_lambda One of `"none"`, `"cv"`, or `"bic"`. When not `"none"`,
#'   the package tunes a penalty profile once on the original design and reuses
#'   it for all perturbations.
#' @param lambda_rule Selection rule used after tuning. `"min"` takes the best
#'   tuning score, while `"one_se"` applies the one-standard-error rule when
#'   `tune_lambda = "cv"`.
#' @param lambda_factors Optional positive multipliers applied to the default
#'   quantile-lasso penalty profile during tuning.
#' @param lambda_inflation Optional multiplier applied after tuning to favor a
#'   stronger selection penalty.
#' @param nlambda Number of tuning candidates when `lambda_factors` is `NULL`.
#' @param lambda_min_ratio Smallest tuning multiplier used to generate the
#'   default tuning grid.
#' @param folds Number of cross-validation folds when `tune_lambda = "cv"`.
#' @param repeats Number of repeated fold assignments when `tune_lambda = "cv"`.
#' @param subsamples Number of subsample draws used for stability selection.
#'   Values greater than one aggregate selection frequencies across subsamples.
#' @param sample_fraction Fraction of observations drawn in each subsample when
#'   `subsamples > 1`.
#' @param complementary_pairs Should subsamples be generated as complementary
#'   pairs?
#' @param selector Function used to fit the sparse quantile model. It must
#'   accept `(x, y, tau, lambda, ...)` and return a named coefficient vector
#'   including an intercept.
#' @param standardize Should the selector be fitted on the SelectBoost-normalized
#'   design? When `TRUE`, columns are centered and scaled to unit Euclidean norm
#'   before fitting, matching the original package. When `FALSE`, perturbations
#'   are still generated in the normalized space but mapped back to the original
#'   scale before model fitting.
#' @param eps Numerical tolerance used to turn coefficients into selections.
#' @param seed Optional random seed for reproducible perturbations and tuning.
#' @param data Optional data frame used when `x` is a formula.
#' @param subset Optional subset expression used with the formula interface.
#' @param na.action Missing-data handler used with the formula interface.
#' @param verbose Should the routine report progress?
#' @param ... Additional arguments forwarded to `selector`.
#'
#' @return An object of class `"selectboost_quantile"` with components:
#'   `frequencies`, `baseline`, `baseline_standardized`, `c0_seq`, `tau`, `B`,
#'   `lambda`, `lambda_tuning`, `call`, and preprocessing metadata.
#'
#' @examples
#' sim <- simulate_quantile_data(n = 80, p = 12, active = 1:3, seed = 1)
#' fit <- selectboost_quantile(sim$x, sim$y, tau = 0.5, B = 8, seed = 1)
#' print(fit)
#' summary(fit, threshold = 0.6)
#'
#' dat <- data.frame(y = sim$y, sim$x)
#' fit_formula <- selectboost_quantile(
#'   y ~ .,
#'   data = dat,
#'   tau = 0.5,
#'   B = 4,
#'   step_num = 0.5,
#'   seed = 1
#' )
#'
#' @export
selectboost_quantile <- function(x,
                                 y = NULL,
                                 tau = 0.5,
                                 B = 50,
                                 c0_seq = NULL,
                                 step_num = 0.1,
                                 group = group_neighbors,
                                 max_group_size = NULL,
                                 screen = c("auto", "none", "quantile_rank"),
                                 screen_size = NULL,
                                 lambda = NULL,
                                 tune_lambda = c("none", "cv", "bic"),
                                 lambda_rule = c("min", "one_se"),
                                 lambda_factors = NULL,
                                 lambda_inflation = 1,
                                 nlambda = 20,
                                 lambda_min_ratio = 0.05,
                                 folds = 5,
                                 repeats = 1,
                                 subsamples = 1,
                                 sample_fraction = 0.5,
                                 complementary_pairs = FALSE,
                                 selector = quantile_lasso_selector,
                                 standardize = TRUE,
                                 eps = 1e-6,
                                 seed = NULL,
                                 data = NULL,
                                 subset = NULL,
                                 na.action = stats::na.fail,
                                 verbose = interactive(),
                                 ...) {
  tau <- normalize_tau(tau)
  call <- match.call()
  tune_lambda <- match.arg(tune_lambda)
  lambda_rule <- match.arg(lambda_rule)
  if (is.character(screen)) {
    screen <- match.arg(screen)
  }
  selector <- match.fun(selector)
  group_fun <- resolve_group_function(group)
  group_label <- describe_group_function(group)
  lambda_inputs <- split_lambda_input(lambda, tau)
  inputs <- resolve_selectboost_inputs(
    x = x,
    y = y,
    data = data,
    subset = subset,
    na.action = na.action
  )
  prepared_full <- prepare_design(inputs$x, inputs$y, standardize = standardize)
  screening <- apply_screening(
    prepared = prepared_full,
    tau = tau,
    screen = screen,
    screen_size = screen_size,
    verbose = verbose
  )
  prepared <- screening$prepared
  stages <- prepare_selectboost_stages(prepared$x_selectboost)
  c0_seq <- prepare_c0_path(
    corr = stages$corr,
    c0_seq = c0_seq,
    step_num = step_num
  )

  with_preserved_seed(seed, {
    cache <- make_directional_cache()
    tau_results <- stats::setNames(vector("list", length(tau)), tau_labels(tau))

    for (i in seq_along(tau)) {
      tau_i <- tau[[i]]
      lambda_payload <- prepare_lambda_stage(
        x_model = prepared$x_model,
        y_model = prepared$y,
        tau = tau_i,
        lambda = lambda_inputs[[i]],
        tune_lambda = tune_lambda,
        lambda_rule = lambda_rule,
        lambda_factors = lambda_factors,
        lambda_inflation = lambda_inflation,
        nlambda = nlambda,
        lambda_min_ratio = lambda_min_ratio,
        folds = folds,
        repeats = repeats,
        selector = selector,
        variable_names = prepared$names,
        eps = eps,
        verbose = verbose,
        ...
      )

      baseline <- fit_baseline_stage(
        x_model = prepared$x_model,
        y_model = prepared$y,
        tau = tau_i,
        lambda_value = lambda_payload$lambda,
        selector = selector,
        variable_names = prepared$names,
        center = prepared$center,
        scale = prepared$scale,
        standardize = standardize,
        eps = eps,
        ...
      )

      path <- run_selectboost_stability_path(
        x_raw = prepared$x_raw,
        y_model = prepared$y,
        tau = tau_i,
        c0_seq = c0_seq,
        group_fun = group_fun,
        max_group_size = max_group_size,
        B = B,
        subsamples = subsamples,
        sample_fraction = sample_fraction,
        complementary_pairs = complementary_pairs,
        selector = selector,
        lambda_value = lambda_payload$lambda,
        full_predictors = prepared_full$names,
        working_predictors = prepared$names,
        standardize = standardize,
        eps = eps,
        verbose = verbose,
        cache = cache,
        ...
      )
      cache <- if (is.null(path$cache)) cache else path$cache

      tau_results[[i]] <- list(
        frequencies = expand_frequency_matrix(path$frequencies, predictors = prepared_full$names),
        baseline = expand_coefficients_to_predictors(baseline$original_scale, predictors = prepared_full$names),
        baseline_standardized = expand_coefficients_to_predictors(baseline$model_scale, predictors = prepared_full$names),
        lambda = expand_lambda_to_predictors(
          align_lambda_profile(lambda_payload$lambda, variable_names = prepared$names),
          predictors = prepared_full$names
        ),
        lambda_tuning = lambda_payload$tuned
      )
    }

    package_selectboost_quantile_results(
      tau_results = tau_results,
      tau = tau,
      c0_seq = c0_seq,
      B = B,
      eps = eps,
      call = call,
      correlation = stages$corr,
      standardize = standardize,
      group = group_label,
      max_group_size = max_group_size,
      screen = screening$screen,
      screen_size = screening$screen_size,
      screen_scores = screening$scores,
      screened_predictors = screening$screened,
      screened_out = screening$screened_out,
      subsamples = subsamples,
      sample_fraction = if (subsamples > 1L) sample_fraction else 1,
      complementary_pairs = complementary_pairs,
      lambda_rule = lambda_rule,
      lambda_inflation = lambda_inflation,
      directional_cache_size = directional_cache_size(cache),
      predictors = prepared_full$names,
      dropped = prepared_full$dropped,
      center = prepared_full$center,
      scale = prepared_full$scale,
      formula = inputs$formula,
      terms = inputs$terms,
      xlevels = inputs$xlevels,
      contrasts = inputs$contrasts
    )
  })
}

package_selectboost_quantile_results <- function(tau_results,
                                                 tau,
                                                 c0_seq,
                                                 B,
                                                 eps,
                                                 call,
                                                 correlation,
                                                 standardize,
                                                 group,
                                                 max_group_size,
                                                 screen,
                                                 screen_size,
                                                 screen_scores,
                                                 screened_predictors,
                                                 screened_out,
                                                 subsamples,
                                                 sample_fraction,
                                                 complementary_pairs,
                                                 lambda_rule,
                                                 lambda_inflation,
                                                 directional_cache_size,
                                                 predictors,
                                                 dropped,
                                                 center,
                                                 scale,
                                                 formula,
                                                 terms,
                                                 xlevels,
                                                 contrasts) {
  shared <- list(
    c0_seq = c0_seq,
    tau = tau,
    B = B,
    eps = eps,
    call = call,
    correlation = correlation,
    standardize = standardize,
    group = group,
    max_group_size = max_group_size,
    screen = screen,
    screen_size = screen_size,
    screen_scores = screen_scores,
    screened_predictors = screened_predictors,
    screened_out = screened_out,
    subsamples = subsamples,
    sample_fraction = sample_fraction,
    complementary_pairs = complementary_pairs,
    lambda_rule = lambda_rule,
    lambda_inflation = lambda_inflation,
    directional_cache_size = directional_cache_size,
    predictors = predictors,
    dropped = dropped,
    center = center,
    scale = scale,
    formula = formula,
    terms = terms,
    xlevels = xlevels,
    contrasts = contrasts
  )

  if (length(tau) == 1L) {
    res <- tau_results[[1]]
    return(
      structure(
        c(
          list(
            frequencies = res$frequencies,
            baseline = res$baseline,
            baseline_standardized = res$baseline_standardized,
            lambda = res$lambda,
            lambda_tuning = res$lambda_tuning
          ),
          shared
        ),
        class = "selectboost_quantile"
      )
    )
  }

  structure(
    c(
      list(
        frequencies = lapply(tau_results, `[[`, "frequencies"),
        baseline = lapply(tau_results, `[[`, "baseline"),
        baseline_standardized = lapply(tau_results, `[[`, "baseline_standardized"),
        lambda = lapply(tau_results, `[[`, "lambda"),
        lambda_tuning = package_tuned_lambda_results(lapply(tau_results, `[[`, "lambda_tuning"), tau)
      ),
      shared
    ),
    class = "selectboost_quantile"
  )
}

#' Sparse quantile-regression selector
#'
#' A thin wrapper around [quantreg::rq.fit.lasso()] that always includes an
#' unpenalized intercept and returns a named coefficient vector.
#'
#' @param x Numeric design matrix.
#' @param y Numeric response vector.
#' @param tau Quantile level in `(0, 1)`.
#' @param lambda Optional lasso penalty. A scalar applies the same penalty to
#'   every slope, while a vector may be supplied either for the slopes alone or
#'   for the full coefficient vector including the intercept.
#' @param ... Reserved for future selector variants.
#'
#' @return A named coefficient vector.
#'
#' @export
quantile_lasso_selector <- function(x, y, tau = 0.5, lambda = NULL, ...) {
  x <- as.matrix(x)
  design <- cbind("(Intercept)" = 1, x)
  lambda_full <- normalize_lambda(lambda, p = ncol(design))
  fit <- quantreg::rq.fit.lasso(
    x = design,
    y = y,
    tau = tau,
    lambda = lambda_full
  )
  fit$coefficients
}

prepare_selectboost_stages <- function(x_selectboost) {
  corr <- correlation_matrix(x_selectboost)
  basis <- selectboost_basis(nrow(x_selectboost))
  list(
    corr = corr,
    abs_corr = abs(corr),
    corr_sign = correlation_sign_matrix(corr),
    basis = basis,
    projected = project_design(x_selectboost, basis)
  )
}

prepare_c0_path <- function(corr, c0_seq = NULL, step_num = 0.1) {
  if (is.null(c0_seq)) {
    default_c0_seq(corr, step_num = step_num)
  } else {
    sanitize_c0_seq(c0_seq)
  }
}

prepare_lambda_stage <- function(x_model,
                                 y_model,
                                 tau,
                                 lambda,
                                 tune_lambda,
                                 lambda_rule,
                                 lambda_factors,
                                 lambda_inflation,
                                 nlambda,
                                 lambda_min_ratio,
                                 folds,
                                 repeats,
                                 selector,
                                 variable_names,
                                 eps,
                                 verbose,
                                 ...) {
  if (identical(tune_lambda, "none")) {
    return(
      list(
        lambda = align_lambda_profile(lambda, variable_names = variable_names),
        tuned = NULL
      )
    )
  }
  if (!is.null(lambda)) {
    stop("Use either `lambda` or `tune_lambda`, not both.", call. = FALSE)
  }

  tuned <- tune_lambda_quantile_internal(
    x = x_model,
    y = y_model,
    tau = tau,
    method = tune_lambda,
    rule = lambda_rule,
    lambda_factors = lambda_factors,
    lambda_inflation = lambda_inflation,
    nlambda = nlambda,
    lambda_min_ratio = lambda_min_ratio,
    folds = folds,
    repeats = repeats,
    selector = selector,
    eps = eps,
    verbose = verbose,
    ...
  )

  list(
    lambda = align_lambda_profile(tuned$lambda, variable_names = variable_names),
    tuned = tuned
  )
}

fit_baseline_stage <- function(x_model,
                               y_model,
                               tau,
                               lambda_value,
                               selector,
                               variable_names,
                               center,
                               scale,
                               standardize,
                               eps,
                               ...) {
  coef_model <- selector(
    x = x_model,
    y = y_model,
    tau = tau,
    lambda = lambda_value,
    ...
  )
  coef_model <- align_coefficients(coef_model, variable_names)

  list(
    model_scale = coef_model,
    original_scale = back_transform_coefficients(
      coef_model,
      center = center,
      scale = scale,
      standardize = standardize
    ),
    selected = abs(unname(coef_model[variable_names])) > eps
  )
}

run_selectboost_path <- function(x_selectboost,
                                 y_model,
                                 tau,
                                 stages,
                                 c0_seq,
                                 group_fun,
                                 max_group_size = NULL,
                                 B,
                                 selector,
                                 lambda_value,
                                 variable_names,
                                 center,
                                 scale,
                                 standardize,
                                 baseline_selected,
                                 eps,
                                 verbose,
                                 cache = NULL,
                                 ...) {
  if (is.null(cache)) {
    cache <- make_directional_cache()
  }
  frequencies <- matrix(
    0,
    nrow = length(c0_seq),
    ncol = length(variable_names),
    dimnames = list(
      paste0("c0 = ", formatC(c0_seq, digits = 4, format = "f")),
      variable_names
    )
  )

  for (i in seq_along(c0_seq)) {
    c0 <- c0_seq[[i]]
    if (verbose) {
      message(
        sprintf(
          "selectboost_quantile: processing c0 = %.4f (%d/%d)",
          c0,
          i,
          length(c0_seq)
        )
      )
    }

    if (isTRUE(all.equal(c0, 1))) {
      frequencies[i, ] <- as.numeric(baseline_selected)
      next
    }

    groups <- build_groups(
      abs_corr = stages$abs_corr,
      c0 = c0,
      group_fun = group_fun,
      max_group_size = max_group_size
    )
    directional <- fit_directional_neighborhoods(
      projected = stages$projected,
      corr_sign = stages$corr_sign,
      groups = groups,
      cache = cache
    )
    cache <- directional$cache
    frequencies[i, ] <- compute_selection_frequency_step(
      x_selectboost = x_selectboost,
      y_model = y_model,
      tau = tau,
      basis = stages$basis,
      directional_fits = directional$fits,
      B = B,
      selector = selector,
      lambda_value = lambda_value,
      variable_names = variable_names,
      center = center,
      scale = scale,
      standardize = standardize,
      eps = eps,
      ...
    )
  }

  list(
    frequencies = frequencies,
    cache = cache,
    cache_size = directional_cache_size(cache)
  )
}

run_selectboost_stability_path <- function(x_raw,
                                           y_model,
                                           tau,
                                           c0_seq,
                                           group_fun,
                                           max_group_size = NULL,
                                           B,
                                           subsamples = 1L,
                                           sample_fraction = 0.5,
                                           complementary_pairs = FALSE,
                                           selector,
                                           lambda_value,
                                           full_predictors = NULL,
                                           working_predictors,
                                           standardize,
                                           eps,
                                           verbose,
                                           cache = NULL,
                                           ...) {
  index_sets <- make_subsample_indices(
    n = nrow(x_raw),
    subsamples = subsamples,
    sample_fraction = sample_fraction,
    complementary_pairs = complementary_pairs
  )
  reuse_cache <- length(index_sets) == 1L
  if (is.null(cache) && reuse_cache) {
    cache <- make_directional_cache()
  }

  frequencies <- matrix(
    0,
    nrow = length(c0_seq),
    ncol = length(working_predictors),
    dimnames = list(
      paste0("c0 = ", formatC(c0_seq, digits = 4, format = "f")),
      working_predictors
    )
  )

  for (s in seq_along(index_sets)) {
    idx <- index_sets[[s]]
    if (verbose && length(index_sets) > 1L) {
      message(
        sprintf(
          "selectboost_quantile: subsample %d/%d (n = %d)",
          s,
          length(index_sets),
          length(idx)
        )
      )
    }

    prepared <- prepare_design(
      x = x_raw[idx, , drop = FALSE],
      y = y_model[idx],
      standardize = standardize
    )
    stages <- prepare_selectboost_stages(prepared$x_selectboost)
    baseline <- fit_baseline_stage(
      x_model = prepared$x_model,
      y_model = prepared$y,
      tau = tau,
      lambda_value = align_lambda_profile(lambda_value, variable_names = prepared$names),
      selector = selector,
      variable_names = prepared$names,
      center = prepared$center,
      scale = prepared$scale,
      standardize = standardize,
      eps = eps,
      ...
    )
    path <- run_selectboost_path(
      x_selectboost = prepared$x_selectboost,
      y_model = prepared$y,
      tau = tau,
      stages = stages,
      c0_seq = c0_seq,
      group_fun = group_fun,
      max_group_size = max_group_size,
      B = B,
      selector = selector,
      lambda_value = align_lambda_profile(lambda_value, variable_names = prepared$names),
      variable_names = prepared$names,
      center = prepared$center,
      scale = prepared$scale,
      standardize = standardize,
      baseline_selected = baseline$selected,
      eps = eps,
      verbose = verbose && length(index_sets) == 1L,
      cache = if (reuse_cache) cache else NULL,
      ...
    )
    if (reuse_cache) {
      cache <- path$cache
    }

    frequencies <- frequencies + expand_frequency_matrix(
      path$frequencies,
      predictors = working_predictors
    )
  }

  frequencies <- frequencies / length(index_sets)
  list(
    frequencies = frequencies,
    cache = if (reuse_cache) cache else NULL,
    cache_size = if (reuse_cache) directional_cache_size(cache) else NA_integer_
  )
}

compute_selection_frequency_step <- function(x_selectboost,
                                             y_model,
                                             tau,
                                             basis,
                                             directional_fits,
                                             B,
                                             selector,
                                             lambda_value,
                                             variable_names,
                                             center,
                                             scale,
                                             standardize,
                                             eps,
                                             ...) {
  selections <- replicate(
    B,
    {
      x_random_norm <- sample_directional_design(
        x_selectboost = x_selectboost,
        basis = basis,
        directional_fits = directional_fits
      )
      x_perturbed <- restore_perturbed_design(
        x_random_norm = x_random_norm,
        center = center,
        scale = scale,
        standardize = standardize
      )
      coef_model <- selector(
        x = x_perturbed,
        y = y_model,
        tau = tau,
        lambda = lambda_value,
        ...
      )
      coef_model <- align_coefficients(coef_model, variable_names)
      abs(unname(coef_model[variable_names])) > eps
    },
    simplify = "matrix"
  )

  selections <- matrix(
    selections,
    nrow = length(variable_names),
    ncol = B,
    dimnames = list(variable_names, NULL)
  )
  rowMeans(selections)
}
