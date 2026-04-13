#' Tune the lasso penalty for sparse quantile regression
#'
#' `tune_lambda_quantile()` tunes a penalty profile once on the original design
#' and returns the selected penalty vector. The default grid rescales the
#' `quantreg::LassoLambdaHat()` profile rather than using a single scalar, which
#' keeps the tuning step aligned with the underlying quantile-lasso routine.
#'
#' @param x Numeric design matrix or a formula.
#' @param y Numeric response vector when `x` is a matrix.
#' @param tau Quantile level in `(0, 1)`. Can be a vector.
#' @param method One of `"cv"` or `"bic"`.
#' @param rule Selection rule for choosing the tuned penalty from the candidate
#'   grid. `"min"` takes the minimizer of the tuning score, while `"one_se"`
#'   applies the one-standard-error rule when `method = "cv"`.
#' @param lambda_factors Optional positive multipliers applied to the default
#'   penalty profile.
#' @param lambda_inflation Optional multiplier applied after tuning to enforce a
#'   stronger penalty for selection than for prediction.
#' @param nlambda Number of tuning candidates when `lambda_factors` is `NULL`.
#' @param lambda_min_ratio Smallest multiplier in the default grid.
#' @param folds Number of folds when `method = "cv"`.
#' @param repeats Number of repeated fold assignments when `method = "cv"`.
#' @param selector Function used to fit the sparse quantile model.
#' @param standardize Should tuning use the SelectBoost-normalized design?
#' @param eps Numerical tolerance used to count active coefficients for the BIC
#'   heuristic.
#' @param seed Optional random seed.
#' @param data Optional data frame used when `x` is a formula.
#' @param subset Optional subset expression used with the formula interface.
#' @param na.action Missing-data handler used with the formula interface.
#' @param verbose Should tuning report progress?
#' @param ... Additional arguments forwarded to `selector`.
#'
#' @return An object of class `"tuned_lambda_quantile"`.
#'
#' @examples
#' sim <- simulate_quantile_data(n = 60, p = 10, active = 1:3, seed = 2)
#' tuned <- tune_lambda_quantile(
#'   sim$x,
#'   sim$y,
#'   tau = 0.5,
#'   method = "bic",
#'   nlambda = 6
#' )
#' tuned$factor
#'
#' @export
tune_lambda_quantile <- function(x,
                                 y = NULL,
                                 tau = 0.5,
                                 method = c("cv", "bic"),
                                 rule = c("min", "one_se"),
                                 lambda_factors = NULL,
                                 lambda_inflation = 1,
                                 nlambda = 20,
                                 lambda_min_ratio = 0.05,
                                 folds = 5,
                                 repeats = 1,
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
  method <- match.arg(method)
  rule <- match.arg(rule)
  selector <- match.fun(selector)
  inputs <- resolve_selectboost_inputs(
    x = x,
    y = y,
    data = data,
    subset = subset,
    na.action = na.action
  )
  prepared <- prepare_design(inputs$x, inputs$y, standardize = standardize)

  with_preserved_seed(seed, {
    results <- stats::setNames(vector("list", length(tau)), tau_labels(tau))
    for (i in seq_along(tau)) {
      results[[i]] <- tune_lambda_quantile_internal(
        x = prepared$x_model,
        y = prepared$y,
        tau = tau[[i]],
        method = method,
        rule = rule,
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
    }
    package_tuned_lambda_results(results, tau)
  })
}

tune_lambda_quantile_internal <- function(x,
                                          y,
                                          tau,
                                          method,
                                          rule = "min",
                                          lambda_factors = NULL,
                                          lambda_inflation = 1,
                                          nlambda = 20,
                                          lambda_min_ratio = 0.05,
                                          folds = 5,
                                          repeats = 1,
                                          selector = quantile_lasso_selector,
                                          eps = 1e-6,
                                          verbose = FALSE,
                                          ...) {
  rule <- match.arg(rule, c("min", "one_se"))
  if (length(repeats) != 1L || !is.finite(repeats) || repeats < 1 || repeats != as.integer(repeats)) {
    stop("`repeats` must be a positive integer.", call. = FALSE)
  }
  if (length(lambda_inflation) != 1L || !is.finite(lambda_inflation) || lambda_inflation <= 0) {
    stop("`lambda_inflation` must be a positive finite scalar.", call. = FALSE)
  }
  if (identical(rule, "one_se") && !identical(method, "cv")) {
    stop("`rule = 'one_se'` requires `method = 'cv'`.", call. = FALSE)
  }
  base_lambda <- default_lambda_profile(x, tau = tau)
  grid <- build_lambda_candidates(
    base_lambda = base_lambda,
    lambda_factors = lambda_factors,
    nlambda = nlambda,
    lambda_min_ratio = lambda_min_ratio
  )

  fold_ids <- if (identical(method, "cv")) {
    replicate(repeats, make_vfold_ids(nrow(x), folds = folds), simplify = FALSE)
  } else {
    NULL
  }

  candidate_stats <- lapply(
    seq_along(grid$candidates),
    function(i) {
      if (verbose) {
        message(
          sprintf(
            "tune_lambda_quantile: evaluating factor %.4f (%d/%d)",
            grid$factors[[i]],
            i,
            length(grid$candidates)
          )
        )
      }
      evaluate_lambda_candidate(
        x = x,
        y = y,
        tau = tau,
        lambda = grid$candidates[[i]],
        method = method,
        selector = selector,
        eps = eps,
        fold_ids = fold_ids,
        ...
      )
    }
  )
  scores <- vapply(candidate_stats, `[[`, numeric(1), "score")
  se <- vapply(candidate_stats, `[[`, numeric(1), "se")

  best <- select_lambda_candidate(
    scores = scores,
    se = se,
    factors = grid$factors,
    rule = rule
  )
  lambda_selected <- inflate_lambda_profile(
    grid$candidates[[best]],
    lambda_inflation = lambda_inflation
  )
  structure(
    list(
      lambda = lambda_selected,
      selected_factor = grid$factors[[best]],
      factor = grid$factors[[best]] * lambda_inflation,
      score = scores[[best]],
      se = se[[best]],
      scores = stats::setNames(scores, formatC(grid$factors, digits = 4, format = "f")),
      se_scores = stats::setNames(se, formatC(grid$factors, digits = 4, format = "f")),
      factors = grid$factors,
      base_lambda = base_lambda,
      method = method,
      rule = rule,
      lambda_inflation = lambda_inflation,
      folds = if (identical(method, "cv")) folds else NA_integer_,
      repeats = if (identical(method, "cv")) repeats else NA_integer_,
      tau = tau
    ),
    class = "tuned_lambda_quantile"
  )
}

package_tuned_lambda_results <- function(results, tau) {
  if (all(vapply(results, is.null, logical(1)))) {
    return(NULL)
  }
  if (length(tau) == 1L) {
    return(results[[1]])
  }
  structure(
    list(
      results = results,
      tau = tau
    ),
    class = "tuned_lambda_quantile_multi"
  )
}

build_lambda_candidates <- function(base_lambda,
                                    lambda_factors = NULL,
                                    nlambda = 20,
                                    lambda_min_ratio = 0.05) {
  if (is.null(lambda_factors)) {
    if (length(nlambda) != 1L || nlambda < 2L) {
      stop("`nlambda` must be at least 2.", call. = FALSE)
    }
    if (length(lambda_min_ratio) != 1L || lambda_min_ratio <= 0 || lambda_min_ratio > 1) {
      stop("`lambda_min_ratio` must be in (0, 1].", call. = FALSE)
    }
    lambda_factors <- exp(seq(0, log(lambda_min_ratio), length.out = nlambda))
  }
  lambda_factors <- sort(unique(as.numeric(lambda_factors)), decreasing = TRUE)
  if (any(!is.finite(lambda_factors)) || any(lambda_factors <= 0)) {
    stop("`lambda_factors` must contain only positive finite values.", call. = FALSE)
  }

  candidates <- lapply(
    lambda_factors,
    function(factor) {
      lambda <- base_lambda * factor
      lambda[[1]] <- 0
      lambda
    }
  )

  list(factors = lambda_factors, candidates = candidates)
}

make_vfold_ids <- function(n, folds = 5) {
  if (length(folds) != 1L || folds < 2L || folds > n) {
    stop("`folds` must be between 2 and the number of observations.", call. = FALSE)
  }
  sample(rep(seq_len(folds), length.out = n))
}

evaluate_lambda_candidate <- function(x,
                                      y,
                                      tau,
                                      lambda,
                                      method,
                                      selector,
                                      eps,
                                      fold_ids = NULL,
                                      ...) {
  if (identical(method, "cv")) {
    repeat_losses <- vapply(
      fold_ids,
      function(one_split) {
        losses <- vapply(
          sort(unique(one_split)),
          function(fold) {
            train <- one_split != fold
            test <- !train
            coef <- selector(
              x = x[train, , drop = FALSE],
              y = y[train],
              tau = tau,
              lambda = lambda,
              ...
            )
            coef <- align_coefficients(coef, colnames(x))
            pred <- drop(cbind(1, x[test, , drop = FALSE]) %*% coef[c("(Intercept)", colnames(x))])
            mean(check_loss(y[test] - pred, tau = tau))
          },
          numeric(1)
        )
        mean(losses)
      },
      numeric(1)
    )
    return(
      list(
        score = mean(repeat_losses),
        se = if (length(repeat_losses) > 1L) stats::sd(repeat_losses) / sqrt(length(repeat_losses)) else 0
      )
    )
  }

  coef <- selector(
    x = x,
    y = y,
    tau = tau,
    lambda = lambda,
    ...
  )
  coef <- align_coefficients(coef, colnames(x))
  pred <- drop(cbind(1, x) %*% coef[c("(Intercept)", colnames(x))])
  loss <- mean(check_loss(y - pred, tau = tau))
  df <- 1 + sum(abs(coef[colnames(x)]) > eps)
  list(
    score = log(loss + eps) + log(length(y)) * df / length(y),
    se = NA_real_
  )
}

select_lambda_candidate <- function(scores, se, factors, rule = c("min", "one_se")) {
  rule <- match.arg(rule)
  best_min <- which.min(scores)
  if (identical(rule, "min")) {
    return(best_min)
  }

  cutoff <- scores[[best_min]] + se[[best_min]]
  eligible <- which(scores <= cutoff)
  if (!length(eligible)) {
    return(best_min)
  }
  eligible[[which.max(factors[eligible])]]
}

inflate_lambda_profile <- function(lambda, lambda_inflation = 1) {
  lambda <- as.numeric(lambda) * lambda_inflation
  lambda[[1]] <- 0
  lambda
}
