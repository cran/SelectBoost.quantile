resolve_screen_method <- function(screen) {
  if (is.character(screen) && length(screen) == 1L) {
    return(screen)
  }
  if (is.function(screen)) {
    return(screen)
  }
  stop("`screen` must be a function or one of 'auto', 'none', 'quantile_rank'.", call. = FALSE)
}

default_screen_size <- function(n, p) {
  min(p, max(20L, ceiling(2 * n / log(max(n, 2)))))
}

quantile_rank_screen_scores <- function(x, y, tau) {
  x <- as.matrix(x)
  tau <- normalize_tau(tau)

  score_one_tau <- function(tau_i) {
    intercept <- stats::quantile(y, probs = tau_i, names = FALSE, type = 7)
    psi <- tau_i - as.numeric(y <= intercept)
    abs(drop(crossprod(x, psi)))
  }

  scores <- vapply(tau, score_one_tau, numeric(ncol(x)))
  if (is.matrix(scores)) {
    scores <- rowMeans(scores)
  }
  stats::setNames(as.numeric(scores), colnames(x))
}

normalize_screen_keep <- function(screen_keep, predictor_names, screen_size) {
  p <- length(predictor_names)

  if (is.logical(screen_keep)) {
    if (length(screen_keep) != p) {
      stop("Logical screen results must have one entry per predictor.", call. = FALSE)
    }
    keep <- which(screen_keep)
  } else if (is.character(screen_keep)) {
    keep <- match(unique(screen_keep), predictor_names, nomatch = 0L)
  } else {
    keep <- as.integer(screen_keep)
    keep <- keep[is.finite(keep)]
  }

  keep <- sort(unique(keep[keep >= 1L & keep <= p]))
  if (!length(keep)) {
    stop("Screening removed every predictor.", call. = FALSE)
  }

  if (!is.null(screen_size) && length(keep) > screen_size) {
    keep <- keep[seq_len(screen_size)]
  }
  keep
}

subset_prepared_design <- function(prepared, keep) {
  keep <- sort(unique(as.integer(keep)))
  list(
    x_raw = prepared$x_raw[, keep, drop = FALSE],
    x_model = prepared$x_model[, keep, drop = FALSE],
    x_selectboost = prepared$x_selectboost[, keep, drop = FALSE],
    y = prepared$y,
    names = prepared$names[keep],
    dropped = prepared$dropped,
    center = prepared$center[prepared$names[keep]],
    scale = prepared$scale[prepared$names[keep]]
  )
}

expand_coefficients_to_predictors <- function(coef, predictors) {
  predictors <- as.character(predictors)
  out <- stats::setNames(c(0, rep(0, length(predictors))), c("(Intercept)", predictors))
  shared <- intersect(names(coef), names(out))
  out[shared] <- coef[shared]
  out
}

expand_lambda_to_predictors <- function(lambda, predictors) {
  predictors <- as.character(predictors)
  out <- stats::setNames(c(0, rep(0, length(predictors))), c("(Intercept)", predictors))
  shared <- intersect(names(lambda), names(out))
  out[shared] <- lambda[shared]
  out
}

expand_frequency_matrix <- function(freq, predictors) {
  out <- matrix(
    0,
    nrow = nrow(freq),
    ncol = length(predictors),
    dimnames = list(rownames(freq), predictors)
  )
  shared <- intersect(colnames(freq), predictors)
  out[, shared] <- freq[, shared, drop = FALSE]
  out
}

apply_screening <- function(prepared,
                            tau,
                            screen = "none",
                            screen_size = NULL,
                            verbose = FALSE) {
  screen_method <- resolve_screen_method(screen)
  full_names <- prepared$names
  p <- length(full_names)
  n <- nrow(prepared$x_model)

  if (identical(screen_method, "auto")) {
    screen_method <- if (p > n || !is.null(screen_size)) "quantile_rank" else "none"
  }

  if (is.null(screen_size) && !identical(screen_method, "none")) {
    screen_size <- default_screen_size(n = n, p = p)
  }

  if (!is.null(screen_size)) {
    screen_size <- as.integer(screen_size[[1]])
    if (!is.finite(screen_size) || screen_size < 1L) {
      stop("`screen_size` must be a positive integer.", call. = FALSE)
    }
    screen_size <- min(screen_size, p)
  }

  if (identical(screen_method, "none") || is.null(screen_size) || screen_size >= p) {
    return(
      list(
        prepared = prepared,
        keep = seq_len(p),
        screen = "none",
        screen_size = p,
        scores = stats::setNames(rep(NA_real_, p), full_names),
        screened = full_names,
        screened_out = character(0)
      )
    )
  }

  if (verbose) {
    message(
      sprintf(
        "selectboost_quantile: screening %d predictors down to %d with %s",
        p,
        screen_size,
        if (is.function(screen_method)) "function" else screen_method
      )
    )
  }

  if (is.function(screen_method)) {
    screen_keep <- screen_method(
      x = prepared$x_selectboost,
      y = prepared$y,
      tau = tau,
      screen_size = screen_size
    )
    scores <- stats::setNames(rep(NA_real_, p), full_names)
  } else if (identical(screen_method, "quantile_rank")) {
    scores <- quantile_rank_screen_scores(prepared$x_selectboost, prepared$y, tau = tau)
    screen_keep <- order(scores, decreasing = TRUE)[seq_len(screen_size)]
  } else {
    stop("Unknown screening method.", call. = FALSE)
  }

  keep <- normalize_screen_keep(screen_keep, predictor_names = full_names, screen_size = screen_size)
  kept_names <- full_names[keep]

  list(
    prepared = subset_prepared_design(prepared, keep),
    keep = keep,
    screen = if (is.function(screen_method)) "function" else screen_method,
    screen_size = length(keep),
    scores = scores,
    screened = kept_names,
    screened_out = setdiff(full_names, kept_names)
  )
}
