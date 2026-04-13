`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

normalize_tau <- function(tau) {
  tau <- as.numeric(tau)
  if (!length(tau) || any(!is.finite(tau)) || any(tau <= 0) || any(tau >= 1)) {
    stop("`tau` must contain finite values in (0, 1).", call. = FALSE)
  }
  if (anyDuplicated(tau)) {
    stop("`tau` values must be unique.", call. = FALSE)
  }
  tau
}

format_tau_label <- function(tau) {
  tau_chr <- formatC(tau, digits = 4, format = "f")
  tau_chr <- sub("0+$", "", tau_chr)
  tau_chr <- sub("\\.$", "", tau_chr)
  paste0("tau = ", tau_chr)
}

tau_labels <- function(tau) {
  vapply(tau, format_tau_label, character(1))
}

is_multi_tau <- function(x) {
  length(x$tau) > 1L
}

resolve_tau_index <- function(object, tau = NULL) {
  if (!is_multi_tau(object)) {
    return(1L)
  }
  if (is.null(tau)) {
    return(1L)
  }
  which.min(abs(object$tau - tau))
}

resolve_tau_label <- function(object, tau = NULL) {
  if (!is_multi_tau(object)) {
    return(NULL)
  }
  names(object$frequencies)[resolve_tau_index(object, tau = tau)]
}

extract_tau_component <- function(object, field, tau = NULL) {
  value <- object[[field]]
  if (!is_multi_tau(object)) {
    return(value)
  }
  value[[resolve_tau_label(object, tau = tau)]]
}

split_lambda_input <- function(lambda, tau) {
  if (is.null(lambda)) {
    return(rep(list(NULL), length(tau)))
  }
  if (is.list(lambda)) {
    if (length(tau) == 1L && length(lambda) == 1L) {
      return(list(lambda[[1]]))
    }
    if (length(lambda) != length(tau)) {
      stop("When `tau` has length > 1, list `lambda` inputs must match its length.", call. = FALSE)
    }
    return(lambda)
  }
  rep(list(lambda), length(tau))
}

with_preserved_seed <- function(seed, expr) {
  if (is.null(seed)) {
    return(force(expr))
  }

  withr::with_seed(seed, force(expr))
}

resolve_selectboost_inputs <- function(x,
                                       y,
                                       data = NULL,
                                       subset = NULL,
                                       na.action = stats::na.fail) {
  if (inherits(x, "formula")) {
    if (is.null(subset)) {
      mf <- stats::model.frame(
        formula = x,
        data = data,
        na.action = na.action
      )
    } else {
      mf <- stats::model.frame(
        formula = x,
        data = data,
        subset = subset,
        na.action = na.action
      )
    }
    y_vec <- stats::model.response(mf)
    terms <- stats::terms(mf)
    x_mat <- stats::model.matrix(terms, mf)
    intercept <- match("(Intercept)", colnames(x_mat), nomatch = 0L)
    if (intercept > 0L) {
      x_mat <- x_mat[, -intercept, drop = FALSE]
    }
    return(
      list(
        x = x_mat,
        y = y_vec,
        formula = x,
        terms = terms,
        xlevels = extract_xlevels(terms, mf),
        contrasts = attr(x_mat, "contrasts")
      )
    )
  }

  if (is.null(y)) {
    stop("`y` must be supplied when `x` is not a formula.", call. = FALSE)
  }

  list(
    x = x,
    y = y,
    formula = NULL,
    terms = NULL,
    xlevels = NULL,
    contrasts = NULL
  )
}

build_prediction_matrix <- function(object, newdata) {
  if (missing(newdata) || is.null(newdata)) {
    stop("`newdata` must be supplied for prediction.", call. = FALSE)
  }

  if (!is.null(object$formula)) {
    return(build_prediction_matrix_formula(object, newdata))
  }
  build_prediction_matrix_numeric(object, newdata)
}

build_prediction_matrix_formula <- function(object, newdata) {
  terms_no_response <- stats::delete.response(object$terms)
  mf <- stats::model.frame(
    terms_no_response,
    data = newdata,
    na.action = stats::na.pass,
    xlev = object$xlevels
  )
  mm <- stats::model.matrix(
    terms_no_response,
    mf,
    contrasts.arg = object$contrasts
  )
  intercept <- match("(Intercept)", colnames(mm), nomatch = 0L)
  if (intercept > 0L) {
    mm <- mm[, -intercept, drop = FALSE]
  }
  align_prediction_matrix(mm, object$predictors, allow_missing = TRUE)
}

build_prediction_matrix_numeric <- function(object, newdata) {
  x <- as.matrix(newdata)
  storage.mode(x) <- "double"
  if (is.null(colnames(x))) {
    if (ncol(x) != length(object$predictors)) {
      stop("Unnamed `newdata` matrices must have the same number of columns as the training design.", call. = FALSE)
    }
    colnames(x) <- object$predictors
  }
  align_prediction_matrix(x, object$predictors, allow_missing = FALSE)
}

align_prediction_matrix <- function(x, predictors, allow_missing = FALSE) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  out <- matrix(
    0,
    nrow = nrow(x),
    ncol = length(predictors),
    dimnames = list(rownames(x), predictors)
  )
  shared <- intersect(colnames(x), predictors)
  out[, shared] <- x[, shared, drop = FALSE]
  missing <- setdiff(predictors, colnames(x))
  if (length(missing) && !allow_missing) {
    stop(
      sprintf(
        "Missing predictor columns in `newdata`: %s",
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
  out
}

extract_xlevels <- function(terms, mf) {
  data_classes <- attr(terms, "dataClasses")
  if (is.null(data_classes)) {
    return(NULL)
  }
  vars <- names(data_classes)[data_classes %in% c("factor", "ordered")]
  if (!length(vars)) {
    return(NULL)
  }
  stats::setNames(lapply(vars, function(var) levels(mf[[var]])), vars)
}

prepare_design <- function(x, y, standardize = TRUE) {
  x_raw <- as.matrix(x)
  storage.mode(x_raw) <- "double"
  y <- as.numeric(y)

  if (!is.numeric(x_raw)) {
    stop("`x` must be coercible to a numeric matrix.", call. = FALSE)
  }
  if (length(y) != nrow(x_raw)) {
    stop("`x` and `y` must have compatible dimensions.", call. = FALSE)
  }
  if (anyNA(x_raw) || anyNA(y)) {
    stop("Missing values are not supported in this sketch.", call. = FALSE)
  }
  if (nrow(x_raw) < 2L) {
    stop("At least two observations are required.", call. = FALSE)
  }

  if (is.null(colnames(x_raw))) {
    colnames(x_raw) <- paste0("x", seq_len(ncol(x_raw)))
  }

  dropped <- character(0)
  centered <- sweep(x_raw, 2, colMeans(x_raw), FUN = "-")
  norms <- sqrt(colSums(centered ^ 2))
  keep <- norms > sqrt(.Machine$double.eps)
  if (!all(keep)) {
    dropped <- colnames(x_raw)[!keep]
    x_raw <- x_raw[, keep, drop = FALSE]
    centered <- centered[, keep, drop = FALSE]
    norms <- norms[keep]
  }
  if (!ncol(x_raw)) {
    stop("No non-constant predictors remain after preprocessing.", call. = FALSE)
  }

  center <- stats::setNames(colMeans(x_raw), colnames(x_raw))
  scale <- stats::setNames(norms, colnames(x_raw))
  x_selectboost <- sweep(centered, 2, scale, FUN = "/")
  x_model <- if (standardize) x_selectboost else x_raw

  list(
    x_raw = x_raw,
    x_model = x_model,
    x_selectboost = x_selectboost,
    y = y,
    names = colnames(x_raw),
    dropped = dropped,
    center = center,
    scale = scale
  )
}

correlation_matrix <- function(x_selectboost) {
  if (ncol(x_selectboost) == 1L) {
    out <- matrix(1, nrow = 1, ncol = 1)
    dimnames(out) <- list(colnames(x_selectboost), colnames(x_selectboost))
    return(out)
  }
  corr <- crossprod(x_selectboost)
  corr[is.na(corr)] <- 0
  diag(corr) <- 1
  corr
}

correlation_sign_matrix <- function(corr) {
  sign_corr <- sign(corr)
  sign_corr[sign_corr == 0] <- 1
  diag(sign_corr) <- 1
  sign_corr
}

default_c0_seq <- function(corr, step_num = 0.1) {
  if (length(step_num) != 1L || !is.finite(step_num) || step_num <= 0 || step_num > 1) {
    stop("`step_num` must be a scalar in (0, 1].", call. = FALSE)
  }

  upper <- abs(corr[upper.tri(corr)])
  upper <- upper[is.finite(upper)]
  if (!length(upper)) {
    return(c(1, 0))
  }

  probs <- rev(seq(0, 1, by = step_num))
  seq_out <- unique(round(stats::quantile(upper, probs = probs, names = FALSE), 6))
  sanitize_c0_seq(c(1, seq_out, 0))
}

sanitize_c0_seq <- function(c0_seq) {
  c0_seq <- as.numeric(c0_seq)
  if (any(!is.finite(c0_seq))) {
    stop("`c0_seq` must contain only finite values.", call. = FALSE)
  }
  c0_seq <- pmin(pmax(c0_seq, 0), 1)
  unique(sort(c0_seq, decreasing = TRUE))
}

normalize_lambda <- function(lambda, p) {
  if (is.null(lambda)) {
    return(lambda)
  }
  if (length(lambda) == 1L) {
    return(c(0, rep(lambda, p - 1L)))
  }
  if (length(lambda) == (p - 1L)) {
    return(c(0, lambda))
  }
  if (length(lambda) == p) {
    lambda[[1]] <- 0
    return(lambda)
  }
  stop("`lambda` must have length 1, p - 1, or p.", call. = FALSE)
}

default_lambda_profile <- function(x, tau) {
  design <- cbind("(Intercept)" = 1, x)
  lambda <- quantreg::LassoLambdaHat(design, tau = tau)
  lambda[[1]] <- 0
  lambda
}

check_loss <- function(residuals, tau) {
  residuals * (tau - (residuals < 0))
}

align_coefficients <- function(coef, variable_names) {
  target_names <- c("(Intercept)", variable_names)
  out <- stats::setNames(rep(0, length(target_names)), target_names)
  shared <- intersect(names(coef), target_names)
  out[shared] <- coef[shared]
  out
}

align_lambda_profile <- function(lambda, variable_names) {
  if (is.null(lambda)) {
    return(NULL)
  }
  target_names <- c("(Intercept)", variable_names)
  lambda <- normalize_lambda(lambda, p = length(target_names))
  out <- stats::setNames(rep(0, length(target_names)), target_names)
  if (!is.null(names(lambda))) {
    shared <- intersect(names(lambda), target_names)
    out[shared] <- lambda[shared]
  } else {
    out[] <- as.numeric(lambda)
  }
  out[[1]] <- 0
  out
}

back_transform_coefficients <- function(coef, center, scale, standardize = TRUE) {
  if (!standardize) {
    return(coef)
  }
  beta <- coef[names(scale)] / scale
  intercept <- unname(coef["(Intercept)"] - sum(beta * center))
  stats::setNames(
    c(intercept, unname(beta)),
    c("(Intercept)", names(beta))
  )
}

simulate_gaussian_block <- function(n, sigma) {
  sigma <- as.matrix(sigma)
  sigma <- (sigma + t(sigma)) / 2
  eig <- eigen(sigma, symmetric = TRUE)
  values <- pmax(eig$values, 1e-8)
  root <- eig$vectors %*% diag(sqrt(values), length(values)) %*% t(eig$vectors)
  z <- matrix(stats::rnorm(n * ncol(sigma)), nrow = n, ncol = ncol(sigma))
  z %*% root
}
