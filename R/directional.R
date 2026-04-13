make_directional_cache <- function() {
  new.env(parent = emptyenv())
}

directional_cache_size <- function(cache) {
  length(ls(cache, all.names = TRUE))
}

directional_cache_key <- function(group, sign_vec) {
  paste0(
    paste(group, collapse = "."),
    "::",
    paste(sign_vec, collapse = ".")
  )
}

selectboost_basis <- function(n) {
  if (n < 2L) {
    stop("At least two observations are required.", call. = FALSE)
  }
  basis <- matrix(0, nrow = n, ncol = n - 1L)
  basis[col(basis) >= row(basis)] <- 1
  basis[col(basis) == (row(basis) - 1L)] <- -(1:(n - 1L))
  norms <- sqrt(colSums(basis ^ 2))
  sweep(basis, 2, norms, FUN = "/")
}

project_design <- function(x_selectboost, basis) {
  crossprod(basis, x_selectboost)
}

fit_directional_neighborhoods <- function(projected, corr_sign, groups, cache = NULL) {
  if (is.null(cache)) {
    cache <- make_directional_cache()
  }

  fits <- vector("list", length(groups))
  names(fits) <- names(groups)

  for (j in seq_along(groups)) {
    group <- sort(unique(groups[[j]]))
    if (length(group) < 2L) {
      next
    }
    sign_vec <- corr_sign[group, j]
    sign_vec[!is.finite(sign_vec) | sign_vec == 0] <- 1
    key <- directional_cache_key(group, sign_vec)

    if (exists(key, envir = cache, inherits = FALSE)) {
      fits[[j]] <- get(key, envir = cache, inherits = FALSE)
      next
    }

    aligned <- sweep(projected[, group, drop = FALSE], 2, sign_vec, FUN = "*")
    theta <- fit_directional_theta(t(aligned))
    assign(key, theta, envir = cache)
    fits[[j]] <- theta
  }

  list(fits = fits, cache = cache)
}

fit_directional_theta <- function(group_points) {
  row_norms <- sqrt(rowSums(group_points ^ 2))
  keep <- is.finite(row_norms) & row_norms > sqrt(.Machine$double.eps)
  group_points <- group_points[keep, , drop = FALSE]
  if (nrow(group_points) < 2L) {
    return(NULL)
  }

  group_points <- sweep(group_points, 1, sqrt(rowSums(group_points ^ 2)), FUN = "/")
  fit <- tryCatch(
    movMF::movMF(group_points, k = 1),
    error = function(...) NULL
  )
  if (is.null(fit) || is.null(fit$theta)) {
    return(NULL)
  }

  as.numeric(fit$theta[1, ])
}

sample_directional_design <- function(x_selectboost, basis, directional_fits) {
  x_out <- x_selectboost
  for (j in seq_along(directional_fits)) {
    theta <- directional_fits[[j]]
    if (is.null(theta)) {
      next
    }
    draw <- movMF::rmovMF(1, theta = matrix(theta, nrow = 1))
    x_out[, j] <- drop(basis %*% as.numeric(draw))
  }
  x_out
}

restore_perturbed_design <- function(x_random_norm, center, scale, standardize = TRUE) {
  if (standardize) {
    return(x_random_norm)
  }
  out <- sweep(x_random_norm, 2, scale, FUN = "*")
  sweep(out, 2, center, FUN = "+")
}
