#' Simulate a sparse quantile-regression problem
#'
#' @param n Number of observations.
#' @param p Number of predictors.
#' @param active Indices of active predictors.
#' @param beta Coefficients for the active predictors. Recycled as needed.
#' @param tau Quantile level whose conditional linear predictor is controlled.
#' @param rho Toeplitz correlation parameter for the predictors.
#' @param correlation Correlation structure. One of `"toeplitz"` or `"block"`.
#' @param block_size Block size used when `correlation = "block"`.
#' @param error Error distribution. One of `"gaussian"`, `"student"`,
#'   `"laplace"`, or `"heteroskedastic"`.
#' @param error_df Degrees of freedom when `error = "student"`.
#' @param heteroskedastic_strength Positive scale multiplier used when
#'   `error = "heteroskedastic"`.
#' @param seed Optional random seed.
#'
#' @return A list containing `x`, `y`, `beta`, `active`, `tau`, and the
#'   simulation settings used to generate the data.
#'
#' @examples
#' sim <- simulate_quantile_data(seed = 42)
#' str(sim, max.level = 1)
#'
#' @export
simulate_quantile_data <- function(n = 200,
                                   p = 40,
                                   active = 1:5,
                                   beta = c(2, 1.5, -1.5, 1, -1),
                                   tau = 0.5,
                                   rho = 0.7,
                                   correlation = c("toeplitz", "block"),
                                   block_size = 5L,
                                   error = c("gaussian", "student", "laplace", "heteroskedastic"),
                                   error_df = 3,
                                   heteroskedastic_strength = 0.75,
                                   seed = NULL) {
  with_preserved_seed(seed, {
    correlation <- match.arg(correlation)
    error <- match.arg(error)

    if (any(active < 1) || any(active > p)) {
      stop("`active` must contain indices between 1 and `p`.", call. = FALSE)
    }
    if (length(block_size) != 1L || block_size < 1L || block_size != as.integer(block_size)) {
      stop("`block_size` must be a positive integer.", call. = FALSE)
    }
    if (length(error_df) != 1L || !is.finite(error_df) || error_df <= 0) {
      stop("`error_df` must be a positive finite scalar.", call. = FALSE)
    }
    if (length(heteroskedastic_strength) != 1L ||
        !is.finite(heteroskedastic_strength) ||
        heteroskedastic_strength < 0) {
      stop("`heteroskedastic_strength` must be a non-negative finite scalar.", call. = FALSE)
    }

    sigma <- simulate_quantile_covariance(
      p = p,
      rho = rho,
      correlation = correlation,
      block_size = block_size
    )
    x <- simulate_gaussian_block(n, sigma)
    colnames(x) <- paste0("x", seq_len(p))

    beta_full <- rep(0, p)
    beta_full[active] <- rep(beta, length.out = length(active))

    noise <- simulate_quantile_noise(
      n = n,
      tau = tau,
      error = error,
      error_df = error_df,
      heteroskedastic_strength = heteroskedastic_strength,
      x = x
    )
    y <- as.numeric(x %*% beta_full + noise)

    list(
      x = x,
      y = y,
      beta = beta_full,
      active = colnames(x)[active],
      tau = tau,
      rho = rho,
      correlation = correlation,
      block_size = block_size,
      error = error
    )
  })
}

simulate_quantile_covariance <- function(p,
                                         rho,
                                         correlation = c("toeplitz", "block"),
                                         block_size = 5L) {
  correlation <- match.arg(correlation)
  if (correlation == "toeplitz") {
    return(stats::toeplitz(rho ^ (seq_len(p) - 1L)))
  }

  sigma <- diag(p)
  starts <- seq.int(1L, p, by = block_size)
  for (start in starts) {
    idx <- start:min(start + block_size - 1L, p)
    sigma[idx, idx] <- stats::toeplitz(rho ^ (seq_along(idx) - 1L))
  }
  sigma
}

simulate_quantile_noise <- function(n,
                                    tau,
                                    error = c("gaussian", "student", "laplace", "heteroskedastic"),
                                    error_df = 3,
                                    heteroskedastic_strength = 0.75,
                                    x = NULL) {
  error <- match.arg(error)
  base_noise <- switch(
    error,
    gaussian = stats::rnorm(n) - stats::qnorm(tau),
    student = stats::rt(n, df = error_df) - stats::qt(tau, df = error_df),
    laplace = random_laplace(n) - quantile_laplace(tau),
    heteroskedastic = stats::rnorm(n) - stats::qnorm(tau)
  )

  if (!identical(error, "heteroskedastic")) {
    return(base_noise)
  }

  if (is.null(x)) {
    stop("`x` must be supplied for heteroskedastic simulation.", call. = FALSE)
  }
  scale <- 1 + heteroskedastic_strength * abs(x[, 1L])
  scale * base_noise
}

random_laplace <- function(n) {
  u <- stats::runif(n) - 0.5
  -sign(u) * log1p(-2 * abs(u))
}

quantile_laplace <- function(tau) {
  if (tau < 0.5) {
    return(log(2 * tau))
  }
  -log(2 * (1 - tau))
}
