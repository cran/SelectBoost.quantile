make_subsample_indices <- function(n,
                                   subsamples = 1L,
                                   sample_fraction = 0.5,
                                   complementary_pairs = FALSE) {
  if (length(subsamples) != 1L || !is.finite(subsamples) || subsamples < 1L || subsamples != as.integer(subsamples)) {
    stop("`subsamples` must be a positive integer.", call. = FALSE)
  }
  if (length(sample_fraction) != 1L || !is.finite(sample_fraction) || sample_fraction <= 0 || sample_fraction > 1) {
    stop("`sample_fraction` must be in (0, 1].", call. = FALSE)
  }

  subsamples <- as.integer(subsamples)
  if (subsamples == 1L) {
    return(list(seq_len(n)))
  }

  if (!complementary_pairs) {
    if (n < 2L) {
      stop("Stability selection requires at least two observations.", call. = FALSE)
    }
    sample_size <- max(2L, min(n, floor(n * sample_fraction)))
    return(
      replicate(
        subsamples,
        sort(sample.int(n, size = sample_size, replace = FALSE)),
        simplify = FALSE
      )
    )
  }

  if (n < 4L) {
    stop("Complementary-pairs stability selection requires at least four observations.", call. = FALSE)
  }
  sample_size <- max(2L, min(n - 2L, floor(n * sample_fraction)))
  if ((n - sample_size) < 2L) {
    sample_size <- n %/% 2L
  }

  indices <- vector("list", 2L * subsamples)
  out_idx <- 1L
  universe <- seq_len(n)
  for (i in seq_len(subsamples)) {
    first <- sort(sample.int(n, size = sample_size, replace = FALSE))
    second <- setdiff(universe, first)
    if (!length(second)) {
      next
    }
    indices[[out_idx]] <- first
    indices[[out_idx + 1L]] <- second
    out_idx <- out_idx + 2L
  }
  indices[seq_len(out_idx - 1L)]
}
