#' Grouping functions for SelectBoost.quantile
#'
#' `group_neighbors()` reproduces the variable-wise neighborhood construction
#' used by the original `SelectBoost::group_func_1()`: each variable is paired
#' with the predictors whose absolute correlation exceeds `c0`.
#'
#' `group_components()` maps each variable to the connected component induced by
#' the thresholded absolute correlation graph. This is a coarser grouping rule
#' that can be useful for stress-testing the perturbation stage.
#'
#' @param abs_corr Absolute correlation matrix.
#' @param c0 Correlation threshold in `[0, 1]`.
#'
#' @return A list of integer vectors, one neighborhood per variable.
#'
#' @export
group_neighbors <- function(abs_corr, c0) {
  lapply(
    seq_len(ncol(abs_corr)),
    function(j) which(abs_corr[, j] >= c0)
  )
}

#' @rdname group_neighbors
#' @export
group_components <- function(abs_corr, c0) {
  p <- ncol(abs_corr)
  adjacency <- abs_corr >= c0
  diag(adjacency) <- TRUE
  visited <- rep(FALSE, p)
  groups <- vector("list", p)

  for (start in seq_len(p)) {
    if (visited[[start]]) {
      next
    }
    queue <- start
    component <- integer(0)
    while (length(queue)) {
      node <- queue[[1]]
      queue <- queue[-1]
      if (visited[[node]]) {
        next
      }
      visited[[node]] <- TRUE
      component <- c(component, node)
      queue <- c(queue, which(adjacency[node, ] & !visited))
    }
    component <- sort(unique(component))
    for (member in component) {
      groups[[member]] <- component
    }
  }

  groups
}

resolve_group_function <- function(group) {
  if (is.character(group) && length(group) == 1L) {
    return(match.fun(group))
  }
  if (is.function(group)) {
    return(group)
  }
  stop("`group` must be a function or the name of one.", call. = FALSE)
}

build_groups <- function(abs_corr, c0, group_fun, max_group_size = NULL) {
  groups <- group_fun(abs_corr, c0)
  groups <- validate_groups(groups, p = ncol(abs_corr))
  cap_group_members(groups, abs_corr = abs_corr, max_group_size = max_group_size)
}

validate_groups <- function(groups, p) {
  if (is.matrix(groups)) {
    groups <- lapply(seq_len(ncol(groups)), function(i) groups[, i])
  }
  if (!is.list(groups) || length(groups) != p) {
    stop("Grouping functions must return a list with one entry per variable.", call. = FALSE)
  }

  validated <- vector("list", p)
  for (j in seq_len(p)) {
    members <- unique(as.integer(groups[[j]]))
    members <- members[is.finite(members)]
    members <- sort(unique(c(members, j)))
    if (!length(members) || any(members < 1L) || any(members > p)) {
      stop("Grouping functions returned invalid variable indices.", call. = FALSE)
    }
    validated[[j]] <- members
  }
  validated
}

cap_group_members <- function(groups, abs_corr, max_group_size = NULL) {
  if (is.null(max_group_size)) {
    return(groups)
  }
  if (length(max_group_size) != 1L || !is.finite(max_group_size) || max_group_size < 1L) {
    stop("`max_group_size` must be a positive integer.", call. = FALSE)
  }
  max_group_size <- as.integer(max_group_size)
  if (max_group_size < 1L) {
    stop("`max_group_size` must be a positive integer.", call. = FALSE)
  }

  lapply(
    seq_along(groups),
    function(j) {
      members <- groups[[j]]
      if (length(members) <= max_group_size) {
        return(members)
      }
      order_idx <- order(abs_corr[members, j], decreasing = TRUE, na.last = NA)
      capped <- members[order_idx][seq_len(max_group_size)]
      sort(unique(c(capped, j)))
    }
  )
}

describe_group_function <- function(group) {
  if (is.character(group) && length(group) == 1L) {
    return(group)
  }
  if (identical(group, group_neighbors)) {
    return("group_neighbors")
  }
  if (identical(group, group_components)) {
    return("group_components")
  }
  "function"
}
