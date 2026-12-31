#' Profile likelihood diagnostics for selected parameters
#'
#' For each selected parameter, fixes it at a grid of values, re-estimates
#' all other parameters, and records the profile log-likelihood. The profile
#' is traced outward from the estimate, each refit starting from the previous
#' solution (continuation).
#'
#' Following Raue et al. (2009), a parameter is *practically identified* when
#' its profile likelihood interval is closed on both sides. Each side of the
#' interval is classified as
#' * `"closed"`: the deviance crosses the \eqn{\chi^2_1} cutoff;
#' * `"bound"`: the grid reaches a natural bound of the parameter (`g = 0`,
#'   `u = 1`, `a1 = 0`) without crossing the cutoff;
#' * `"open"`: the profile ends without crossing the cutoff;
#' * `"failed"`: the refits beyond the last fitted value failed, so the side
#'   could not be classified. Its limit is `NA`.
#'
#' A side that ends without crossing the cutoff is continued beyond the
#' initial grid (see `extend`).
#'
#' For `g` and `u`, whose bounds lie on the edge of the parameter space, the
#' deviance at the bound is compared with the cutoff of the 50:50 mixture of
#' \eqn{\chi^2_0} and \eqn{\chi^2_1} (Self & Liang, 1987); 2.71 at the 95%
#' level. If it exceeds this cutoff, the side is `"closed"` at the bound.
#'
#' The resulting `status` is `"identified"` (both sides closed), `"bounded"`
#' (one side at a natural bound, the other closed: the data rule out large
#' values but not the bound itself), `"partial"` (one side open), `"flat"`
#' (neither side closed) or `"failed"` (at least one side could not be
#' classified). `n_failed` counts the failed refits.
#'
#' Deviances are measured from the highest log-likelihood seen (the original
#' fit or any profile point). If a profile reaches a log-likelihood clearly
#' above the original fit (more than `tol_ll`), the original estimate was
#' not the maximum; this is reported in `improved`.
#'
#' Refits keep the estimation settings of `mod`: fixed parameters, priors,
#' survey weights, latent density, quadrature and convergence settings. For
#' models with priors, deviances are computed from the log-likelihood plus
#' the log prior density, the quantity maximised by mirt.
#'
#' @param mod A unidimensional single-group model fitted with [mirt::mirt()].
#' @param params Parameters to profile. `NULL` (default) profiles the
#'   parameters flagged by [id_local()]; `"all"` profiles every item
#'   parameter; otherwise a character vector of labels such as
#'   `"Item.2:g"`, or a data frame with columns `item` and `name`.
#' @param n_grid Number of points in the initial grid of each parameter.
#' @param level Confidence level of the profile likelihood interval.
#' @param grid Optional named list of numeric vectors giving the grid for
#'   specific parameters (names are labels such as `"Item.2:g"`). Values are
#'   on the reporting scale (`g` and `u` as probabilities).
#' @param local An `irtident_local` object from [id_local()], reused to pick
#'   flagged parameters, size the grids and compute Wald intervals.
#' @param stop_dev Tracing in one direction stops once the deviance exceeds
#'   `stop_dev` times the cutoff; the remaining grid points are left as `NA`.
#' @param tol_ll Log-likelihood gain above which a profile is reported as
#'   having found a better optimum than the original fit (`improved`).
#' @param parallel If `TRUE`, parameters are profiled in parallel with
#'   `future.apply` under the current `future::plan()`.
#' @param extend If `TRUE` (default), a side of a default grid that ends
#'   without crossing the cutoff is continued until the deviance crosses it,
#'   up to 0.99 for `g`, down to 0.01 for `u`, and up to eight times the
#'   initial distance from the estimate for other parameters (on the log
#'   scale for the latent variance). Grids given in `grid` are used as they
#'   are.
#' @param ... Further arguments passed to [mirt::mirt()] for every refit
#'   (e.g. `technical = list(NCYCLES = 1000)`), overriding the settings of
#'   `mod`.
#'
#' @return An object of class `irtident_profile`: a list with `summary` (one
#'   row per profiled parameter), `curves` (the profile for each parameter),
#'   and the cutoffs used (`cutoff`, `cutoff_bound`).
#' @references Raue, A., Kreutz, C., Maiwald, T., Bachmann, J., Schilling, M.,
#'   Klingmuller, U., & Timmer, J. (2009). Structural and practical
#'   identifiability analysis of partially observed dynamical models by
#'   exploiting the profile likelihood. *Bioinformatics, 25*(15), 1923-1929.
#'
#'   Self, S. G., & Liang, K.-Y. (1987). Asymptotic properties of maximum
#'   likelihood estimators and likelihood ratio tests under nonstandard
#'   conditions. *Journal of the American Statistical Association, 82*(398),
#'   605-610.
#' @seealso [id_local()], [plot.irtident_profile()]
#' @examples
#' library(mirt)
#' dat <- expand.table(LSAT7)
#' fit <- mirt(dat, 1, itemtype = "3PL", verbose = FALSE)
#' prof <- id_profile(fit, params = "Item.2:g", n_grid = 7)
#' prof
#' plot(prof)
#' @export
id_profile <- function(mod, params = NULL, n_grid = 11, level = 0.95,
                       grid = NULL, local = NULL, stop_dev = 2, tol_ll = 0.1,
                       parallel = FALSE, extend = TRUE, ...) {
  .check_mod(mod)
  pt <- .par_table(mod)
  if (is.null(local)) local <- id_local(mod)
  flagged <- local$params$param[local$params$status %in% c("weak", "boundary")]
  params <- .resolve_params(params, pt, default = flagged)
  cutoff <- stats::qchisq(level, df = 1)
  cutoff_bound <- .boundary_cutoff(level)
  ll_hat <- mirt::extract.mirt(mod, "logLik")
  obj_hat <- ll_hat + .log_prior(mod)

  if (!length(params)) {
    message("No parameter was flagged by id_local(); nothing to profile. ",
            "Use `params = \"all\"` to profile every item parameter.")
  }

  if (length(params)) .check_refit(mod)

  extra <- list(...)
  curves <- .lapply(params, function(p) {
    row <- pt[pt$param == p, ]
    lrow <- local$params[local$params$param == p, ]
    own <- !is.null(grid[[p]])
    g <- if (own) sort(unique(c(grid[[p]], row$value)))
         else .default_grid(row, lrow$se, n_grid)
    more <- if (extend && !own) .extension_grid(row, g) else NULL
    do.call(.trace_profile,
            c(list(mod = mod, row = row, grid = g,
                   stop_obj = obj_hat - stop_dev * cutoff / 2,
                   more = more, cutoff = cutoff), extra))
  }, parallel = parallel)
  names(curves) <- params

  # EM stops early on flat ridges, so a profile can end slightly above the
  # original fit. Deviances are measured from the best value seen of the
  # objective (log-likelihood plus log prior density).
  objective <- function(cv) cv$loglik + cv$logprior
  obj_ref <- max(c(obj_hat, unlist(lapply(curves, objective))), na.rm = TRUE)
  rows <- lapply(params, function(p) {
    curves[[p]]$deviance <<- 2 * (obj_ref - objective(curves[[p]]))
    s <- .summarise_profile(pt[pt$param == p, ],
                            local$params[local$params$param == p, ],
                            curves[[p]], cutoff, level, cutoff_bound)
    s$improved <- max(objective(curves[[p]]), na.rm = TRUE) - obj_hat > tol_ll
    s
  })
  summary <- do.call(rbind, rows)
  if (is.null(summary)) summary <- .empty_profile_summary()
  structure(list(summary = summary, curves = curves, cutoff = cutoff,
                 cutoff_bound = cutoff_bound,
                 level = level, loglik = ll_hat,
                 loglik_ref = obj_ref, improvement = obj_ref - obj_hat,
                 tol_ll = tol_ll, priors = .has_priors(mod)),
            class = "irtident_profile")
}

# Cutoff for a parameter value on the edge of the parameter space: the
# 50:50 mixture of chi-squared(0) and chi-squared(1) (Self & Liang, 1987).
.boundary_cutoff <- function(level) stats::qchisq(1 - 2 * (1 - level), df = 1)

.natural_bounds <- function(row) {
  lo <- row$lbound
  hi <- row$ubound
  if (row$name == "a1") {
    if (row$value >= 0) lo <- 0 else hi <- 0
  }
  c(lo, hi)
}

.default_grid <- function(row, se, n_grid) {
  v0 <- row$value
  nm <- row$name
  if (nm == "g") {
    hi <- max(0.5, min(0.95, v0 + 0.2))
    g <- c(0, seq(0.01, hi, length.out = n_grid - 1))
  } else if (nm == "u") {
    lo <- min(0.5, max(0.05, v0 - 0.2))
    g <- c(seq(lo, 0.99, length.out = n_grid - 1), 1)
  } else if (grepl("^COV", nm)) {
    g <- exp(seq(log(v0 / 4), log(v0 * 4), length.out = n_grid))
  } else {
    hw <- if (is.na(se)) 1.5 else min(max(4 * se, 0.75), 4)
    lo <- v0 - hw
    hi <- v0 + hw
    if (nm == "a1") {
      if (v0 >= 0) lo <- max(0, lo) else hi <- min(0, hi)
    }
    g <- seq(lo, hi, length.out = n_grid)
  }
  sort(unique(c(g, v0)))
}

# Values beyond each end of the default grid, ordered outward. For g and u
# they continue at the same spacing up to 0.99 and 0.01. For other parameters
# the distance from the estimate doubles three times (on the log scale for
# variances), with half as many points per doubling as on that side of the grid.
.extension_grid <- function(row, grid) {
  bnd <- .natural_bounds(row)
  if (row$name == "g") bnd[2] <- min(bnd[2], 0.99)
  if (row$name == "u") bnd[1] <- max(bnd[1], 0.01)
  logscale <- grepl("^COV", row$name)
  v0 <- if (logscale) log(row$value) else row$value
  side <- function(sgn) {
    bound <- if (sgn > 0) bnd[2] else bnd[1]
    pts <- if (sgn > 0) grid[grid > row$value] else grid[grid < row$value]
    end <- if (sgn > 0) max(grid) else min(grid)
    if (!length(pts) || sgn * (bound - end) <= 1e-8) return(numeric())
    m <- length(pts)
    dist <- abs((if (logscale) log(end) else end) - v0)
    if (.is_logit_par(row$name)) {
      x <- end + sgn * (dist / m) * seq_len(ceiling(m / dist))
    } else {
      m <- ceiling(m / 2)
      mult <- unlist(lapply(0:2, function(k) 2^k * (1 + seq_len(m) / m)))
      x <- v0 + sgn * dist * mult
      if (logscale) x <- exp(x)
    }
    inside <- sgn * (bound - x) > 1e-8
    if (all(inside)) x else c(x[inside], bound)
  }
  list(upper = side(1), lower = side(-1))
}

# keep graded intercepts strictly descending around a fixed one
.repair_graded <- function(pv, item, name, value, gap = 0.05) {
  if (!grepl("^d[0-9]+$", name)) return(pv)
  rows <- which(pv$item == item & grepl("^d[0-9]+$", pv$name))
  if (length(rows) < 2L) return(pv)
  k <- as.integer(sub("^d", "", pv$name[rows]))
  rows <- rows[order(k)]
  k <- sort(k)
  kf <- as.integer(sub("^d", "", name))
  for (j in seq_along(rows)) {
    if (k[j] < kf) {
      pv$value[rows[j]] <- max(pv$value[rows[j]], value + gap * (kf - k[j]))
    } else if (k[j] > kf) {
      pv$value[rows[j]] <- min(pv$value[rows[j]], value - gap * (k[j] - kf))
    }
  }
  pv
}

.trace_profile <- function(mod, row, grid, stop_obj = -Inf, more = NULL,
                           cutoff = Inf, ...) {
  v0 <- row$value
  base <- mirt::mod2values(mod)
  ri <- which(base$item == row$item & base$name == row$name)
  blank <- function(value) {
    data.frame(value = value, loglik = NA_real_, logprior = NA_real_,
               converged = NA, point = "skipped", stringsAsFactors = FALSE)
  }
  out <- blank(grid)
  at0 <- which(grid == v0)
  out$loglik[at0] <- mirt::extract.mirt(mod, "logLik")
  out$logprior[at0] <- .log_prior(mod)
  out$converged[at0] <- isTRUE(mirt::extract.mirt(mod, "converged"))
  out$point[at0] <- "estimate"
  # refit at row i of `out`, starting from the parameter table `cur`; returns
  # the new table, or NULL if the refit failed
  step <- function(i, cur) {
    pv <- cur
    pv$est[ri] <- FALSE
    pv$value[ri] <- out$value[i]
    pv <- .repair_graded(pv, row$item, row$name, out$value[i])
    fit <- .refit(mod, pv, ...)
    ll <- if (is.null(fit)) NA_real_ else mirt::extract.mirt(fit, "logLik")
    if (is.na(ll)) {
      out$point[i] <<- "failed"
      return(NULL)
    }
    out$loglik[i] <<- ll
    out$logprior[i] <<- .log_prior(fit)
    out$converged[i] <<- isTRUE(mirt::extract.mirt(fit, "converged"))
    out$point[i] <<- "fitted"
    mirt::mod2values(fit)
  }
  walk <- function(idx) {
    cur <- base
    for (i in idx) {
      new <- step(i, cur)
      if (is.null(new)) next
      cur <- new
      # far past the cutoff: nothing more to learn
      if (out$loglik[i] + out$logprior[i] < stop_obj) break
    }
    cur
  }
  last <- list(upper = walk(which(grid > v0)),
               lower = walk(rev(which(grid < v0))))
  # continue past the end of the grid on sides that have not crossed the
  # cutoff, until they cross it or the values run out
  crossed <- function(side) {
    obj <- out$loglik + out$logprior
    on <- if (side == "upper") out$value > v0 else out$value < v0
    any(2 * (max(obj, na.rm = TRUE) - obj[on]) >= cutoff, na.rm = TRUE)
  }
  for (side in names(more)) {
    end <- if (side == "upper") which.max(grid) else which.min(grid)
    if (out$point[end] != "fitted") next
    cur <- last[[side]]
    for (v in more[[side]]) {
      if (crossed(side)) break
      out <- rbind(out, blank(v))
      new <- step(nrow(out), cur)
      if (!is.null(new)) cur <- new
    }
  }
  out <- out[order(out$value), ]
  rownames(out) <- NULL
  out
}

.crossing <- function(x, d, cutoff) {
  # x ordered outward from the estimate, d the matching deviances
  ok <- !is.na(d)
  x <- x[ok]
  d <- d[ok]
  hit <- which(d >= cutoff)[1]
  if (is.na(hit)) return(NA_real_)
  if (hit == 1L) return(x[1])
  x[hit - 1] + (cutoff - d[hit - 1]) * (x[hit] - x[hit - 1]) / (d[hit] - d[hit - 1])
}

.summarise_profile <- function(row, lrow, curve, cutoff, level,
                               cutoff_bound = .boundary_cutoff(level)) {
  v0 <- row$value
  bnd <- .natural_bounds(row)
  # bounds that lie on the edge of mirt's parameter space (g, u, variances)
  edge <- c(is.finite(row$lbound), is.finite(row$ubound))
  up <- curve[curve$value >= v0, ]
  dn <- curve[curve$value <= v0, ]
  dn <- dn[order(-dn$value), ]
  reached <- range(curve$value[!is.na(curve$loglik)])
  side <- function(pts, end, bound, on_edge) {
    cross <- .crossing(pts$value, pts$deviance, cutoff)
    if (!is.na(cross)) return(list(type = "closed", limit = cross))
    if (!is.finite(bound) || abs(end - bound) >= 1e-8) {
      beyond <- abs(pts$value - v0) > abs(end - v0)
      if (any(pts$point[beyond] == "failed")) {
        return(list(type = "failed", limit = NA_real_))
      }
      return(list(type = "open", limit = end))
    }
    d_bound <- pts$deviance[abs(pts$value - bound) < 1e-8 & !is.na(pts$deviance)]
    if (on_edge && length(d_bound) && d_bound[1] >= cutoff_bound) {
      return(list(type = "closed", limit = bound))
    }
    list(type = "bound", limit = bound)
  }
  lo <- side(dn, reached[1], bnd[1], edge[1])
  hi <- side(up, reached[2], bnd[2], edge[2])
  lower <- lo$limit
  upper <- hi$limit
  lower_type <- lo$type
  upper_type <- hi$type

  z <- stats::qnorm(1 - (1 - level) / 2)
  se <- if (nrow(lrow)) lrow$se else NA_real_
  if (.is_logit_par(row$name)) {
    wald <- stats::plogis(row$internal + c(-1, 1) * z * se)
  } else {
    wald <- row$value + c(-1, 1) * z * se
  }
  types <- c(lower_type, upper_type)
  status <- if (any(types == "failed")) "failed"
            else if (all(types == "closed")) "identified"
            else if (!any(types == "closed")) "flat"
            else if (any(types == "bound")) "bounded"
            else "partial"
  data.frame(param = row$param, item = row$item, name = row$name,
             est = v0, lower = lower, upper = upper,
             lower_type = lower_type, upper_type = upper_type,
             wald_lower = wald[1], wald_upper = wald[2],
             max_dev = max(curve$deviance, na.rm = TRUE),
             improved = FALSE,
             n_failed = sum(curve$point == "failed"),
             status = status, stringsAsFactors = FALSE)
}

.empty_profile_summary <- function() {
  data.frame(param = character(), item = character(), name = character(),
             est = numeric(), lower = numeric(), upper = numeric(),
             lower_type = character(), upper_type = character(),
             wald_lower = numeric(), wald_upper = numeric(),
             max_dev = numeric(), improved = logical(),
             n_failed = integer(), status = character(),
             stringsAsFactors = FALSE)
}
