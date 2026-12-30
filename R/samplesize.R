#' Parameter precision across sample sizes
#'
#' Generates data sets at several sample sizes from a fitted model, refits
#' each data set and compares the variability of estimates with mirt's
#' reported standard errors.
#'
#' For each parameter and N, `current` is the estimate in `mod`. `mean` and
#' `sd` summarise the repeated estimates; `mirt_se` is
#' `sqrt(mean(SE^2))` across the same replications. These three summaries use
#' only converged fits with a finite estimate and a finite, positive SE for
#' that parameter. `n_used` reports their number. The SD is `NA` with fewer
#' than two usable replications.
#'
#' `success` and `conv` are proportions of all attempted replications.
#' `se_failure` is the proportion of converged, successful fits without a
#' usable estimate/SE pair, or `NA` if none converged. `p_bound` is the share
#' of usable estimates within 0.01 of a parameter bound.
#'
#' Estimates and SEs use the reporting scale. For `g` and `u`, mirt's logit
#' SE is converted by the delta method: `p * (1 - p) * SE_logit`; at an
#' exact bound the SE is `NA`.
#'
#' Fits keep the estimation settings of `mod`: fixed parameters, priors,
#' latent density, quadrature and convergence settings. Survey weights belong
#' to the observed respondents and are not applied to simulated data. Latent
#' traits are drawn from the latent density of `truth`. The iteration limit is
#' `technical = list(NCYCLES = 2000)` unless set in `mod` or in `...`.
#' SEs are evaluated at each converged fit without further optimisation,
#' using the same fitting arguments and mirt's default SE method unless
#' `SE.type` is supplied. A fit whose SE calculation fails keeps its
#' estimate in `estimates`.
#'
#' @param mod A unidimensional single-group model fitted with [mirt::mirt()].
#' @param params Parameters to study; `NULL` uses those flagged by
#'   [id_local()]. See [id_profile()] for the accepted formats.
#' @param N Sample sizes to simulate.
#' @param reps Replications per sample size.
#' @param truth Generating model with the same items and itemtypes as `mod`.
#'   Defaults to `mod`.
#' @param local Optional `irtident_local` object to reuse flagged parameters.
#' @param parallel If `TRUE`, run replications with `future.apply`.
#' @param ... Further arguments to [mirt::mirt()], including `SE.type`,
#'   overriding the settings of `mod`.
#'   `SE` is managed by this function and must not be supplied here.
#'
#' @return An `irtident_samplesize` object with `summary`, raw `estimates`,
#'   `standard_errors` on the reporting scale, `reps`, `current_N` and
#'   `generating` (the parameter values used to generate data).
#' @examples
#' \donttest{
#' library(mirt)
#' dat <- expand.table(LSAT7)
#' fit <- mirt(dat, 1, itemtype = "3PL", verbose = FALSE)
#' set.seed(1)
#' ss <- id_samplesize(fit, params = "Item.2:g", N = c(500, 2000), reps = 10)
#' ss
#' }
#' @export
id_samplesize <- function(mod, params = NULL,
                          N = c(250, 500, 1000, 2000, 4000), reps = 30,
                          truth = mod, local = NULL,
                          parallel = FALSE, ...) {
  extra <- list(...)
  removed <- intersect(names(extra), c("rmse_target", "min_success"))
  if (length(removed)) {
    stop("Removed argument(s): ", paste(removed, collapse = ", "),
         ". id_samplesize() reports precision without a cutoff or required N.",
         call. = FALSE)
  }
  if ("SE" %in% names(extra)) {
    stop("`SE` is managed by id_samplesize(); use `SE.type` to select its method.",
         call. = FALSE)
  }
  .check_mod(mod)
  .check_mod(truth)
  if (!identical(mirt::extract.mirt(mod, "itemtype"),
                 mirt::extract.mirt(truth, "itemtype")) ||
      !identical(colnames(mirt::extract.mirt(mod, "data")),
                 colnames(mirt::extract.mirt(truth, "data")))) {
    stop("`truth` must have the same items and itemtypes as `mod`.", call. = FALSE)
  }
  pt <- .par_table(mod)
  if (is.null(params)) {
    if (is.null(local)) local <- id_local(mod)
    params <- local$params$param[local$params$status %in% c("weak", "boundary")]
  }
  params <- .resolve_params(params, pt, default = character())
  if (!length(params)) {
    stop("No parameters to study: none were flagged by id_local(). ",
         "Pass `params` explicitly.", call. = FALSE)
  }
  N <- sort(unique(as.integer(N)))
  # Include fixed generating parameters when a supplied scenario fixes them.
  tt <- mirt::mod2values(truth)
  generating <- data.frame(param = params, value = tt$value[
    match(params, paste0(tt$item, ":", tt$name))])
  itemtype <- mirt::extract.mirt(mod, "itemtype")
  K <- mirt::extract.mirt(mod, "K")

  # Generate data before dispatch so sequential and parallel inputs agree.
  .check_refit(mod)
  jobs <- expand.grid(rep = seq_len(reps), N = N)
  datasets <- lapply(jobs$N, function(n) .samplesize_data(truth, n))
  base <- mirt::mod2values(mod)
  settings <- .fit_settings(mod)
  settings$survey.weights <- NULL
  settings <- utils::modifyList(settings, extra)
  if (is.null(settings$technical$NCYCLES)) settings$technical$NCYCLES <- 2000
  histogram <- .is_histogram(mod)
  # A parameter table is only needed when it differs from mirt's default one;
  # supplying it changes the path of the EM algorithm.
  own_pars <- is.null(settings$pars) && .has_own_pars(mod, base, settings)

  res <- .lapply(seq_along(datasets), function(j) {
    args <- utils::modifyList(list(data = datasets[[j]], model = 1,
                                   itemtype = itemtype, verbose = FALSE), settings)
    args$SE <- FALSE
    na <- rep(NA_real_, length(params))
    if (own_pars) {
      args$pars <- .samplesize_pars(args, base)
      if (is.null(args$pars)) {
        return(list(ok = FALSE, conv = FALSE, values = na, se = na))
      }
    }
    fit <- .samplesize_fit(args)
    if (is.null(fit) || !identical(as.integer(mirt::extract.mirt(fit, "K")),
                                   as.integer(K))) {
      return(list(ok = FALSE, conv = FALSE, values = na, se = na))
    }
    fp <- .par_table(fit)
    vals <- .align_reflection(fp$value, fp$name)
    conv <- isTRUE(mirt::extract.mirt(fit, "converged"))
    se <- na
    if (conv) {
      # Keep estimates even if the subsequent information calculation fails.
      args$SE <- TRUE
      if (!histogram) args$TOL <- NaN
      args$pars <- mirt::mod2values(fit)
      info <- .samplesize_fit(args)
      V <- if (is.null(info)) NULL else mirt::extract.mirt(info, "vcov")
      se <- .samplesize_reporting_se(fp, V)[match(params, fp$param)]
    }
    list(ok = TRUE, conv = conv, values = vals[match(params, fp$param)], se = se)
  }, parallel = parallel)

  matrix_for <- function(key) {
    out <- t(vapply(res, `[[`, numeric(length(params)), key))
    if (length(params) == 1L) out <- matrix(out, ncol = 1L)
    colnames(out) <- params
    out
  }
  est <- matrix_for("values")
  se <- matrix_for("se")
  ok <- vapply(res, `[[`, logical(1), "ok")
  conv <- vapply(res, `[[`, logical(1), "conv")
  estimates <- cbind(jobs, ok = ok, converged = conv,
                     as.data.frame(est, check.names = FALSE))
  standard_errors <- cbind(jobs, as.data.frame(se, check.names = FALSE))

  rows <- list()
  for (k in seq_along(params)) {
    p <- params[k]
    row <- pt[pt$param == p, ]
    for (n in N) {
      sel <- jobs$N == n
      z <- .samplesize_precision(est[sel, k], se[sel, k], ok[sel], conv[sel])
      e <- est[sel, k][z$used]
      at_b <- (is.finite(row$lbound) & e - row$lbound < 0.01) |
              (is.finite(row$ubound) & row$ubound - e < 0.01)
      rows[[length(rows) + 1L]] <- data.frame(
        param = p, N = n, current = row$value,
        mean = z$mean, sd = z$sd, mirt_se = z$mirt_se, n_used = sum(z$used),
        success = mean(ok[sel]), conv = mean(conv[sel]),
        se_failure = z$se_failure,
        p_bound = if (length(e)) mean(at_b) else NA_real_,
        stringsAsFactors = FALSE)
    }
  }
  structure(list(summary = do.call(rbind, rows), estimates = estimates,
                 standard_errors = standard_errors, reps = reps,
                 current_N = nrow(mirt::extract.mirt(mod, "data")),
                 generating = generating), class = "irtident_samplesize")
}

# simdata() draws latent traits from a normal distribution whatever the latent
# density of the model, so other densities are sampled from their quadrature.
.samplesize_data <- function(truth, n) {
  if (.dentype(truth) == "Gaussian") return(mirt::simdata(model = truth, N = n))
  prior <- mirt::extract.mirt(truth, "Prior")[[1L]]
  theta <- truth@Model$Theta[, 1L]
  draw <- theta[sample.int(length(theta), n, replace = TRUE, prob = prior)]
  mirt::simdata(model = truth, Theta = matrix(draw))
}

.default_pars <- function(args) {
  args$pars <- "values"
  .samplesize_fit(args)
}

.par_structure <- c("est", "lbound", "ubound", "prior.type", "prior_1", "prior_2")

# Does the model fix, bound or penalise parameters differently from the
# model mirt builds by default for the same data and itemtypes?
.has_own_pars <- function(mod, base, settings) {
  pv <- .default_pars(c(list(data = mirt::extract.mirt(mod, "data"), model = 1,
                             itemtype = mirt::extract.mirt(mod, "itemtype"),
                             verbose = FALSE), settings))
  if (!is.data.frame(pv) || nrow(pv) != nrow(base)) return(TRUE)
  fixed <- !base$est
  !isTRUE(all.equal(pv[.par_structure], base[.par_structure], check.attributes = FALSE)) ||
    !isTRUE(all.equal(pv$value[fixed], base$value[fixed]))
}

# mirt's starting values for a simulated data set, with the fixed parameters,
# bounds and priors of the original model. NULL if the parameters differ, e.g.
# because a response category was not observed.
.samplesize_pars <- function(args, base) {
  pv <- .default_pars(args)
  if (!is.data.frame(pv) || !identical(as.character(pv$item), as.character(base$item)) ||
      !identical(as.character(pv$name), as.character(base$name))) {
    return(NULL)
  }
  own <- !base$est | !pv$est | pv$value < base$lbound | pv$value > base$ubound
  pv$value[own] <- base$value[own]
  pv[.par_structure] <- base[.par_structure]
  pv
}

.samplesize_fit <- function(args) {
  tryCatch(suppressWarnings(suppressMessages(do.call(mirt::mirt, args))),
           error = function(e) NULL)
}

.samplesize_reporting_se <- function(pt, V) {
  out <- rep(NA_real_, nrow(pt))
  if (!is.matrix(V) || is.null(colnames(V))) return(out)
  pn <- suppressWarnings(as.integer(sub(".*\\.", "", colnames(V))))
  variance <- diag(V)[match(pt$parnum, pn)]
  valid <- is.finite(variance) & variance > 0
  out[valid] <- sqrt(variance[valid])
  logit <- .is_logit_par(pt$name)
  out[logit] <- out[logit] * pt$value[logit] * (1 - pt$value[logit])
  out[logit & (pt$value <= 0 | pt$value >= 1)] <- NA_real_
  out[!is.finite(out) | out <= 0] <- NA_real_
  out
}

.samplesize_precision <- function(est, se, ok, conv) {
  eligible <- ok & conv
  used <- eligible & is.finite(est) & is.finite(se) & se > 0
  list(used = used,
       mean = if (any(used)) mean(est[used]) else NA_real_,
       sd = if (sum(used) >= 2L) stats::sd(est[used]) else NA_real_,
       mirt_se = if (any(used)) sqrt(mean(se[used]^2)) else NA_real_,
       se_failure = if (any(eligible)) mean(!used[eligible]) else NA_real_)
}
