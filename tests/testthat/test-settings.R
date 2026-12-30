# Refits must be refits of the same model: every estimation setting that
# changes the likelihood, the penalty or the free parameters is carried over.

loglik <- function(m) mirt::extract.mirt(m, "logLik")
same_fit <- function(m, tol = 0.01) {
  expect_equal(loglik(.refit(m, mirt::mod2values(m))), loglik(m), tolerance = tol / abs(loglik(m)))
}
prior_on_g <- mirt::mirt.model("F = 1-5
                                PRIOR = (1-5, g, norm, -1.386, 0.5)")
fixed_g <- function() {
  pv <- fit_quiet(lsat7, 1, itemtype = "3PL", pars = "values")
  pv$value[pv$name == "g"] <- 0.2
  pv$est[pv$name == "g"] <- FALSE
  pv
}

test_that("survey weights are kept in refits", {
  set.seed(2)
  w <- runif(nrow(lsat7), 0.2, 3)
  fit <- fit_quiet(lsat7, 1, itemtype = "2PL", survey.weights = w)
  same_fit(fit)
  s <- id_profile(fit, params = "Item.1:a1", n_grid = 7)$summary
  expect_identical(s$status, "identified")
  expect_false(s$improved)
  expect_equal(s$lower, s$wald_lower, tolerance = 0.15)
  expect_equal(s$upper, s$wald_upper, tolerance = 0.15)
  with_se <- fit_quiet(lsat7, 1, itemtype = "2PL", survey.weights = w, SE = TRUE)
  expect_equal(id_local(fit)$params$se, id_local(with_se)$params$se, tolerance = 1e-3)
  set.seed(1)
  ms <- id_multistart(fit, n_starts = 2)
  expect_equal(max(ms$solutions$loglik), loglik(fit), tolerance = 1e-5)
  # weights belong to the observed respondents, not to simulated ones
  ss <- id_samplesize(fit, params = "Item.1:a1", N = 500, reps = 2)
  expect_equal(ss$summary$success, 1)
})

test_that("weights with completely missing rows give an informative error", {
  dat <- as.matrix(lsat7)
  dat[c(3, 500), ] <- NA
  set.seed(2)
  fit <- fit_quiet(dat, 1, itemtype = "2PL",
                   survey.weights = runif(nrow(dat), 0.2, 3))
  expect_error(id_local(fit), "only missing responses")
})

test_that("quadrature, tolerance and technical settings are kept", {
  fit <- fit_quiet(lsat7, 1, itemtype = "2PL", quadpts = 15, TOL = 1e-6,
                   technical = list(NCYCLES = 777, set.seed = 3))
  s <- .fit_settings(fit)
  expect_equal(s$quadpts, 15)
  expect_equal(s$TOL, 1e-6)
  expect_equal(s$technical$NCYCLES, 777)
  expect_null(s$technical$set.seed)
  expect_null(s$optimizer)
  same_fit(fit)
  # arguments given by the user override the settings of the model
  refit <- .refit(fit, mirt::mod2values(fit), technical = list(NCYCLES = 1))
  expect_equal(mirt::extract.mirt(refit, "iterations"), 1)
})

test_that("a model evaluated with TOL = NaN is still optimised in refits", {
  pv <- mirt::mod2values(get_fit("2PL"))
  fixed <- fit_quiet(lsat7, 1, itemtype = "2PL", pars = pv, TOL = NaN)
  expect_null(.fit_settings(fixed)$TOL)
})

test_that("models fitted with BL are refitted by EM", {
  fit <- fit_quiet(lsat7, 1, itemtype = "2PL", method = "BL")
  expect_null(.fit_settings(fit)$method)
  same_fit(fit)
})

test_that("the latent density is kept, also when simulating data", {
  set.seed(9)
  theta <- matrix(ifelse(runif(1500) < 0.5, rnorm(1500, -1.2, 0.4), rnorm(1500, 1.2, 0.4)))
  dat <- mirt::simdata(matrix(rep(1.5, 12)), matrix(seq(-2, 2, length.out = 12)),
                       Theta = theta, itemtype = "2PL")
  eh <- fit_quiet(dat, 1, itemtype = "2PL", dentype = "EH")
  same_fit(eh, tol = 1)
  dav <- fit_quiet(dat, 1, itemtype = "2PL", dentype = "Davidian-4")
  expect_identical(.fit_settings(dav)$dentype, "Davidian-4")
  same_fit(dav, tol = 0.1)
  set.seed(1)
  observed <- var(rowSums(dat))
  expect_equal(var(rowSums(.samplesize_data(eh, 10000))), observed, tolerance = 0.05)
  # mirt's covariance matrix is not positive definite here
  expect_true(id_local(eh)$singular)
})

test_that("priors enter the profile and multi-start comparisons", {
  fit <- fit_quiet(lsat7, prior_on_g, itemtype = "3PL")
  pr <- id_profile(fit, params = "Item.2:g", n_grid = 9)
  s <- pr$summary
  expect_identical(s$status, "identified")
  expect_equal(c(s$lower, s$upper), c(0.10, 0.39), tolerance = 0.05)
  cv <- pr$curves[["Item.2:g"]]
  cv <- cv[!is.na(cv$loglik), ]
  obj <- cv$loglik + cv$logprior
  expect_equal(cv$deviance, 2 * (max(obj) - obj))
  expect_output(print(pr), "log prior density")
  set.seed(1)
  ms <- id_multistart(fit, n_starts = 2)
  expect_equal(sum(ms$clusters$type == "equivalent fit"), 1L)
  expect_true(all(ms$solutions$logprior != 0))
  expect_output(print(ms), "log prior density")
})

test_that("models without priors have a zero log prior", {
  pr <- id_profile(get_fit("2PL"), params = "Item.1:a1", n_grid = 5)
  expect_true(all(pr$curves[[1]]$logprior %in% c(0, NA)))
  expect_false(any(grepl("prior", capture.output(print(pr)))))
})

# id_samplesize() must give what refitting the same data sets by hand gives
by_hand <- function(fit, param, N, reps, refit) {
  set.seed(1)
  data <- lapply(seq_len(reps), function(i) mirt::simdata(model = fit, N = N))
  vapply(data, function(d) {
    pt <- .par_table(refit(d))
    pt$value[pt$param == param]
  }, 0)
}

test_that("fixed parameters stay fixed in id_samplesize()", {
  pv <- fixed_g()
  fit <- fit_quiet(lsat7, 1, itemtype = "3PL", pars = pv)
  set.seed(1)
  ss <- id_samplesize(fit, params = "Item.1:d", N = 2000, reps = 4)
  hand <- by_hand(fit, "Item.1:d", 2000, 4, function(d) {
    fit_quiet(d, 1, itemtype = "3PL", pars = pv)
  })
  expect_equal(ss$estimates[["Item.1:d"]], hand, tolerance = 0.01)
})

test_that("priors are kept in id_samplesize()", {
  fit <- fit_quiet(lsat7, prior_on_g, itemtype = "3PL")
  set.seed(1)
  ss <- id_samplesize(fit, params = "Item.1:g", N = 1000, reps = 4)
  hand <- by_hand(fit, "Item.1:g", 1000, 4, function(d) {
    fit_quiet(d, prior_on_g, itemtype = "3PL")
  })
  expect_equal(ss$estimates[["Item.1:g"]], hand, tolerance = 0.01)
})

test_that("default models are simulated without a parameter table", {
  for (type in c("Rasch", "2PL", "3PL", "graded")) {
    fit <- get_fit(type)
    expect_false(.has_own_pars(fit, mirt::mod2values(fit), .fit_settings(fit)))
  }
})

test_that("models that cannot be reproduced are rejected", {
  set.seed(4)
  fit <- fit_quiet(lsat7, 1, itemtype = "2PL", formula = ~x,
                   covdata = data.frame(x = rnorm(nrow(lsat7))))
  expect_error(id_profile(fit, params = "Item.1:a1"), "could not be reproduced")
  expect_error(id_multistart(fit, n_starts = 1), "could not be reproduced")
})
