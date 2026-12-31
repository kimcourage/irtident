test_that("profile of a well identified 2PL slope is closed and near Wald", {
  pr <- id_profile(get_fit("2PL"), params = "Item.1:a1", n_grid = 9)
  s <- pr$summary
  expect_identical(s$status, "identified")
  expect_true(s$lower < s$est && s$est < s$upper)
  expect_equal(s$lower, s$wald_lower, tolerance = 0.15)
  expect_equal(s$upper, s$wald_upper, tolerance = 0.15)
  cv <- pr$curves[["Item.1:a1"]]
  expect_equal(min(cv$deviance, na.rm = TRUE), 0, tolerance = 1e-3)
  expect_false(s$improved)
})

test_that("3PL item 2 guessing: profile interval reaches g = 0", {
  pr <- id_profile(get_fit("3PL"), params = "Item.2:g", n_grid = 9)
  s <- pr$summary
  expect_identical(s$lower_type, "bound")
  expect_identical(s$upper_type, "closed")
  expect_identical(s$status, "bounded")
  expect_equal(s$lower, 0)
  # Wald interval wrongly excludes 0
  expect_gt(s$wald_lower, 0.05)
})

test_that("the bound of g is judged with the chi-squared mixture cutoff", {
  expect_equal(irtident:::.boundary_cutoff(0.95), stats::qchisq(0.90, 1))
  row <- data.frame(param = "I:g", item = "I", name = "g", value = 0.3,
                    internal = stats::qlogis(0.3), lbound = 0, ubound = 1,
                    stringsAsFactors = FALSE)
  lrow <- data.frame(param = "I:g", se = 0.5)
  curve_with <- function(d0) {
    data.frame(value = c(0, 0.1, 0.2, 0.3, 0.4, 0.5),
               loglik = 0, deviance = c(d0, 1, 0.5, 0, 2, 5),
               point = "fitted", stringsAsFactors = FALSE)
  }
  summ <- function(d0) {
    irtident:::.summarise_profile(row, lrow, curve_with(d0),
                                  cutoff = stats::qchisq(0.95, 1), level = 0.95)
  }
  inside <- summ(2.0)   # below 2.71: g = 0 not rejected
  between <- summ(3.0)  # between 2.71 and 3.84: g = 0 rejected at the bound
  beyond <- summ(5.0)   # above 3.84: interior crossing
  expect_identical(inside$lower_type, "bound")
  expect_identical(inside$status, "bounded")
  expect_identical(between$lower_type, "closed")
  expect_equal(between$lower, 0)
  expect_identical(between$status, "identified")
  expect_identical(beyond$lower_type, "closed")
  expect_gt(beyond$lower, 0)
  expect_lt(beyond$lower, 0.1)
})

test_that("an open side of the default grid is extended to the crossing", {
  fit <- get_fit("3PL")
  loc <- id_local(fit)
  short <- id_profile(fit, params = "Item.5:g", n_grid = 7, local = loc,
                      extend = FALSE)
  expect_identical(short$summary$status, "flat")
  expect_lt(short$summary$max_dev, short$cutoff)
  expect_equal(short$summary$upper, 0.5)

  pr <- id_profile(fit, params = "Item.5:g", n_grid = 7, local = loc)
  s <- pr$summary
  expect_identical(s$status, "bounded")
  expect_identical(s$upper_type, "closed")
  expect_gt(s$upper, 0.7)
  expect_lt(s$upper, 0.8)
  cv <- pr$curves[["Item.5:g"]]
  expect_false(is.unsorted(cv$value))
  expect_lt(max(cv$value), 0.99)  # stops once the cutoff is crossed
  expect_equal(cv$loglik[match(short$curves[[1]]$value, cv$value)],
               short$curves[[1]]$loglik)
})

test_that("a side that never reaches the cutoff stays open", {
  pr <- id_profile(get_fit("3PL"), params = "Item.2:a1", n_grid = 5)
  s <- pr$summary
  expect_identical(s$status, "partial")
  expect_identical(s$upper_type, "open")
  expect_equal(s$upper, s$est + 8 * 4)
})

test_that("closed profiles are not extended", {
  fit <- get_fit("2PL")
  a <- id_profile(fit, params = "Item.1:a1", n_grid = 7)
  b <- id_profile(fit, params = "Item.1:a1", n_grid = 7, extend = FALSE)
  expect_identical(a, b)
})

test_that("extension values respect the bounds of each parameter", {
  row <- function(name, value, lb = -Inf, ub = Inf) {
    data.frame(name = name, value = value, lbound = lb, ubound = ub)
  }
  ext <- irtident:::.extension_grid
  g <- ext(row("g", 0.2, 0, 1), c(0, 0.1, 0.2, 0.3, 0.4, 0.5))
  expect_length(g$lower, 0L)
  expect_equal(g$upper, c(0.6, 0.7, 0.8, 0.9, 0.99))
  g <- ext(row("g", 0.2, 0, 0.55), c(0, 0.2, 0.3, 0.4, 0.5))
  expect_equal(g$upper, 0.55)
  u <- ext(row("u", 0.9, 0, 1), c(0.5, 0.6, 0.7, 0.8, 0.9, 1))
  expect_length(u$upper, 0L)
  expect_equal(u$lower, c(0.4, 0.3, 0.2, 0.1, 0.01))
  a <- ext(row("a1", 3), 1:5)
  expect_equal(a$lower, 0)
  expect_equal(a$upper, 3 + c(4, 8, 16))
  a <- ext(row("a1", -3), -(5:1))
  expect_equal(a$lower, -3 - c(4, 8, 16))
  expect_equal(a$upper, 0)
  v <- ext(row("COV_11", 1, 1e-4), c(0.25, 0.5, 1, 2, 4))
  expect_equal(v$upper, 4^c(2, 4, 8))
  expect_equal(v$lower, c(4^-c(2, 4), 1e-4))
})

test_that("negative slopes are profiled on both sides", {
  dat <- mirt::expand.table(mirt::LSAT7)
  dat[, 3] <- 1 - dat[, 3]
  rev3 <- mirt::mirt(dat, 1, itemtype = "2PL", verbose = FALSE)
  s <- id_profile(rev3, params = "Item.3:a1", n_grid = 7)$summary
  s0 <- id_profile(get_fit("2PL"), params = "Item.3:a1", n_grid = 7)$summary
  expect_identical(s$status, "identified")
  expect_equal(c(s$lower, s$upper), -c(s0$upper, s0$lower), tolerance = 0.01)
})

test_that("graded intercepts can be profiled without ordering failures", {
  pr <- id_profile(get_fit("graded"), params = c("Future:d1", "Future:d3"),
                   n_grid = 7)
  expect_true(all(pr$summary$n_failed == 0))
  expect_true(all(pr$summary$status == "identified"))
})

test_that("user grids are respected", {
  g <- c(0, 0.1, 0.2, 0.4)
  pr <- id_profile(get_fit("3PL"), params = "Item.2:g",
                   grid = list(`Item.2:g` = g))
  vals <- pr$curves[["Item.2:g"]]$value
  expect_true(all(g %in% vals))
  expect_length(vals, length(g) + 1L) # the estimate is always added

  # and are not extended
  g <- c(0, 0.25, 0.5)
  pr <- id_profile(get_fit("3PL"), params = "Item.5:g",
                   grid = list(`Item.5:g` = g))
  expect_equal(max(pr$curves[["Item.5:g"]]$value), 0.5)
  expect_identical(pr$summary$upper_type, "open")
})

test_that("nothing flagged means nothing profiled", {
  expect_message(pr <- id_profile(get_fit("2PL")), "nothing to profile")
  expect_equal(nrow(pr$summary), 0L)
})

test_that("print and plot methods run", {
  pr <- id_profile(get_fit("3PL"), params = "Item.2:g", n_grid = 5)
  expect_output(print(pr), "profile likelihood intervals")
  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(pr))
})

test_that("failed refits are not reported as a flat profile", {
  fit <- get_fit("3PL")
  pr <- id_profile(fit, params = "Item.5:g", n_grid = 5,
                   optimizer = "not an optimizer")
  s <- pr$summary
  expect_identical(s$status, "failed")
  expect_identical(s$upper_type, "failed")
  expect_true(is.na(s$upper))
  tried <- sum(pr$curves[[1]]$point != "estimate")
  expect_identical(s$n_failed, tried)
  expect_output(print(pr), paste0("Item.5:g (", tried, " of ", tried, ")"),
                fixed = TRUE)
  pdf(NULL)
  on.exit(dev.off())
  expect_invisible(plot(pr))
})

test_that("a side is failed only when the refits beyond its end failed", {
  row <- data.frame(param = "I:d", item = "I", name = "d", value = 0,
                    internal = 0, lbound = -Inf, ubound = Inf)
  summ <- function(d) {
    curve <- data.frame(value = -3:3, loglik = ifelse(is.na(d), NA, 0),
                        deviance = d,
                        point = ifelse(is.na(d), "failed", "fitted"))
    irtident:::.summarise_profile(row, data.frame(param = "I:d", se = 1), curve,
                                  cutoff = stats::qchisq(0.95, 1), level = 0.95)
  }
  end <- summ(c(9, 5, 1, 0, 1, NA, NA))    # nothing known above 1
  expect_identical(end$lower_type, "closed")
  expect_identical(end$upper_type, "failed")
  expect_identical(end$status, "failed")
  expect_true(is.na(end$upper))
  inner <- summ(c(9, 5, 1, 0, NA, 2, 2.5))  # traced past the failure
  expect_identical(inner$upper_type, "open")
  expect_identical(inner$status, "partial")
  past <- summ(c(9, 5, 1, 0, 1, 5, NA))     # crossed before the failure
  expect_identical(past$status, "identified")
  expect_identical(past$n_failed, 1L)
})

test_that("an extension continues past a failed refit", {
  fit <- get_fit("3PL")
  pt <- irtident:::.par_table(fit)
  row <- pt[pt$param == "Item.5:g", ]
  cv <- irtident:::.trace_profile(fit, row, c(row$value, 0.5),
                                  more = list(upper = c(NaN, 0.7, 0.85, 0.9)),
                                  cutoff = stats::qchisq(0.95, 1))
  expect_identical(cv$point[is.nan(cv$value)], "failed")
  expect_identical(cv$point[cv$value %in% 0.85], "fitted")
  expect_false(0.9 %in% cv$value)
})
