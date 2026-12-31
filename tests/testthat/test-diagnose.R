test_that("3PL on LSAT7: item verdicts match the known structure", {
  skip_on_cran()
  set.seed(1)
  dx <- id_diagnose(get_fit("3PL"), n_grid = 7, n_starts = 4)
  expect_s3_class(dx, "irtident")
  v <- stats::setNames(dx$items$verdict, dx$items$item)
  expect_identical(unname(v["Item.1"]), "boundary")
  expect_true(v["Item.2"] %in% c("weak", "not identified"))
  adv <- dx$params$advice[dx$params$param == "Item.1:g"]
  expect_match(adv, "fix g = 0")
  expect_output(print(dx), "Advice")
})

test_that("components can be switched off", {
  dx <- id_diagnose(get_fit("2PL"), profile = FALSE, multistart = FALSE)
  expect_null(dx$profile)
  expect_null(dx$multistart)
  expect_true(all(dx$items$verdict == "ok"))
  expect_message(plot(dx), "No profile")
})

test_that("a profile that could not be completed is not called unidentified", {
  fit <- get_fit("2PL")
  loc <- id_local(fit)
  prof <- id_profile(fit, params = "Item.1:a1", n_grid = 5, local = loc,
                     optimizer = "not an optimizer")
  p <- irtident:::.combine_evidence(loc, prof, NULL)
  p <- p[p$param == "Item.1:a1", ]
  expect_identical(p$verdict, "weak")
  expect_match(p$issue, "refits failed")
  expect_false(grepl("flat", p$issue))
  expect_match(p$advice, "rerun id_profile")
})

test_that("a model that did not converge is announced first", {
  short <- fit_quiet(lsat7, 1, itemtype = "2PL", technical = list(NCYCLES = 3))
  dx <- id_diagnose(short, profile = FALSE, multistart = FALSE)
  expect_match(capture.output(print(dx))[2], "did not converge")
  dx <- id_diagnose(get_fit("2PL"), profile = FALSE, multistart = FALSE)
  expect_false(any(grepl("did not converge", capture.output(print(dx)))))
})
