test_that("calibrated keep retains high-mass nodes, unions across patterns, protects tails", {
  set.seed(1); TP <- 400
  gw <- matrix(c(dnorm(seq(-4, 4, len = TP)),                       # pattern A: centered
                 dnorm(seq(-4, 4, len = TP), mean = 3)), TP, 2)     # pattern B: shifted
  postocc <- dnorm(seq(-4, 4, len = TP), mean = -3.5)               # extreme responders, left tail
  keep <- IRTC:::irtc_calibrate_keep(gw, counts = c(900, 100), postocc = postocc, eps = 1e-3)
  expect_true(length(keep) < TP)                                    # actually prunes
  expect_true(which.max(gw[, 1]) %in% keep)                         # pattern A peak kept
  expect_true(which.max(gw[, 2]) %in% keep)                         # pattern B peak kept (union)
  expect_true(which.max(postocc) %in% keep)                        # extreme-tail node kept (posterior)
})
