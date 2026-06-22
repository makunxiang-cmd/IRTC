# irtc.mml.2pl must reproduce TAM::tam.mml.2pl estimates. References from
# TAM 4.3-25 (see tools/gen_reference.R).

test_that("irtc.mml.2pl reproduces TAM 2PL estimates", {
  data(data.sim.rasch)
  m <- irtc.mml.2pl(resp = data.sim.rasch, irtmodel = "2PL", verbose = FALSE)
  ref <- readRDS(test_path("fixtures", "ref_2pl.rds"))
  expect_equal(as.numeric(m$xsi$xsi), ref$xsi, tolerance = 1e-6)
  expect_equal(as.numeric(m$B), ref$B, tolerance = 1e-6)
  expect_equal(as.numeric(m$beta), ref$beta, tolerance = 1e-6)
  expect_equal(as.numeric(m$deviance), ref$deviance, tolerance = 1e-6)
})

test_that("irtc.mml.2pl reproduces TAM GPCM estimates", {
  data(data.gpcm)
  m <- irtc.mml.2pl(resp = data.gpcm, irtmodel = "GPCM", verbose = FALSE)
  ref <- readRDS(test_path("fixtures", "ref_gpcm2pl.rds"))
  expect_equal(as.numeric(m$xsi$xsi), ref$xsi, tolerance = 1e-6)
  expect_equal(as.numeric(m$B), ref$B, tolerance = 1e-6)
  expect_equal(as.numeric(m$deviance), ref$deviance, tolerance = 1e-6)
})

test_that("irtc.mml.2pl supports the 2PL.groups variant", {
  data(data.sim.rasch)
  grp <- rep(1:2, length.out = ncol(data.sim.rasch))
  m <- irtc.mml.2pl(resp = data.sim.rasch, irtmodel = "2PL.groups",
                    est.slopegroups = grp, verbose = FALSE)
  expect_s3_class(m, "irtc")
  expect_true(is.finite(as.numeric(m$deviance)))
})
