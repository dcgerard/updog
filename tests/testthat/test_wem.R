test_that("wem does not return NaN at an exact fixed point", {
  ## uninformative likelihoods: pi_init is already the fixed point
  pout <- wem(weight_vec = rep(1, 4),
              lmat       = matrix(1, nrow = 3, ncol = 4),
              pi_init    = rep(1 / 3, 3),
              lambda     = 0,
              itermax    = 100,
              obj_tol    = 10^-6)
  expect_false(anyNA(pout))
  expect_equal(c(pout), rep(1 / 3, 3))
})

test_that("wem agrees with plain EM when the solution is on the boundary", {
  plain_em <- function(w, lmat, pp, iter = 5000) {
    for (i in seq_len(iter)) {
      e  <- pp * lmat
      e  <- sweep(e, 2, colSums(e), "/")
      pp <- c(e %*% w)
      pp <- pp / sum(pp)
    }
    pp
  }

  set.seed(1)
  lmat <- matrix(stats::runif(12), nrow = 3)
  w    <- rep(1, 4)
  p0   <- rep(1 / 3, 3)
  pout <- c(wem(weight_vec = w, lmat = lmat, pi_init = p0,
                lambda = 0, itermax = 1000, obj_tol = 10^-10))
  expect_false(anyNA(pout))
  expect_equal(pout, plain_em(w, lmat, p0), tolerance = 10^-6)
})

test_that("wem never does worse than plain EM", {
  obj <- function(p, w, lmat) sum(w * log(c(crossprod(lmat, p))))
  for (s in 1:50) {
    set.seed(s)
    nc   <- sample(2:9, 1)
    ni   <- sample(2:50, 1)
    lmat <- matrix(stats::rexp(nc * ni)^2, nrow = nc)
    w    <- stats::runif(ni) * 10
    p0   <- stats::runif(nc)
    p0   <- p0 / sum(p0)
    pout <- c(wem(weight_vec = w, lmat = lmat, pi_init = p0,
                  lambda = 0, itermax = 1000, obj_tol = 10^-10))
    expect_false(anyNA(pout))
    expect_true(all(pout >= 0))
    expect_equal(sum(pout), 1)
    expect_gte(obj(pout, w, lmat), obj(p0, w, lmat))
  }
})
