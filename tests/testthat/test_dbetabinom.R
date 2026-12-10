test_that("dbetabinom works", {

  trash <- dbetabinom(c(1, 2), c(2, 3), 0.5, 0.2, TRUE)
  trash <- dbetabinom(c(1, 2), c(2, 3), c(0.5, 0.2), 0.2, TRUE)
  trash <- dbetabinom(c(1, 2), c(2, 3), 0.5, c(0.5, 0.2), TRUE)
  trash <- dbetabinom(c(1, 2), c(2, 3), c(0.5, 0.2), c(0.5, 0.2), TRUE)

  trash <- capture.output(expect_error(dbetabinom(3, 2, 0.5, 0.2, TRUE)))
  trash <- capture.output(expect_error(dbetabinom(-1, 2, 0.5, 0.2, TRUE)))

  expect_equal(dbetabinom(0, 2, 0, 0.5, FALSE), 1)
  expect_equal(dbetabinom(2, 2, 1, 0.5, FALSE), 1)
  expect_equal(dbetabinom(2, 2, 0, 0.5, FALSE), 0)
  expect_equal(dbetabinom(0, 2, 1, 0.5, FALSE), 0)

  expect_equal(dbetabinom(0, 2, 0.2, 1, FALSE), 0.8)
  expect_equal(dbetabinom(1, 2, 0.2, 1, FALSE), 0)
  expect_equal(dbetabinom(2, 2, 0.2, 1, FALSE), 0.2)

  expect_equal(dbinom(x = 1, size = 2, prob = 0.2, log = FALSE),
               dbetabinom(1, 2, 0.2, 0, FALSE))

  trash <- capture.output(expect_error(dbetabinom(1, 2, -1, 0.3, TRUE)))
  trash <- capture.output(expect_error(dbetabinom(1, 2, 0.5, -1, TRUE)))

}
)

test_that("pbetabinom works ok", {

  trash <- pbetabinom(c(3, 4), c(6, 6), 0.5, 0.2, TRUE)
  trash <- pbetabinom(c(3, 4), c(6, 6), c(0.5, 0.7), 0.2, TRUE)
  trash <- pbetabinom(c(3, 4), c(6, 6), c(0.5, 0.7), c(0.5, 0.2), TRUE)
  trash <- pbetabinom(c(3, 4), c(6, 6), 0.5, c(0.5, 0.2), TRUE)

  expect_equal(pbetabinom(-1, 2, 0.5, 0.5, FALSE), 0)
  expect_equal(pbetabinom(3, 2, 0.5, 0.5, FALSE), 1)

  expect_equal(pbetabinom(0, 2, 0, 0.5, FALSE), 1)
  expect_equal(pbetabinom(1, 2, 1, 0.5, FALSE), 0)


}
)


test_that("qbetabinom works", {
  probseq <- c(0, 0.2, 0.25, 0.4, 0.5, 0.7, 0.7, 1)
  rway <- qbinom(p = probseq, size = 2, prob = 0.5)

  myway <- rep(NA, length = length(probseq))
  for (index in seq_along(probseq)) {
    myway[index] <- qbetabinom_double(p = probseq[index], size = 2, mu = 0.5, rho = 0)
  }

  myway2 <- qbetabinom(p = probseq, size = 2, mu = 0.5, rho = 0)

  expect_equal(rway, myway)
  expect_equal(rway, myway2)
}
)


test_that("rbetabinom works", {
  set.seed(1)
  rbbout <- c(table(rbetabinom(n = 10000, size = 2, mu = 0.3, rho = 0.1))) / 10000
  dbbout <- dbetabinom(x = 0:2, size = 2, mu = 0.3, rho = 0.1, log = FALSE)
  expect_equal(dbbout, rbbout, tolerance = 0.01, ignore_attr = TRUE)
}
)

test_that("rbetabinom respects mu at the rho boundaries", {
  set.seed(1)
  ## rho = 0 is the binomial
  x <- rbetabinom(n = 10000, size = 100, mu = 0.05, rho = 0)
  expect_equal(mean(x), 5, tolerance = 0.05)
  expect_equal(stats::var(x), 100 * 0.05 * 0.95, tolerance = 0.1)

  ## rho = 1 puts all mass on 0 and size, with Pr(size) = mu
  x <- rbetabinom(n = 10000, size = 10, mu = 0.2, rho = 1)
  expect_true(all(x %in% c(0, 10)))
  expect_equal(mean(x == 10), 0.2, tolerance = 0.05)

  ## mu = 0 or 1 is degenerate
  expect_true(all(rbetabinom(n = 100, size = 10, mu = 0, rho = 0.1) == 0))
  expect_true(all(rbetabinom(n = 100, size = 10, mu = 1, rho = 0.1) == 10))
  expect_true(all(rbetabinom(n = 100, size = 0, mu = 0.3, rho = 0.1) == 0))
})

test_that("rbetabinom checks parameter ranges", {
  expect_error(rbetabinom(n = 1, size = 10, mu = 1.5, rho = 0.1), "mu must be between")
  expect_error(rbetabinom(n = 1, size = 10, mu = 0.5, rho = -0.1), "rho must be between")
  expect_error(rbetabinom(n = 1, size = -1, mu = 0.5, rho = 0.1), "size must be")
})

test_that("dbetabinom and pbetabinom give probability 1 when size = 0", {
  ## mu at the boundaries and rho = 1 go through the Bernoulli special case
  for (mu in c(0, 0.3, 1)) {
    for (rho in c(0, 0.1, 1)) {
      expect_equal(dbetabinom(x = 0, size = 0, mu = mu, rho = rho, log = FALSE), 1)
      expect_equal(dbetabinom(x = 0, size = 0, mu = mu, rho = rho, log = TRUE), 0)
      expect_equal(pbetabinom(q = 0, size = 0, mu = mu, rho = rho, log_p = FALSE), 1)
    }
  }
})
