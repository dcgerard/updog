test_that("multidog aligns sizemat to refmat by row and column names", {
  data("uitdewilligen", package = "updog")
  refmat  <- t(uitdewilligen$refmat)[1:3, ]
  sizemat <- t(uitdewilligen$sizemat)[1:3, ]

  utils::capture.output({
    mout1 <- multidog(refmat = refmat, sizemat = sizemat,
                      ploidy = 4, model = "norm", nc = 1)
    mout2 <- multidog(refmat  = refmat,
                      sizemat = sizemat[3:1, 10:1],
                      ploidy  = 4, model = "norm", nc = 1)
  })

  ord1 <- order(mout1$inddf$snp, mout1$inddf$ind)
  ord2 <- order(mout2$inddf$snp, mout2$inddf$ind)
  expect_equal(mout1$inddf$size[ord1], mout2$inddf$size[ord2])
  expect_equal(mout1$inddf$geno[ord1], mout2$inddf$geno[ord2])
  expect_equal(mout1$snpdf, mout2$snpdf)
})

test_that("multidog errors when sizemat has names not in refmat", {
  data("uitdewilligen", package = "updog")
  refmat  <- t(uitdewilligen$refmat)[1:3, ]
  sizemat <- t(uitdewilligen$sizemat)[1:4, ]

  utils::capture.output(
    expect_error(multidog(refmat = refmat, sizemat = sizemat,
                          ploidy = 4, model = "norm", nc = 1),
                 "same row names")
  )

  dupmat <- refmat
  rownames(dupmat)[2] <- rownames(dupmat)[1]
  utils::capture.output(
    expect_error(multidog(refmat = dupmat, sizemat = dupmat,
                          ploidy = 4, model = "norm", nc = 1),
                 "duplicated row names")
  )
})

test_that("format_multidog keeps the snp dimension with a single SNP", {
  data("uitdewilligen", package = "updog")
  refmat  <- t(uitdewilligen$refmat)[1, , drop = FALSE]
  sizemat <- t(uitdewilligen$sizemat)[1, , drop = FALSE]

  utils::capture.output({
    mout <- multidog(refmat = refmat, sizemat = sizemat,
                     ploidy = 4, model = "norm", nc = 1)
  })

  gmat <- format_multidog(mout, varname = "geno")
  expect_true(is.matrix(gmat))
  expect_equal(dim(gmat), c(1L, ncol(refmat)))
  expect_equal(rownames(gmat), rownames(refmat))

  garray <- format_multidog(mout, varname = c("ref", "size"))
  expect_equal(dim(garray), c(1L, ncol(refmat), 2L))
})

test_that("filter_snp drops SNPs where the condition is NA", {
  x <- structure(
    list(snpdf = data.frame(snp = c("a", "b", "c"), od = c(NA, 0.1, 0.9)),
         inddf = data.frame(snp = c("a", "b", "c"), ind = "i", geno = 1:3)),
    class = "multidog")

  xf <- filter_snp(x, od < 0.5)
  expect_equal(xf$snpdf$snp, "b")
  expect_equal(xf$inddf$snp, "b")
  expect_false(anyNA(xf$snpdf$snp))
})

test_that("plot.multidog errors on out-of-range indices", {
  x <- structure(
    list(snpdf = data.frame(snp = c("a", "b")),
         inddf = data.frame(snp = c("a", "b"))),
    class = "multidog")
  expect_error(plot(x, indices = 3), "indices")
  expect_error(plot(x, indices = 0), "indices")
  expect_error(plot(x, indices = 1.5), "indices")
})
