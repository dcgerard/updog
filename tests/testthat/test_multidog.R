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
