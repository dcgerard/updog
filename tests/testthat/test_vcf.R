skip_vcf <- function() {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("GenomicRanges")
  skip_if_not_installed("S4Vectors")
  skip_if_not_installed("IRanges")
  skip_if_not_installed("Biostrings")
}

## Sort inddf so that two multidog objects can be compared row by row
sort_inddf <- function(inddf) {
  out <- inddf[order(inddf$snp, inddf$ind), ]
  rownames(out) <- NULL
  out
}

fit_snpdat <- function(nsnp = 3) {
  data("snpdat", package = "updog")
  refmat  <- reshape2::acast(data = snpdat, formula = snp ~ id, value.var = "counts")
  sizemat <- reshape2::acast(data = snpdat, formula = snp ~ id, value.var = "size")
  refmat  <- refmat[seq_len(nsnp), , drop = FALSE]
  sizemat <- sizemat[seq_len(nsnp), , drop = FALSE]
  if (nsnp >= 2) {
    sizemat[2, 5] <- NA ## a missing individual
    refmat[2, 5]  <- NA
  }
  utils::capture.output({
    mout <- multidog(refmat = refmat, sizemat = sizemat, ploidy = 6,
                     model = "s1", p1_id = "Xushu18", nc = 1)
  })
  list(mout = mout, refmat = refmat, sizemat = sizemat)
}

test_that("export_vcf followed by reimport_vcf recovers the multidog object", {
  skip_vcf()
  fit  <- fit_snpdat()
  mout <- fit$mout
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)

  expect_identical(export_vcf(obj = mout, filename = vcffile), vcffile)
  mout2 <- suppressWarnings(reimport_vcf(file = vcffile))

  expect_true(is.multidog(mout2))
  expect_equal(mout2$snpdf, mout$snpdf, tolerance = 10^-10)
  expect_identical(unique(mout2$inddf$snp), mout$snpdf$snp)

  a <- sort_inddf(mout$inddf)
  b <- sort_inddf(mout2$inddf)
  expect_identical(colnames(b), colnames(a))
  ## counts and genotypes are exact; VCF Floats are 32-bit
  expect_identical(b[, c("snp", "ind")], a[, c("snp", "ind")])
  expect_equal(b[, c("ref", "size", "geno")], a[, c("ref", "size", "geno")],
               tolerance = 0)
  expect_equal(b, a, tolerance = 10^-5)
})

test_that("export_vcf writes spec-conforming columns and genotypes in terms of ALT", {
  skip_vcf()
  fit  <- fit_snpdat()
  mout <- fit$mout
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  export_vcf(obj = mout, filename = vcffile)

  lines  <- readLines(vcffile)
  header <- lines[startsWith(lines, "##")]
  expect_true(any(grepl("^##ALT=<ID=ALT,", header)))
  expect_true(any(grepl("^##FORMAT=<ID=AD,Number=R,", header)))
  expect_true(any(grepl("^##FORMAT=<ID=GP,Number=7,", header)))

  body <- utils::read.table(text = lines[!startsWith(lines, "#")], sep = "\t",
                            comment.char = "", colClasses = "character")
  expect_identical(body[[3]], mout$snpdf$snp) ## ID column
  expect_true(all(body[[4]] == "N"))          ## REF
  expect_true(all(body[[5]] == "<ALT>"))      ## ALT
  expect_true(all(startsWith(body[[9]], "GT:")))

  ## Check one individual by hand
  vcf <- suppressWarnings(VariantAnnotation::readVcf(vcffile))
  g   <- VariantAnnotation::geno(vcf)
  row <- mout$inddf[!is.na(mout$inddf$geno), ][1, ]
  i <- match(row$snp, rownames(vcf))
  j <- match(row$ind, colnames(vcf))
  nalt <- sum(strsplit(g$GT[i, j], "/")[[1]] == "1")
  expect_equal(nalt, 6 - row$geno)
  expect_equal(unlist(g$AD[i, j]), c(row$ref, row$size - row$ref))
  expect_equal(g$DS[i, j], 6 - row$postmean, tolerance = 10^-5)
  expect_equal(g$GP[i, j, ], unlist(row[paste0("Pr_", 6:0)]), tolerance = 10^-5,
               ignore_attr = TRUE)

  ## The missing individual has a missing genotype
  miss <- mout$inddf[is.na(mout$inddf$geno), ][1, ]
  expect_identical(g$GT[match(miss$snp, rownames(vcf)), match(miss$ind, colnames(vcf))],
                   "./././././.")
})

test_that("export_vcf and reimport_vcf work with a single SNP", {
  skip_vcf()
  fit  <- fit_snpdat(nsnp = 1)
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  export_vcf(obj = fit$mout, filename = vcffile)
  mout2 <- suppressWarnings(reimport_vcf(file = vcffile))
  expect_equal(nrow(mout2$snpdf), 1)
  expect_equal(sort_inddf(mout2$inddf), sort_inddf(fit$mout$inddf), tolerance = 10^-5)
})

test_that("import_vcf recovers the read counts written by export_vcf", {
  skip_vcf()
  fit <- fit_snpdat()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  export_vcf(obj = fit$mout, filename = vcffile)

  counts <- suppressWarnings(import_vcf(vcffile))
  inds <- colnames(counts$refmat)
  expect_equal(counts$refmat, fit$refmat[, inds])
  expect_equal(counts$sizemat, fit$sizemat[, inds])
})

write_test_vcf <- function(file, ad = TRUE, ids = TRUE) {
  hdr <- c("##fileformat=VCFv4.3",
           "##contig=<ID=chr1>",
           if (ad) "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
           "##FORMAT=<ID=RO,Number=1,Type=Integer,Description=\"Ref count\">",
           "##FORMAT=<ID=AO,Number=A,Type=Integer,Description=\"Alt count\">",
           paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                 "FORMAT", "ind1", "ind2", sep = "\t"))
  fmt <- if (ad) "AD:RO:AO" else "RO:AO"
  cell <- function(r, a) if (ad) paste0(paste(r, a, sep = ","), ":", r, ":", a) else paste0(r, ":", a)
  body <- c(paste("chr1", "100", if (ids) "snp1" else ".", "A", "G", ".", ".", ".", fmt,
                  cell(10, 5), if (ad) ".:.:." else ".:.", sep = "\t"),
            paste("chr1", "200", if (ids) "snp2" else ".", "C", "T,G", ".", ".", ".", fmt,
                  if (ad) "1,2,3:1:2,3" else "1:2,3", if (ad) "4,5,6:4:5,6" else "4:5,6", sep = "\t"),
            paste("chr1", "300", if (ids) "snp3" else ".", "G", "A", ".", ".", ".", fmt,
                  cell(0, 8), cell(6, 6), sep = "\t"))
  writeLines(c(hdr, body), file)
}

test_that("import_vcf reads AD, drops multiallelic sites, and keeps missing values", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  write_test_vcf(vcffile)

  expect_warning(counts <- import_vcf(vcffile), "more than one ALT allele")
  expect_identical(rownames(counts$refmat), c("snp1", "snp3"))
  expect_identical(colnames(counts$refmat), c("ind1", "ind2"))
  expect_equal(unname(counts$refmat),  matrix(c(10, 0, NA, 6), nrow = 2))
  expect_equal(unname(counts$sizemat), matrix(c(15, 8, NA, 12), nrow = 2))

  ## explicit fields give the same answer
  expect_warning(counts2 <- import_vcf(vcffile, ref_field = "RO", alt_field = "AO"))
  expect_equal(counts2, counts)
})

test_that("import_vcf falls back on RO/AO only when ad_field is the default", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  write_test_vcf(vcffile, ad = FALSE, ids = FALSE)

  expect_message(counts <- suppressWarnings(import_vcf(vcffile)), "RO and AO")
  expect_equal(unname(counts$refmat), matrix(c(10, 0, NA, 6), nrow = 2))
  ## no IDs: readVcf names the variants CHROM:POS_REF/ALT
  expect_identical(rownames(counts$refmat), c("chr1:100_A/G", "chr1:300_G/A"))

  expect_error(import_vcf(vcffile, ad_field = "XX"), "no genotype field")
  expect_error(import_vcf(vcffile, ref_field = "RO"), "both ref_field and alt_field")
})

test_that("reimport_vcf refuses files not written by export_vcf", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  write_test_vcf(vcffile)
  expect_error(reimport_vcf(vcffile), "not written by export_vcf")
})

test_that("export_vcf rejects SNP names that would break the VCF, but allows colons", {
  skip_vcf()
  fit <- fit_snpdat()
  mout <- fit$mout
  rename <- function(obj, newnames) {
    obj$snpdf$snp <- newnames[match(obj$snpdf$snp, rownames(fit$refmat))]
    obj$inddf$snp <- newnames[match(obj$inddf$snp, rownames(fit$refmat))]
    obj
  }
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)

  expect_error(export_vcf(rename(mout, c("a b", "c;d", "ok")), vcffile),
               "SNP names cannot contain")
  expect_error(export_vcf(rename(mout, c("ok1", "e=f", "g,h")), vcffile),
               "SNP names cannot contain")

  newnames <- c("chr1:100_A/G", "chr1:200_C/T", "chr2:50_G/A")
  mout <- rename(mout, newnames)
  export_vcf(obj = mout, filename = vcffile)
  mout2 <- suppressWarnings(reimport_vcf(file = vcffile))
  expect_identical(mout2$snpdf$snp, newnames)
})

test_that("export_vcf bgzips the file when the name ends in .gz", {
  skip_vcf()
  fit <- fit_snpdat()
  vcffile <- tempfile(fileext = ".vcf.gz")
  on.exit(unlink(vcffile), add = TRUE)
  export_vcf(obj = fit$mout, filename = vcffile)
  expect_identical(readBin(vcffile, "raw", 2), as.raw(c(0x1f, 0x8b)))
  mout2 <- suppressWarnings(reimport_vcf(file = vcffile))
  expect_equal(sort_inddf(mout2$inddf), sort_inddf(fit$mout$inddf), tolerance = 10^-5)
})
