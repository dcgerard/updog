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

## Fitting multidog() is the slow part of these tests, so fit it once, the
## first time a test asks for it, and reuse the fit.
fit_cache <- new.env()
get_fit <- function() {
  if (is.null(fit_cache$fit)) {
    fit_cache$fit <- fit_snpdat()
  }
  fit_cache$fit
}

test_that("export_vcf followed by reimport_vcf recovers the multidog object", {
  skip_vcf()
  fit  <- get_fit()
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
  fit  <- get_fit()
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
  ## multidog() fits each SNP separately, so the first SNP of the shared fit
  ## is the same as fitting that SNP alone
  mout1 <- filter_snp(get_fit()$mout, seq_along(snp) == 1)
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  export_vcf(obj = mout1, filename = vcffile)
  mout2 <- suppressWarnings(reimport_vcf(file = vcffile))
  expect_equal(nrow(mout2$snpdf), 1)
  expect_equal(sort_inddf(mout2$inddf), sort_inddf(mout1$inddf), tolerance = 10^-5)
})

test_that("import_vcf recovers the read counts written by export_vcf", {
  skip_vcf()
  fit <- get_fit()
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

test_that("import_vcf reads plain gzip files and a misplaced ##fileformat line", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  write_test_vcf(vcffile)
  expected <- suppressWarnings(import_vcf(vcffile))

  ## ordinary gzip, not bgzip
  gzfile_path <- tempfile(fileext = ".vcf.gz")
  on.exit(unlink(gzfile_path), add = TRUE)
  con <- gzfile(gzfile_path, open = "w")
  writeLines(readLines(vcffile), con)
  close(con)
  expect_equal(suppressWarnings(import_vcf(gzfile_path)), expected)

  ## ##fileformat after another meta-information line (as PolyOrigin writes)
  lines <- readLines(vcffile)
  badfile <- tempfile(fileext = ".vcf")
  on.exit(unlink(badfile), add = TRUE)
  writeLines(c("##source=PolyOrigin", lines), badfile)
  expect_message(counts <- suppressWarnings(import_vcf(badfile)), "##fileformat")
  expect_equal(counts, expected)

  ## no ##fileformat line at all
  writeLines(lines[-1], badfile)
  expect_error(import_vcf(badfile), "no ##fileformat line")
  expect_error(import_vcf(tempfile()), "does not exist")
})

test_that("import_vcf reads FORMAT fields that the header does not declare (PolyOrigin)", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf.gz")
  on.exit(unlink(vcffile), add = TRUE)
  con <- gzfile(vcffile, open = "w")
  writeLines(c(
    "##source=PolyOrigin",
    "##fileformat=VCFv4.3",
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
          "FORMAT", "ind1", "ind2", sep = "\t"),
    paste("chr1", "50000", "chr1_1", "N", ".", ".", ".", "LINKAGEGROUP=chr1",
          "AD", "9,20", "37,14", sep = "\t"),
    paste("chr1", "60000", "chr1_2", "N", ".", ".", ".", "LINKAGEGROUP=chr1",
          "AD", "3,0", ".", sep = "\t")
  ), con)
  close(con)
  expect_message(
    expect_message(counts <- import_vcf(vcffile), "not declared"),
    "##fileformat")
  expect_identical(rownames(counts$refmat), c("chr1_1", "chr1_2"))
  expect_equal(unname(counts$refmat),  matrix(c(9, 3, 37, NA), nrow = 2))
  expect_equal(unname(counts$sizemat), matrix(c(29, 3, 51, NA), nrow = 2))

  ## a file with genotypes but no read counts is an error that lists GT
  con <- gzfile(vcffile, open = "w")
  writeLines(c(
    "##fileformat=VCFv4.3",
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
          "FORMAT", "ind1", sep = "\t"),
    paste("chr1", "50000", "chr1_1", "N", ".", ".", ".", ".", "GT", "0|1", sep = "\t")
  ), con)
  close(con)
  expect_error(suppressMessages(import_vcf(vcffile)), "Available genotype fields: GT")
})

test_that("import_vcf warns when every read count is missing", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  write_test_vcf(vcffile)
  lines <- readLines(vcffile)
  lines <- sub("##FORMAT=<ID=RO", "##FORMAT=<ID=XO,Number=1,Type=Integer,Description=\"x\">\n##FORMAT=<ID=RO", lines, fixed = TRUE)
  writeLines(lines, vcffile)
  expect_warning(
    expect_warning(import_vcf(vcffile, ref_field = "XO", alt_field = "AO"),
                   "all read counts are missing"),
    "more than one ALT allele")
})

test_that("import_vcf reads the example sweet potato VCF file (RD and AD from VarScan)", {
  skip_vcf()
  vcffile <- system.file("extdata", "sweetpotato_example.vcf.gz", package = "updog")
  expect_true(file.exists(vcffile))
  expect_message(counts <- import_vcf(vcffile), "RD field for the REF counts")
  expect_identical(dim(counts$refmat), c(50L, 143L))
  expect_identical(colnames(counts$refmat)[[1]], "Xushu18")
  expect_identical(dimnames(counts$refmat), dimnames(counts$sizemat))
  expect_true(all(counts$refmat <= counts$sizemat, na.rm = TRUE))
  expect_true(mean(is.na(counts$sizemat)) < 0.1)

  ## same as choosing the fields explicitly
  expect_equal(import_vcf(vcffile, ref_field = "RD", alt_field = "AD"), counts)

  ## an explicit ad_field with one value per sample is an error
  expect_error(import_vcf(vcffile, ad_field = "AD"), "Number=1")
})

test_that("import_vcf removes monomorphic sites but keeps ALT '.' sites with counts", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  writeLines(c(
    "##fileformat=VCFv4.0",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=AD,Number=.,Type=Integer,Description=\"Allelic depths\">",
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
          "FORMAT", "ind1", "ind2", sep = "\t"),
    paste("01", "100", "snp1", "A", "G", ".", "PASS", ".", "GT:AD",
          "0/1:3,4", ".:0,0", sep = "\t"),
    paste("01", "200", "snp2", "C", ".", ".", "PASS", ".", "GT:AD",
          "0/0:188", "0/0:75", sep = "\t"),
    ## PolyOrigin writes REF N and ALT . for SNPs whose bases it does not know
    paste("01", "300", "snp3", "N", ".", ".", "PASS", ".", "GT:AD",
          "./.:9,20", "./.:37,14", sep = "\t")
  ), vcffile)
  expect_warning(counts <- import_vcf(vcffile), "no ALT allele")
  expect_identical(rownames(counts$refmat), c("snp1", "snp3"))
  expect_equal(unname(counts$refmat),  matrix(c(3, 9, 0, 37), nrow = 2))
  expect_equal(unname(counts$sizemat), matrix(c(7, 29, 0, 51), nrow = 2))
})

test_that("import_vcf uses RA/AA (early freebayes) when there is no AD field", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  writeLines(c(
    "##fileformat=VCFv4.0",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=RA,Number=1,Type=Integer,Description=\"Reference allele observations\">",
    "##FORMAT=<ID=AA,Number=1,Type=Integer,Description=\"Alternate allele observations\">",
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
          "FORMAT", "ind1", "ind2", sep = "\t"),
    paste("chr1", "100", "snp1", "G", "T", ".", ".", ".", "GT:RA:AA",
          "0/0/0/1:12:3", ".", sep = "\t")
  ), vcffile)
  expect_message(counts <- import_vcf(vcffile), "RA and AA")
  expect_equal(unname(counts$refmat),  matrix(c(12, NA), nrow = 1))
  expect_equal(unname(counts$sizemat), matrix(c(15, NA), nrow = 1))
})

test_that("import_vcf explains when a file has no VCF header", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  writeLines(paste("chr1", "100", ".", "A", "G", ".", ".", ".", "GT:AD",
                   "0/1:3,4", "0/0:5,0", sep = "\t"), vcffile)
  expect_error(import_vcf(vcffile), "no VCF header")
})

test_that("import_vcf uses BSDP (NGSEP) when there is no AD field", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  writeLines(c(
    "##fileformat=VCFv4.2",
    "##contig=<ID=chr1>",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=ADP,Number=R,Type=Integer,Description=\"Allele counts\">",
    "##FORMAT=<ID=BSDP,Number=4,Type=Integer,Description=\"Counts of A,C,G,T\">",
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
          "FORMAT", "ind1", "ind2", sep = "\t"),
    paste("chr1", "100", "snp1", "T", "C", ".", ".", ".", "GT:BSDP",
          "0/1:0,1,0,5", "0/0:0,0,0,9", sep = "\t"),
    paste("chr1", "200", "snp2", "g", "A", ".", ".", ".", "GT:BSDP",
          "0/1:2,0,7,1", "./.:.", sep = "\t"),
    paste("chr1", "300", "snp3", "AT", "A", ".", ".", ".", "GT:BSDP",
          "0/1:3,0,0,4", "0/0:1,0,0,2", sep = "\t")
  ), vcffile)

  expect_message(
    expect_warning(counts <- import_vcf(vcffile), "single-base"),
    "BSDP")
  expect_identical(rownames(counts$refmat), c("snp1", "snp2", "snp3"))
  expect_equal(unname(counts$refmat),  matrix(c(5, 7, NA, 9, NA, NA), nrow = 3))
  expect_equal(unname(counts$sizemat), matrix(c(6, 9, NA, 9, NA, NA), nrow = 3))
})

test_that("import_vcf handles Windows line endings and lines missing trailing samples", {
  skip_vcf()
  vcffile <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcffile), add = TRUE)
  txt <- c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
    paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
          "FORMAT", "ind1", "ind2", sep = "\t"),
    paste("chr1", "100", "snp1", "A", "G", ".", ".", ".", "GT:AD",
          "0/1:3,4", "0/0:5,0", sep = "\t"),
    paste("chr1", "200", "snp2", "C", "T", ".", ".", ".", "GT:AD",
          "0/1:1,2", sep = "\t"))
  writeBin(charToRaw(paste0(paste(txt, collapse = "\r\n"), "\r\n")), vcffile)
  counts <- import_vcf(vcffile)
  expect_identical(colnames(counts$refmat), c("ind1", "ind2"))
  expect_equal(unname(counts$refmat),  matrix(c(3, 1, 5, NA), nrow = 2))
  expect_equal(unname(counts$sizemat), matrix(c(7, 3, 5, NA), nrow = 2))
})

test_that("vcf_field_value extracts values from list, array, and matrix fields", {
  x <- matrix(list(c(1L, 2L), NA_integer_, integer(0), c(3L, 4L, 5L)), nrow = 2)
  expect_equal(vcf_field_value(x, 1), matrix(c(1, NA, NA, 3), nrow = 2))
  expect_equal(vcf_field_value(x, 2), matrix(c(2, NA, NA, 4), nrow = 2))
  expect_equal(vcf_field_value(x, 3), matrix(c(NA, NA, NA, 5), nrow = 2))
  a <- array(1:8, dim = c(2, 2, 2))
  expect_equal(vcf_field_value(a, 2), matrix(as.numeric(5:8), nrow = 2))
  expect_equal(vcf_field_value(a, 3), matrix(NA_real_, nrow = 2, ncol = 2))
  ## readVcf() reads "." in a fixed-Number field as NA followed by zeros
  a2 <- array(c(NA, 1L, NA, 2L, 0L, 0L, 0L, 3L), dim = c(2, 2, 2))
  expect_equal(vcf_field_value(a2, 1), matrix(c(NA, 1, NA, 2), nrow = 2))
  expect_equal(vcf_field_value(a2, 2), matrix(c(NA, 0, NA, 3), nrow = 2))
  m <- matrix(1:4, nrow = 2)
  expect_equal(vcf_field_value(m, 1), matrix(as.numeric(1:4), nrow = 2))
  expect_equal(vcf_field_value(m, 2), matrix(NA_real_, nrow = 2, ncol = 2))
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
  fit <- get_fit()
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
  fit <- get_fit()
  vcffile <- tempfile(fileext = ".vcf.gz")
  on.exit(unlink(vcffile), add = TRUE)
  export_vcf(obj = fit$mout, filename = vcffile)
  expect_identical(readBin(vcffile, "raw", 2), as.raw(c(0x1f, 0x8b)))
  mout2 <- suppressWarnings(reimport_vcf(file = vcffile))
  expect_equal(sort_inddf(mout2$inddf), sort_inddf(fit$mout$inddf), tolerance = 10^-5)
})
