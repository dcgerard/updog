################
## Reading and writing VCF files
################

#' Stop unless the Bioconductor packages used for VCF input/output are installed
#'
#' @param fname The name of the calling function, used in the error message.
#'
#' @author David Gerard
#'
#' @noRd
check_vcf_packages <- function(fname) {
  pkgs <- c("VariantAnnotation", "GenomicRanges", "S4Vectors", "IRanges", "Biostrings",
            "Rsamtools")
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, FUN.VALUE = logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(paste0(fname, ": the following Bioconductor packages are required but not installed: ",
                paste(missing_pkgs, collapse = ", "), "\n",
                "To install, run in R:\n\n",
                "install.packages(\"BiocManager\")\n",
                "BiocManager::install(c(",
                paste0("\"", pkgs, "\"", collapse = ", "),
                "))\n"),
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Read and repair the header of a VCF file
#'
#' htslib (and so \code{VariantAnnotation::readVcf()}) needs the
#' \code{##fileformat} line to be first, and only reads the FORMAT fields
#' declared in the header. This reads the header and fixes two common
#' deviations: a \code{##fileformat} line that is in the header but not
#' first, and FORMAT fields that are used but not declared (both as written
#' by, e.g., PolyOrigin). Undeclared fields are found from the first 1000 or
#' so variants.
#'
#' @param file The path to a VCF file: plain text, gzip, or bgzip.
#' @param fname The name of the calling function, used in messages.
#'
#' @return A list with \code{con}, an open connection positioned after the
#'     lines already read (the caller must close it); \code{header}, the
#'     repaired header lines (ending with the \code{#CHROM} line, if any);
#'     \code{buffer}, the variant lines already read; and \code{changed},
#'     whether the header was repaired.
#'
#' @author David Gerard
#'
#' @noRd
read_vcf_header <- function(file, fname) {
  if (!file.exists(file)) {
    stop(fname, ": the file ", file, " does not exist.", call. = FALSE)
  }
  ## gzfile() reads plain text and gzip (including bgzip) files
  con <- gzfile(file, open = "r")

  ## meta-information lines, then the lines after them
  meta <- character()
  rest <- character()
  repeat {
    chunk <- readLines(con, n = 1000, warn = FALSE)
    if (length(chunk) == 0) break
    is_meta <- startsWith(chunk, "##")
    if (all(is_meta)) {
      meta <- c(meta, chunk)
    } else {
      first_other <- which(!is_meta)[[1]]
      meta <- c(meta, chunk[seq_len(first_other - 1)])
      rest <- chunk[first_other:length(chunk)]
      break
    }
  }
  if (length(rest) < 1000) {
    ## make sure some variants are available to look for undeclared fields
    rest <- c(rest, readLines(con, n = 1000, warn = FALSE))
  }

  ffline <- which(startsWith(meta, "##fileformat="))
  if (length(ffline) == 0) {
    close(con)
    if (length(meta) == 0 && !any(startsWith(rest, "#CHROM"))) {
      stop(fname, ": ", file, " has no VCF header (no ##fileformat or #CHROM ",
           "line), so it has no sample names or field definitions. It may be ",
           "the body of a VCF file without its header.", call. = FALSE)
    }
    stop(fname, ": ", file, " is not a VCF file: it has no ##fileformat line.",
         call. = FALSE)
  }
  changed <- FALSE
  if (ffline[[1]] != 1) {
    message(fname, ": the ##fileformat line is not the first line of ", file,
            ", as the VCF specification requires. Reading a corrected copy.")
    meta <- c(meta[ffline[[1]]], meta[-ffline[[1]]])
    changed <- TRUE
  }

  ## FORMAT fields used in the variants but not declared in the header
  datalines <- rest[!startsWith(rest, "#")]
  used <- unique(unlist(strsplit(vapply(strsplit(datalines, "\t", fixed = TRUE),
                                        function(x) if (length(x) >= 9) x[[9]] else "",
                                        FUN.VALUE = character(1)),
                                 ":", fixed = TRUE)))
  used <- setdiff(used, c("", "."))
  declared <- sub("^##FORMAT=<ID=([^,>]+).*$", "\\1",
                  meta[startsWith(meta, "##FORMAT=<ID=")])
  undeclared <- setdiff(used, declared)
  if (length(undeclared) > 0) {
    message(fname, ": the FORMAT field(s) ", paste(undeclared, collapse = ", "),
            " are not declared in the header of ", file,
            ". Reading a copy that declares them with their standard definitions.")
    meta <- append(meta, format_declarations(undeclared), after = 1)
    changed <- TRUE
  }

  is_chrom <- startsWith(rest, "#CHROM")
  list(con     = con,
       header  = c(meta, rest[is_chrom]),
       buffer  = rest[!startsWith(rest, "#") & nzchar(rest)],
       changed = changed)
}

#' Make a VCF file readable by htslib
#'
#' Writes a corrected copy of \code{file} to a temporary file if
#' \code{\link{read_vcf_header}()} had to repair its header, or if it is
#' compressed with ordinary gzip rather than bgzip (which htslib cannot read).
#'
#' @inheritParams read_vcf_header
#'
#' @return The path to a file htslib can read: \code{file} itself, or a
#'     temporary file. If a temporary file, it has the attribute
#'     \code{"tempfile"} set to \code{TRUE} so the caller can delete it.
#'
#' @author David Gerard
#'
#' @noRd
readable_vcf_file <- function(file, fname) {
  h <- read_vcf_header(file, fname)
  on.exit(close(h$con), add = TRUE)

  con <- file(file, open = "rb", raw = TRUE)
  magic <- readBin(con, what = "raw", n = 18)
  close(con)
  is_gzip <- length(magic) >= 3 &&
    magic[[1]] == as.raw(0x1f) && magic[[2]] == as.raw(0x8b)
  ## bgzip blocks are gzip members with an extra field (FLG.FEXTRA) whose
  ## subfield identifiers are "B" and "C"
  is_bgzf <- is_gzip && length(magic) >= 14 &&
    as.logical(bitwAnd(as.integer(magic[[4]]), 4L)) &&
    magic[[13]] == charToRaw("B") && magic[[14]] == charToRaw("C")
  if (!h$changed && (!is_gzip || is_bgzf)) {
    return(file)
  }

  tmpfile <- tempfile(fileext = ".vcf")
  outcon <- file(tmpfile, open = "w")
  on.exit(close(outcon), add = TRUE)
  writeLines(c(h$header, h$buffer), outcon)
  repeat {
    chunk <- readLines(h$con, n = 100000, warn = FALSE)
    if (length(chunk) == 0) break
    writeLines(chunk, outcon)
  }
  attr(tmpfile, "tempfile") <- TRUE
  tmpfile
}

#' Header lines declaring FORMAT fields
#'
#' Standard definitions for FORMAT fields that a VCF file uses but does not
#' declare. Fields that are not known are declared as strings with any number
#' of values.
#'
#' @param ids The FORMAT field IDs.
#'
#' @return A character vector of \code{##FORMAT} header lines.
#'
#' @author David Gerard
#'
#' @noRd
format_declarations <- function(ids) {
  known <- list(
    GT   = c("1", "String",  "Genotype"),
    AD   = c("R", "Integer", "Allelic depths for the REF and ALT alleles"),
    DP   = c("1", "Integer", "Read depth"),
    RO   = c("1", "Integer", "REF allele observation count"),
    AO   = c("A", "Integer", "ALT allele observation count"),
    RD   = c("1", "Integer", "Depth of REF-supporting bases"),
    BSDP = c("4", "Integer", "Read counts of A, C, G, and T"),
    GQ   = c("1", "Float",   "Genotype quality"),
    DS   = c("A", "Float",   "ALT allele dosage"))
  vapply(ids, function(id) {
    def <- if (id %in% names(known)) known[[id]] else c(".", "String", "Undeclared field")
    paste0("##FORMAT=<ID=", id, ",Number=", def[[1]], ",Type=", def[[2]],
           ",Description=\"", def[[3]], " (declared by updog)\">")
  }, FUN.VALUE = character(1), USE.NAMES = FALSE)
}

#' Pull one allele's values out of a genotype field from a VCF object
#'
#' \code{\link[VariantAnnotation]{readVcf}()} returns a genotype field as a
#' matrix (\code{Number=1}), a 3-dimensional array (fixed \code{Number > 1}),
#' or a matrix of lists (\code{Number=R}, \code{A}, \code{G}, or \code{.}).
#' This returns a numeric SNP by sample matrix with the \code{which}th value of
#' each cell, and \code{NA} when that value is missing.
#'
#' @param x A genotype field from \code{VariantAnnotation::geno()}.
#' @param which Which value to extract from each cell.
#'
#' @author David Gerard
#'
#' @noRd
vcf_field_value <- function(x, which = 1) {
  if (is.list(x)) {
    ## vectorized version of x[[i]][[which]] for each cell i (NA when
    ## x[[i]] has fewer than which values)
    lens  <- lengths(x)
    flat  <- suppressWarnings(as.numeric(unlist(x, use.names = FALSE)))
    start <- cumsum(lens) - lens
    out   <- rep(NA_real_, length(x))
    ok    <- lens >= which
    out[ok] <- flat[start[ok] + which]
    out <- matrix(out, nrow = nrow(x), ncol = ncol(x))
  } else if (length(dim(x)) == 3) {
    if (dim(x)[[3]] < which) {
      out <- matrix(NA_real_, nrow = dim(x)[[1]], ncol = dim(x)[[2]])
    } else {
      out <- x[, , which, drop = FALSE]
      dim(out) <- dim(x)[1:2]
      ## readVcf() reads a missing value (".") in a fixed-Number field as
      ## NA followed by zeros, so treat those cells as missing
      cells <- matrix(x, nrow = dim(x)[[1]] * dim(x)[[2]], ncol = dim(x)[[3]])
      rest <- cells[, -1, drop = FALSE]
      dot <- is.na(cells[, 1]) & rowSums(is.na(rest) | rest != 0) == 0
      out[dot] <- NA
    }
  } else {
    if (which == 1) {
      out <- x
    } else {
      out <- matrix(NA_real_, nrow = nrow(x), ncol = ncol(x))
    }
  }
  out <- matrix(as.numeric(out), nrow = nrow(x), ncol = ncol(x))
  return(out)
}

#' Save the output of \code{\link{multidog}()} to a VCF file.
#'
#' Writes the output of \code{\link{multidog}()} to a VCF file. The file
#' can be read back into a \code{multidog} object with
#' \code{\link{reimport_vcf}()}.
#'
#' This function uses the Bioconductor packages VariantAnnotation,
#' GenomicRanges, S4Vectors, IRanges, Biostrings, and Rsamtools. You can install these
#' using the BiocManager package via:
#'
#' \code{install.packages("BiocManager")}
#'
#' \code{BiocManager::install(c("VariantAnnotation", "GenomicRanges", "S4Vectors", "IRanges", "Biostrings", "Rsamtools"))}
#'
#' To read more about the VCF format, see the official documentation
#' on the Samtools website: \url{https://samtools.github.io/hts-specs/}.
#'
#' @section Format of the VCF file:
#'
#' updog's reference allele (the allele counted in \code{refmat} and whose
#' dosage \code{multidog()} estimates) is written as the VCF REF allele, and
#' the other allele as the VCF ALT allele. updog does not know the bases, so
#' REF is written as \code{N} and ALT as the symbolic allele \code{<ALT>}.
#' The ID column contains the SNP names. updog does not know the genomic
#' positions either, so CHROM is \code{snp} and POS numbers the SNPs
#' \code{1, 2, ...} in the order of \code{obj$snpdf}.
#'
#' Following the VCF specification, the genotype fields are in terms of the
#' ALT allele. So, writing \eqn{K} for the ploidy:
#' \describe{
#'   \item{\code{GT}}{The posterior mode genotype, with the number of ALT
#'       alleles equal to \eqn{K} minus \code{geno}.}
#'   \item{\code{AD}}{The REF and ALT read counts: \code{ref} and
#'       \code{size - ref}.}
#'   \item{\code{DP}}{The total read count, \code{size}.}
#'   \item{\code{DS}}{The posterior mean ALT dosage, \eqn{K} minus
#'       \code{postmean}.}
#'   \item{\code{GP}}{The genotype posterior probabilities, ordered by the
#'       number of ALT alleles, so the \eqn{j}th value (\eqn{j = 0, \ldots, K})
#'       is \code{Pr_}\eqn{(K - j)}.}
#'   \item{\code{GL}}{The genotype log-likelihoods, on the log10 scale, in the
#'       same order as \code{GP}.}
#' }
#' \code{GP} and \code{GL} are declared with a fixed \code{Number} of
#' \eqn{K + 1} rather than \code{Number=G}, because
#' \code{VariantAnnotation::readVcf()} assumes diploidy for \code{Number=G}
#' fields and would drop values for polyploids. Some tools (e.g., htslib)
#' print a warning about this declaration but read the file fine.
#'
#' Every column of \code{obj$snpdf} is written as an INFO field with the same
#' name. Unlike the genotype fields, these keep updog's conventions, so
#' \code{Pr_k} in INFO is the prior probability of \eqn{k} copies of the REF
#' allele.
#'
#' @param obj An object of class \code{\link{multidog}()}.
#' @param filename A string, the path to save the VCF file. If it ends in
#'     \code{.gz}, the file is compressed with bgzip (via
#'     \code{Rsamtools::bgzip()}), which any gzip reader can read and which
#'     htslib tools such as bcftools and tabix can index.
#'
#' @return Invisibly returns \code{filename}. Called for its side effect of
#'     writing a VCF file.
#'
#' @seealso
#' \describe{
#'   \item{\code{\link{reimport_vcf}()}}{For reading the VCF file back into
#'       a \code{multidog} object.}
#'   \item{\code{\link{import_vcf}()}}{For reading read counts from a VCF
#'       file to use in \code{\link{multidog}()}.}
#' }
#'
#' @examples
#' \donttest{
#' if (requireNamespace("VariantAnnotation", quietly = TRUE) &&
#'     requireNamespace("Biostrings", quietly = TRUE)) {
#'   data("snpdat")
#'   refmat <- reshape2::acast(data = snpdat,
#'                             formula = snp ~ id,
#'                             value.var = "counts")
#'   sizemat <- reshape2::acast(data = snpdat,
#'                              formula = snp ~ id,
#'                              value.var = "size")
#'   mout <- multidog(refmat = refmat,
#'                    sizemat = sizemat,
#'                    ploidy = 6,
#'                    model = "s1",
#'                    p1_id = "Xushu18")
#'   vcffile <- tempfile(fileext = ".vcf")
#'   export_vcf(obj = mout, filename = vcffile)
#'   mout2 <- reimport_vcf(file = vcffile)
#' }
#' }
#'
#' @author David Gerard
#'
#' @export
export_vcf <- function(obj, filename) {
  check_vcf_packages("export_vcf")
  assertthat::assert_that(is.multidog(obj))
  assertthat::assert_that(is.character(filename), length(filename) == 1)

  ploidy <- unique(obj$snpdf$ploidy)
  if (length(ploidy) != 1) {
    stop("export_vcf: all SNPs must have the same ploidy.")
  }
  nsnp <- nrow(obj$snpdf)
  if (nsnp == 0) {
    stop("export_vcf: obj contains no SNPs.")
  }
  snpvec <- as.character(obj$snpdf$snp)
  bad_snps <- snpvec[grepl("[[:space:];=,]", snpvec)]
  if (length(bad_snps) > 0) {
    stop(paste0("export_vcf: SNP names cannot contain whitespace, ';', '=', or ',' ",
                "in a VCF file. Rename these SNPs: ",
                paste(utils::head(bad_snps, 5), collapse = ", "),
                if (length(bad_snps) > 5) ", ..."))
  }

  ## Individual-level values. Rows are SNPs (in snpdf order), columns are
  ## individuals, and the third dimension (if any) is the variable.
  refmat  <- format_multidog(x = obj, varname = "ref")
  indvec  <- colnames(refmat)
  nind    <- length(indvec)
  refmat  <- unname(refmat)
  sizemat <- unname(format_multidog(x = obj, varname = "size"))
  genomat <- unname(format_multidog(x = obj, varname = "geno"))
  meanmat <- unname(format_multidog(x = obj, varname = "postmean"))
  postarr <- unname(format_multidog(x = obj, varname = paste0("Pr_", 0:ploidy)))
  likearr <- unname(format_multidog(x = obj, varname = paste0("logL_", 0:ploidy)))

  ## Genotype fields, in terms of the ALT allele ----------------------------
  altcount <- ploidy - genomat
  gtmat <- matrix(paste(rep(".", ploidy), collapse = "/"), nrow = nsnp, ncol = nind)
  notna <- !is.na(altcount)
  gtmat[notna] <- vapply(altcount[notna], function(a) {
    paste(c(rep("0", ploidy - a), rep("1", a)), collapse = "/")
  }, FUN.VALUE = character(1))

  geno <- S4Vectors::SimpleList(
    GT = gtmat,
    AD = array(c(refmat, sizemat - refmat), dim = c(nsnp, nind, 2)),
    DP = sizemat,
    DS = ploidy - meanmat,
    GP = postarr[, , (ploidy + 1):1, drop = FALSE],
    GL = likearr[, , (ploidy + 1):1, drop = FALSE] / log(10)
  )

  formatdf <- S4Vectors::DataFrame(
    row.names = c("GT", "AD", "DP", "DS", "GP", "GL"),
    Number = c("1", "R", "1", "1", as.character(ploidy + 1), as.character(ploidy + 1)),
    Type = c("String", "Integer", "Integer", "Float", "Float", "Float"),
    Description = c("Posterior mode genotype",
                    "Read depth for each allele (REF, ALT)",
                    "Read depth",
                    "Posterior mean ALT allele dosage",
                    "Genotype posterior probabilities, ordered by the number of ALT alleles",
                    "Genotype log10-likelihoods, ordered by the number of ALT alleles"))

  ## INFO fields: every column of snpdf --------------------------------------
  snpdf <- obj$snpdf
  for (i in seq_along(snpdf)) {
    if (is.factor(snpdf[[i]])) {
      snpdf[[i]] <- as.character(snpdf[[i]])
    }
  }
  infonames <- colnames(snpdf)
  bad_names <- infonames[!grepl("^[A-Za-z_][0-9A-Za-z_.]*$", infonames)]
  if (length(bad_names) > 0) {
    stop(paste0("export_vcf: these columns of obj$snpdf are not valid VCF INFO IDs: ",
                paste(bad_names, collapse = ", ")))
  }
  known_desc <- c(snp      = "SNP name",
                  bias     = "Allele bias",
                  seq      = "Sequencing error rate",
                  od       = "Overdispersion",
                  prop_mis = "Proportion of individuals genotyped incorrectly",
                  num_iter = "Number of EM iterations",
                  llike    = "Maximized marginal log-likelihood",
                  ploidy   = "Ploidy",
                  model    = "Model used",
                  p1ref    = "Reference read count of parent 1",
                  p1size   = "Total read count of parent 1",
                  p2ref    = "Reference read count of parent 2",
                  p2size   = "Total read count of parent 2")
  known_desc[paste0("Pr_", 0:ploidy)] <- paste0("Prior probability of REF allele dosage ", 0:ploidy)
  infodesc <- unname(known_desc[infonames])
  infodesc[is.na(infodesc)] <- "Model-specific parameter estimate (see the par element in ?flexdog)"
  infotype <- ifelse(vapply(snpdf, is.character, FUN.VALUE = logical(1)), "String", "Float")

  infodf <- S4Vectors::DataFrame(
    row.names   = infonames,
    Number      = "1",
    Type        = unname(infotype),
    Description = infodesc)

  ## Fixed fields and positions ---------------------------------------------
  rowranges <- GenomicRanges::GRanges(
    seqnames = rep("snp", nsnp),
    ranges   = IRanges::IRanges(start = seq_len(nsnp), width = 1))
  names(rowranges) <- snpvec

  fixeddf <- S4Vectors::DataFrame(
    REF    = Biostrings::DNAStringSet(rep("N", nsnp)),
    ALT    = IRanges::CharacterList(as.list(rep("<ALT>", nsnp))),
    QUAL   = rep(NA_real_, nsnp),
    FILTER = rep(NA_character_, nsnp))

  vcfheader <- VariantAnnotation::VCFHeader(
    reference = character(),
    samples   = indvec,
    header    = IRanges::DataFrameList(
      fileformat = S4Vectors::DataFrame(row.names = "fileformat", Value = "VCFv4.3"),
      fileDate   = S4Vectors::DataFrame(row.names = "fileDate", Value = gsub("-", "", Sys.Date())),
      source     = S4Vectors::DataFrame(row.names = "source",
                                        Value = paste0("updogv", utils::packageVersion("updog"))),
      ALT        = S4Vectors::DataFrame(row.names = "ALT",
                                        Description = "The non-reference allele (updog does not record the bases)"),
      INFO       = infodf,
      FORMAT     = formatdf))

  vcfobj <- VariantAnnotation::VCF(
    rowRanges = rowranges,
    colData   = S4Vectors::DataFrame(row.names = indvec),
    exptData  = list(header = vcfheader),
    fixed     = fixeddf,
    geno      = geno,
    info      = methods::as(snpdf, "DataFrame"),
    collapsed = TRUE,
    verbose   = FALSE)

  if (grepl("\\.gz$", filename, ignore.case = TRUE)) {
    ## writeVcf() writes plain text, so write to a temporary file and bgzip it
    tmpfile <- tempfile(fileext = ".vcf")
    on.exit(unlink(tmpfile), add = TRUE)
    VariantAnnotation::writeVcf(obj = vcfobj, filename = tmpfile)
    Rsamtools::bgzip(file = tmpfile, dest = filename, overwrite = TRUE)
  } else {
    VariantAnnotation::writeVcf(obj = vcfobj, filename = filename)
  }
  invisible(filename)
}

#' Read a VCF file written by \code{\link{export_vcf}()} back into a
#' \code{multidog} object.
#'
#' This reverses \code{\link{export_vcf}()}: it converts the genotype fields
#' back to updog's conventions (in terms of the reference allele) and rebuilds
#' the \code{snpdf} and \code{inddf} data frames. See the "Format of the VCF
#' file" section of \code{\link{export_vcf}()} for the conversions.
#'
#' The SNPs are in the same order as in the original \code{snpdf}. Within each
#' SNP, the individuals are in the order of the samples in the VCF file,
#' which may differ from the order in the original \code{inddf}.
#'
#' When reading the file, you will likely see the message
#' \code{[W::bcf_hdr_check_sanity] GL should be declared as Number=G}.
#' This comes from htslib, which VariantAnnotation uses to read VCF files,
#' and can be ignored. \code{\link{export_vcf}()} declares \code{GL} (and
#' \code{GP}) with a fixed \code{Number} of the ploidy plus 1 so that
#' \code{VariantAnnotation::readVcf()} keeps all of the values for
#' polyploids. See the "Format of the VCF file" section below.
#'
#' To read read counts from a general VCF file (e.g., one produced by a variant
#' caller) to use in \code{\link{multidog}()}, use \code{\link{import_vcf}()}
#' instead.
#'
#' @inheritSection export_vcf Format of the VCF file
#'
#' @param file The path to a VCF file written by \code{\link{export_vcf}()}.
#'
#' @return An object of class \code{multidog}. See \code{\link{multidog}()}.
#'
#' @seealso \code{\link{export_vcf}()}, \code{\link{import_vcf}()}
#'
#' @inherit export_vcf examples
#'
#' @author David Gerard
#'
#' @export
reimport_vcf <- function(file) {
  check_vcf_packages("reimport_vcf")
  assertthat::assert_that(is.character(file), length(file) == 1)

  infile <- readable_vcf_file(file, fname = "reimport_vcf")
  if (isTRUE(attr(infile, "tempfile"))) {
    on.exit(unlink(infile), add = TRUE)
  }
  vcf <- suppressWarnings(VariantAnnotation::readVcf(file = as.vector(infile)))
  hdr <- VariantAnnotation::header(vcf)
  srcval <- tryCatch(S4Vectors::metadata(hdr)$header$source$Value,
                     error = function(e) NULL)
  if (is.null(srcval)) {
    srcval <- tryCatch(VariantAnnotation::meta(hdr)$source$Value,
                       error = function(e) NULL)
  }
  if (is.null(srcval) || !any(grepl("^updog", srcval))) {
    stop(paste0("reimport_vcf: ", file, " was not written by export_vcf().\n",
                "To read read counts from a general VCF file, use import_vcf()."))
  }

  ## snpdf ---------------------------------------------------------------
  snpdf <- as.data.frame(VariantAnnotation::info(vcf), optional = TRUE)
  rownames(snpdf) <- NULL
  for (i in seq_along(snpdf)) {
    if (is.integer(snpdf[[i]])) {
      snpdf[[i]] <- as.numeric(snpdf[[i]])
    }
  }
  if (!("snp" %in% colnames(snpdf))) {
    snpdf <- cbind(data.frame(snp = rownames(vcf)), snpdf)
  }
  snpdf$snp <- as.character(snpdf$snp)

  ploidy <- unique(snpdf$ploidy)
  if (length(ploidy) != 1 || is.na(ploidy)) {
    stop("reimport_vcf: could not determine a single ploidy from the INFO field.")
  }

  ## inddf ---------------------------------------------------------------
  g      <- VariantAnnotation::geno(vcf)
  nsnp   <- nrow(vcf)
  indvec <- colnames(vcf)
  nind   <- length(indvec)

  refmat  <- vcf_field_value(g$AD, which = 1)
  altmat  <- vcf_field_value(g$AD, which = 2)
  sizemat <- vcf_field_value(g$DP, which = 1)
  dsmat   <- vcf_field_value(g$DS, which = 1)

  ## convert from ALT-allele order back to REF-allele dosage k = 0, ..., ploidy
  postarr <- array(NA_real_, dim = c(nsnp, nind, ploidy + 1))
  likearr <- array(NA_real_, dim = c(nsnp, nind, ploidy + 1))
  for (k in 0:ploidy) {
    postarr[, , k + 1] <- vcf_field_value(g$GP, which = ploidy - k + 1)
    likearr[, , k + 1] <- vcf_field_value(g$GL, which = ploidy - k + 1) * log(10)
  }

  ## posterior mode from GT (number of ALT alleles), as written by export_vcf()
  gtmat <- g$GT
  altcount <- matrix(vapply(gtmat, function(x) {
    alleles <- strsplit(x, "[/|]")[[1]]
    if (length(alleles) == 0 || any(alleles == ".")) {
      NA_real_
    } else {
      sum(alleles != "0")
    }
  }, FUN.VALUE = numeric(1)), nrow = nsnp, ncol = nind)
  genomat <- ploidy - altcount

  maxpost <- matrix(NA_real_, nrow = nsnp, ncol = nind)
  notna <- !is.na(genomat)
  maxpost[notna] <- postarr[cbind(row(genomat)[notna], col(genomat)[notna], genomat[notna] + 1)]

  ## SNP-major order, matching multidog()
  snpidx <- rep(seq_len(nsnp), each = nind)
  indidx <- rep(seq_len(nind), times = nsnp)
  pick <- function(m) m[cbind(snpidx, indidx)]

  inddf <- data.frame(snp         = snpdf$snp[snpidx],
                      ind         = indvec[indidx],
                      ref         = pick(refmat),
                      size        = pick(sizemat),
                      geno        = pick(genomat),
                      postmean    = ploidy - pick(dsmat),
                      maxpostprob = pick(maxpost))
  ## fall back on AD when DP is missing but AD is not
  fillsize <- is.na(inddf$size) & !is.na(inddf$ref)
  inddf$size[fillsize] <- inddf$ref[fillsize] + pick(altmat)[fillsize]

  postdf <- as.data.frame(matrix(postarr[cbind(rep(snpidx, ploidy + 1),
                                               rep(indidx, ploidy + 1),
                                               rep(seq_len(ploidy + 1), each = nsnp * nind))],
                                 ncol = ploidy + 1,
                                 dimnames = list(NULL, paste0("Pr_", 0:ploidy))))
  likedf <- as.data.frame(matrix(likearr[cbind(rep(snpidx, ploidy + 1),
                                               rep(indidx, ploidy + 1),
                                               rep(seq_len(ploidy + 1), each = nsnp * nind))],
                                 ncol = ploidy + 1,
                                 dimnames = list(NULL, paste0("logL_", 0:ploidy))))
  inddf <- cbind(inddf, postdf, likedf)

  retlist <- list(snpdf = snpdf, inddf = inddf)
  class(retlist) <- "multidog"
  return(retlist)
}

#' Read read counts from a VCF file.
#'
#' Reads the reference and total read counts from a VCF file (e.g., one
#' produced by a variant caller) and returns them as matrices in the format
#' required by \code{\link{multidog}()}.
#'
#' By default, the counts come from the \code{AD} genotype field: the first
#' value is the REF read count and the second value is the ALT read count.
#' If \code{ad_field} is left at its default and the file has no
#' \code{AD} field but has \code{RO} and \code{AO} fields (as produced by,
#' e.g., freebayes), those are used instead, and likewise the \code{RA} and
#' \code{AA} fields of early versions of freebayes. If \code{ad_field} is left at
#' its default and the \code{AD} field holds only one value per sample
#' (declared with \code{Number=1}) and the file has an \code{RD} field, then
#' \code{RD} is used for the REF counts and \code{AD} for the ALT counts, as
#' written by VarScan. If \code{ad_field} is left at its default and the file
#' has no \code{AD}, \code{RO}, or \code{AO} fields but has a \code{BSDP}
#' field (the read counts of A, C, G, and T, as written by NGSEP), the REF and
#' ALT counts are the \code{BSDP} counts of the REF and ALT bases. Other
#' fields can be used through \code{ref_field} and \code{alt_field}.
#'
#' The total read count is the REF count plus the ALT count (not the
#' \code{DP} field, which can include reads supporting neither allele).
#' updog only models biallelic SNPs, so sites with more than one ALT allele
#' are removed with a warning, as are monomorphic sites (\code{ALT} is
#' \code{.} and the samples have only REF counts). Sites with \code{ALT}
#' \code{.} that do have REF and ALT counts (e.g., from PolyOrigin, which
#' does not record the bases) are kept. Missing counts are returned as \code{NA}.
#'
#' The row names are the variant IDs from the VCF. When the ID column is
#' missing (\code{.}), \code{VariantAnnotation::readVcf()} names the variant
#' \code{CHROM:POS_REF/ALT}.
#' Duplicated names are made unique with \code{\link{make.unique}()}, with
#' a warning.
#'
#' This function uses the Bioconductor packages VariantAnnotation,
#' GenomicRanges, S4Vectors, IRanges, Biostrings, and Rsamtools. See
#' \code{\link{export_vcf}()} for how to install them.
#'
#' @section Memory use:
#' \code{import_vcf()} reads the whole file into memory with
#' \code{VariantAnnotation::readVcf()}, which stores the read counts of each
#' genotype (each SNP and sample) as a separate R object. So memory use grows
#' with the number of genotypes (SNPs times samples), not just the size of
#' the file. As a rough guide, a file with about 54 million genotypes
#' (60,000 SNPs and 900 samples) needed about 13 GB of RAM. For larger files, split the file first (e.g., by chromosome
#' with \code{bcftools view -r}, or into groups of samples with
#' \code{bcftools view -S}), or remove SNPs you do not need (e.g., with
#' \code{bcftools view -m2 -M2 -v snps} to keep only biallelic SNPs), then
#' import each piece and combine the results with \code{\link{rbind}()} or
#' \code{\link{cbind}()}.
#'
#' To read a VCF file written by \code{\link{export_vcf}()} back into a
#' \code{multidog} object, use \code{\link{reimport_vcf}()}.
#'
#' @param file The path to a VCF file. It may be compressed with bgzip or
#'     gzip.
#' @param ad_field The name of the genotype field with the allelic depths
#'     (REF count first, then ALT count). Ignored if \code{ref_field} and
#'     \code{alt_field} are provided.
#' @param ref_field,alt_field The names of the genotype fields with the REF
#'     and ALT read counts, respectively. Provide both or neither.
#'
#' @return A list with two matrices, \code{refmat} (the REF read counts) and
#'     \code{sizemat} (the total read counts). The rows index the SNPs and
#'     the columns index the individuals, as \code{\link{multidog}()}
#'     requires.
#'
#' @seealso \code{\link{multidog}()}, \code{\link{reimport_vcf}()},
#'     \code{\link{export_vcf}()}, \code{\link{sweetpotato_example}}
#'
#' @section Example data:
#' The package includes an example VCF file of 50 SNPs from an S1 population
#' of sweet potato, written by VarScan. See \code{\link{sweetpotato_example}}.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("VariantAnnotation", quietly = TRUE) &&
#'     requireNamespace("Biostrings", quietly = TRUE)) {
#'   vcffile <- system.file("extdata", "sweetpotato_example.vcf.gz", package = "updog")
#'   counts <- import_vcf(vcffile)
#'   print(counts$refmat[1:3, 1:4])
#'   print(counts$sizemat[1:3, 1:4])
#'
#'   ## genotype the first three SNPs. Xushu18 is the parent of the S1 population.
#'   mout <- multidog(refmat = counts$refmat[1:3, ],
#'                    sizemat = counts$sizemat[1:3, ],
#'                    ploidy = 6,
#'                    model = "s1",
#'                    p1_id = "Xushu18",
#'                    nc = 1)
#'   mout$snpdf
#' }
#' }
#'
#' @author David Gerard
#'
#' @export
import_vcf <- function(file, ad_field = "AD", ref_field = NULL, alt_field = NULL) {
  check_vcf_packages("import_vcf")
  assertthat::assert_that(is.character(file), length(file) == 1)
  if (xor(is.null(ref_field), is.null(alt_field))) {
    stop("import_vcf: provide both ref_field and alt_field, or neither.")
  }

  ## a copy with a repaired header, or decompressed from gzip, if needed
  infile <- readable_vcf_file(file, fname = "import_vcf")
  if (isTRUE(attr(infile, "tempfile"))) {
    on.exit(unlink(infile), add = TRUE)
  }
  infile <- as.vector(infile)

  hdr <- suppressWarnings(VariantAnnotation::scanVcfHeader(infile))
  genohdr <- VariantAnnotation::geno(hdr)
  available <- rownames(genohdr)
  numbers <- stats::setNames(as.character(genohdr$Number), available)
  use_bsdp <- FALSE
  ## a field declared with Number=1 holds one value per sample, so it cannot
  ## hold both the REF and ALT counts
  single_value <- function(field) {
    field %in% available && identical(unname(numbers[field]), "1")
  }

  if (!is.null(ref_field)) {
    fields <- c(ref_field, alt_field)
  } else if (missing(ad_field) && single_value(ad_field) && "RD" %in% available) {
    message("import_vcf: the ", ad_field, " field has one value per sample, ",
            "so using the RD field for the REF counts and the ", ad_field,
            " field for the ALT counts (as written by, e.g., VarScan).")
    ref_field <- "RD"
    alt_field <- ad_field
    fields <- c(ref_field, alt_field)
  } else if (single_value(ad_field)) {
    stop(paste0("import_vcf: the ", ad_field, " field is declared with Number=1, ",
                "so it holds one value per sample, not both the REF and ALT read counts.\n",
                "Use ref_field and alt_field to choose the fields with the REF and ALT counts.\n",
                "Available genotype fields: ", paste(available, collapse = ", ")))
  } else if (ad_field %in% available) {
    fields <- ad_field
  } else if (missing(ad_field) && all(c("RO", "AO") %in% available)) {
    message("import_vcf: no ", ad_field, " field found. Using the RO and AO fields.")
    ref_field <- "RO"
    alt_field <- "AO"
    fields <- c(ref_field, alt_field)
  } else if (missing(ad_field) && all(c("RA", "AA") %in% available)) {
    message("import_vcf: no ", ad_field, " field found. Using the RA and AA fields ",
            "(as written by early versions of freebayes).")
    ref_field <- "RA"
    alt_field <- "AA"
    fields <- c(ref_field, alt_field)
  } else if (missing(ad_field) && "BSDP" %in% available) {
    message("import_vcf: no ", ad_field, " field found. Using the BSDP field ",
            "(read counts of A, C, G, and T, as written by NGSEP) at the REF and ALT bases.")
    use_bsdp <- TRUE
    fields <- "BSDP"
  } else {
    fields <- ad_field
  }
  missing_fields <- setdiff(fields, available)
  if (length(missing_fields) > 0) {
    stop(paste0("import_vcf: the VCF file has no genotype field(s): ",
                paste(missing_fields, collapse = ", "), ".\n",
                "Available genotype fields: ",
                if (length(available) > 0) paste(available, collapse = ", ") else "(none)",
                "\nUse ad_field, or ref_field and alt_field, to choose the read count fields."))
  }

  param <- VariantAnnotation::ScanVcfParam(fixed = "ALT", info = NA, geno = fields)
  vcf <- suppressWarnings(VariantAnnotation::readVcf(file = infile, param = param))
  if (nrow(vcf) == 0) {
    stop("import_vcf: the VCF file contains no variants.")
  }
  if (ncol(vcf) == 0) {
    stop("import_vcf: the VCF file contains no samples.")
  }
  samples <- colnames(vcf)
  g <- VariantAnnotation::geno(vcf)

  altlist <- methods::as(VariantAnnotation::alt(vcf), "CharacterList")
  nalt <- S4Vectors::elementNROWS(altlist)
  ## first ALT allele of each site (NA when there is none)
  flat  <- unlist(altlist, use.names = FALSE)
  first <- cumsum(nalt) - nalt + 1
  first_alt <- rep(NA_character_, length(nalt))
  first_alt[nalt >= 1] <- flat[first[nalt >= 1]]

  nosnv <- 0
  if (use_bsdp) {
    ## BSDP holds the read counts of A, C, G, and T, in that order. Only
    ## single-base REF and ALT alleles have counts.
    bases  <- c("A", "C", "G", "T")
    refidx <- match(toupper(as.character(VariantAnnotation::ref(vcf))), bases)
    altidx <- match(toupper(first_alt), bases)
    refmat <- matrix(NA_real_, nrow = nrow(vcf), ncol = ncol(vcf))
    altmat <- matrix(NA_real_, nrow = nrow(vcf), ncol = ncol(vcf))
    for (k in seq_along(bases)) {
      basemat <- vcf_field_value(g$BSDP, which = k)
      refmat[refidx %in% k, ] <- basemat[refidx %in% k, ]
      altmat[altidx %in% k, ] <- basemat[altidx %in% k, ]
    }
    nosnv <- sum(is.na(refidx) | is.na(altidx))
  } else if (!is.null(ref_field)) {
    refmat <- vcf_field_value(g[[ref_field]], which = 1)
    altmat <- vcf_field_value(g[[alt_field]], which = 1)
  } else {
    refmat <- vcf_field_value(g[[ad_field]], which = 1)
    altmat <- vcf_field_value(g[[ad_field]], which = 2)
  }
  sizemat <- refmat + altmat
  rm(altmat, g)

  snpnames <- rownames(vcf)
  if (is.null(snpnames)) {
    snpnames <- paste0("snp", seq_len(nrow(vcf)))
  }
  multi <- nalt > 1
  ## monomorphic sites have no ALT allele: ALT is "." (read as "")
  noalt <- nalt == 0 | (nalt == 1 & first_alt %in% c("", "."))
  rm(vcf)

  if (nosnv > 0) {
    warning(paste0("import_vcf: ", nosnv, " site(s) do not have single-base ",
                   "REF and ALT alleles, so they have no BSDP read counts (NA)."))
  }
  if (all(is.na(sizemat))) {
    warning(paste0("import_vcf: all read counts are missing. Check that the ",
                   "samples have values in the field(s) ",
                   paste(fields, collapse = ", "), "."))
  }
  dimnames(refmat)  <- list(snpnames, samples)
  dimnames(sizemat) <- list(snpnames, samples)

  ## keep only biallelic sites. Sites with ALT "." are dropped only when they
  ## have no read counts: monomorphic sites, whose AD has only the REF count.
  ## Some programs (e.g., PolyOrigin) write ALT "." for real SNPs whose bases
  ## are unknown.
  noalt <- noalt & rowSums(!is.na(sizemat)) == 0
  if (any(multi)) {
    warning(paste0("import_vcf: removing ", sum(multi),
                   " site(s) with more than one ALT allele. ",
                   "updog only models biallelic SNPs."))
  }
  if (any(noalt)) {
    warning(paste0("import_vcf: removing ", sum(noalt),
                   " site(s) with no ALT allele (ALT is '.') and no read counts. ",
                   "updog only models biallelic SNPs."))
  }
  drop <- multi | noalt
  if (any(drop)) {
    refmat  <- refmat[!drop, , drop = FALSE]
    sizemat <- sizemat[!drop, , drop = FALSE]
  }
  if (nrow(refmat) == 0) {
    stop("import_vcf: no biallelic sites in the VCF file.")
  }

  if (anyDuplicated(rownames(refmat))) {
    warning("import_vcf: duplicated variant names were made unique with make.unique().")
    newnames <- make.unique(rownames(refmat))
    rownames(refmat)  <- newnames
    rownames(sizemat) <- newnames
  }

  return(list(refmat = refmat, sizemat = sizemat))
}
