#' Subset of individuals and SNPs from Uitdewilligen et al (2013).
#'
#' A list containing a matrix of reference counts, a matrix of total counts, and the ploidy level (4) of the species.
#' This is a subset of the data from Uitdewilligen et al (2013).
#'
#' @format A list containing three objects. Two matrices and a numeric scalar:
#' \describe{
#'   \item{refmat}{A matrix of read counts containing the reference allele. The rows index the individuals and the columns index the SNPs.}
#'   \item{sizemat}{A matrix of the total number of read counts. The rows index the individuals and the columns index the SNPs.}
#'   \item{ploidy}{The ploidy level of the species (just 4).}
#' }
#'
#' @references
#' \itemize{
#'   \item{Uitdewilligen, J. G., Wolters, A. M. A., Bjorn, B., Borm, T. J., Visser, R. G., & van Eck, H. J. (2013). A next-generation sequencing method for genotyping-by-sequencing of highly heterozygous autotetraploid potato. \emph{PLoS One}, 8(5), e62355. \doi{10.1371/journal.pone.0062355}}
#' }
#'
#' @return A list. See the Format Section.
#'
#' @source \doi{10.1371/journal.pone.0062355}
#'
#'
"uitdewilligen"

#' GBS data from Shirasawa et al (2017)
#'
#' Contains counts of reference alleles and total read counts from the GBS data of Shirasawa et al (2017) for
#' the three SNPs used as examples in Gerard et. al. (2018).
#'
#' @format A \code{tibble} with 419 rows and 4 columns:
#' \describe{
#'     \item{id}{The identification label of the individuals.}
#'     \item{snp}{The SNP label.}
#'     \item{counts}{The number of read-counts that support the reference allele.}
#'     \item{size}{The total number of read-counts at a given SNP.}
#' }
#'
#' @return A \code{tibble}. See the Format Section.
#'
#' @source \doi{10.1038/srep44207}
#'
#' @references
#' \itemize{
#'   \item{Shirasawa, Kenta, Masaru Tanaka, Yasuhiro Takahata, Daifu Ma, Qinghe Cao, Qingchang Liu, Hong Zhai, Sang-Soo Kwak, Jae Cheol Jeong, Ung-Han Yoon, Hyeong-Un Lee, Hideki Hirakawa, and Sahiko Isobe "A high-density SNP genetic map consisting of a complete set of homologous groups in autohexaploid sweetpotato (Ipomoea batatas)." \emph{Scientific Reports 7} (2017). \doi{10.1038/srep44207}}
#'   \item{Gerard, D., Ferrão, L. F. V., Garcia, A. A. F., & Stephens, M. (2018). Genotyping Polyploids from Messy Sequencing Data. \emph{Genetics}, 210(3), 789-807. \doi{10.1534/genetics.118.301468}.}
#' }
#'
#' @seealso \code{\link{sweetpotato_example}} for an example VCF file of 50
#'     SNPs from the same study.
#'
"snpdat"


#' Example VCF file: 50 SNPs from an S1 population of sweet potato
#'
#' A VCF file with the read counts of 50 randomly chosen SNPs from the
#' publicly available data of Shirasawa et al. (2017). It is a file, not an R
#' object, installed with the package at
#' \code{system.file("extdata", "sweetpotato_example.vcf.gz", package = "updog")}.
#' Use it to try out \code{\link{import_vcf}()}.
#'
#' The individuals are an S1 population of autohexaploid sweet potato
#' (\emph{Ipomoea batatas}): the parent, Xushu18 (the first sample), and 142
#' of its offspring (samples \code{Xushu18S1-001} to \code{Xushu18S1-164}).
#' The \code{\link{snpdat}} data are from the same study.
#'
#' The SNPs were called by VarScan 2 and annotated by SnpEff, and the file
#' keeps all of the original header and fields. Note that:
#' \itemize{
#'   \item The \code{AD} field holds only the ALT read count. The REF read
#'       count is in the \code{RD} field. \code{\link{import_vcf}()} detects
#'       this and uses \code{RD} and \code{AD}.
#'   \item The \code{GT} field contains diploid genotype calls (e.g.,
#'       \code{0/1}) from VarScan, so it is not useful for this hexaploid
#'       species. Use \code{\link{multidog}()} to genotype the SNPs.
#'   \item The file has no variant IDs, so \code{\link{import_vcf}()} names
#'       the SNPs \code{CHROM:POS_REF/ALT}.
#'   \item About 2\% of the read counts are missing.
#' }
#'
#' The file is compressed with bgzip. The script that created it is in the
#' \code{data-raw} folder of the package's GitHub repository.
#'
#' @format A bgzip-compressed VCF file (version 4.1) with 50 SNPs (rows) and
#'     143 individuals (samples). The genotype fields are \code{GT},
#'     \code{GQ}, \code{SDP}, \code{DP}, \code{RD}, \code{AD}, \code{FREQ},
#'     \code{PVAL}, \code{RBQ}, \code{ABQ}, \code{RDF}, \code{RDR},
#'     \code{ADF}, and \code{ADR}. See the file's header for their
#'     definitions.
#'
#' @source \doi{10.1038/srep44207}
#'
#' @references
#' \itemize{
#'   \item Shirasawa, Kenta, Masaru Tanaka, Yasuhiro Takahata, Daifu Ma, Qinghe Cao, Qingchang Liu, Hong Zhai, Sang-Soo Kwak, Jae Cheol Jeong, Ung-Han Yoon, Hyeong-Un Lee, Hideki Hirakawa, and Sahiko Isobe "A high-density SNP genetic map consisting of a complete set of homologous groups in autohexaploid sweetpotato (Ipomoea batatas)." \emph{Scientific Reports 7} (2017). \doi{10.1038/srep44207}
#' }
#'
#' @seealso \code{\link{import_vcf}()} to read the read counts, and
#'     \code{\link{multidog}()} to genotype them.
#'
#' @examples
#' vcffile <- system.file("extdata", "sweetpotato_example.vcf.gz", package = "updog")
#'
#' ## the header line and the first SNP, for the first three individuals
#' vcflines <- readLines(vcffile)
#' vcflines <- vcflines[!startsWith(vcflines, "##")]
#' cat(vapply(strsplit(vcflines[1:2], "\t"), function(x) paste(x[c(1:5, 9:12)], collapse = "\t"),
#'            FUN.VALUE = character(1)), sep = "\n")
#'
#' \donttest{
#' if (requireNamespace("VariantAnnotation", quietly = TRUE) &&
#'     requireNamespace("Biostrings", quietly = TRUE)) {
#'   counts <- import_vcf(vcffile)
#'   dim(counts$refmat)
#' }
#' }
#'
#' @name sweetpotato_example
#' @aliases sweetpotato_example.vcf.gz
#' @keywords datasets
NULL
