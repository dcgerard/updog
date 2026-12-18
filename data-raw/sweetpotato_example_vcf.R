## Create inst/extdata/sweetpotato_example.vcf.gz, a random subset of 50 SNPs
## from the autohexaploid sweet potato S1 population of Shirasawa et al.
## (2017) <doi:10.1038/srep44207>.
##
## The full file (KDRIsweetpotatoXushu18S1LG2017.vcf.gz) is not part of the
## package. Run from the package root with it in data-raw/VarScan/.
infile  <- "data-raw/VarScan/KDRIsweetpotatoXushu18S1LG2017.vcf.gz"
outfile <- "inst/extdata/sweetpotato_example.vcf.gz"
nsnp    <- 50

lines  <- readLines(infile)
header <- lines[startsWith(lines, "#")]
body   <- lines[!startsWith(lines, "#")]

set.seed(1)
keep <- sort(sample(seq_along(body), size = nsnp)) ## keep the genomic order

tmpfile <- tempfile(fileext = ".vcf")
writeLines(c(header, body[keep]), tmpfile)
Rsamtools::bgzip(file = tmpfile, dest = outfile, overwrite = TRUE)
unlink(tmpfile)
