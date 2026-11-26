suppressPackageStartupMessages({library(ichorCNA); library(GenomicRanges)})
stopifnot(as.character(packageVersion("ichorCNA")) == "0.3.2")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4L)
refs <- args[1L]
wig <- args[2L]
pon <- args[3L]
out <- args[4L]
gc <- wigToGRanges(file.path(refs, "gc_hg19_1000kb.wig"))
map <- wigToGRanges(file.path(refs, "map_hg19_1000kb.wig"))
centro <- read.delim(file.path(refs, "GRCh37.p13_centromere_UCSC-gapTable.txt"))
chromosomes <- as.character(1:22)
params <- list(counts=wigToGRanges(wig), chrs=chromosomes, gc=gc, map=map, centromere=centro,
               genomeStyle="NCBI", chrNormalize=chromosomes, mapScoreThres=0.9)
load <- get("loadReadCountsFromWig", asNamespace("ichorCNA"))
if ("useChrY" %in% names(formals(load))) params$useChrY <- FALSE
target <- do.call(load, params)$counts
stopifnot(length(target)>1000L, any(is.finite(target$copy)))
normalize <- get("normalizeByPanelOrMatchedNormal", asNamespace("ichorCNA"))
corrected <- normalize(target, chrs=chromosomes, normal_panel=pon)
result <- data.frame(chrom=as.character(seqnames(corrected)), start0=start(corrected)-1L,
                     end0=end(corrected), corrected_log2=corrected$copy)
stopifnot(nrow(result)>0L, any(is.finite(result$corrected_log2)))
write.table(result,out,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
