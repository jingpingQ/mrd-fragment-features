suppressPackageStartupMessages({library(ichorCNA); library(GenomicRanges)})
stopifnot(as.character(packageVersion("ichorCNA")) == "0.3.2")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(4L, 5L))
refs <- args[1L]
wig <- args[2L]
pon <- args[3L]
out <- args[4L]
gc <- wigToGRanges(file.path(refs, "gc_hg19_1000kb.wig"))
map <- wigToGRanges(file.path(refs, "map_hg19_1000kb.wig"))
centro <- read.delim(file.path(refs, "GRCh37.p13_centromere_UCSC-gapTable.txt"))
chromosomes <- as.character(1:22)
load <- get("loadReadCountsFromWig", asNamespace("ichorCNA"))
correct_counts <- function(path) {
    params <- list(counts=wigToGRanges(path), chrs=chromosomes, gc=gc, map=map, centromere=centro,
                   genomeStyle="NCBI", chrNormalize=chromosomes, mapScoreThres=0.9)
    if ("useChrY" %in% names(formals(load))) params$useChrY <- FALSE
    target <- do.call(load, params)$counts
    stopifnot(length(target)>1000L, any(is.finite(target$copy)))
    target
}
if (length(args) == 5L) {
    stopifnot(pon == "--build-reference")
    minimum <- as.integer(args[5L])
    files <- readLines(wig)
    stopifnot(length(files) >= minimum, minimum >= 2)
    normals <- lapply(files, correct_counts)
    panel <- normals[[1L]]
    keys <- function(gr) paste(as.character(seqnames(gr)), start(gr), end(gr), sep=":")
    stopifnot(all(vapply(normals, function(gr) identical(keys(gr), keys(panel)), logical(1))))
    matrix <- do.call(cbind, lapply(normals, function(gr) ifelse(gr$reads > 0, gr$copy, NA_real_)))
    mcols(panel) <- S4Vectors::DataFrame(Median=apply(matrix, 1L, function(v) {
        v <- v[is.finite(v)]
        if (length(v) >= minimum) median(v) else NA_real_
    }))
    stopifnot(any(is.finite(panel$Median)))
    saveRDS(panel, out)
    quit(save="no")
}
target <- correct_counts(wig)
normalize <- get("normalizeByPanelOrMatchedNormal", asNamespace("ichorCNA"))
corrected <- normalize(target, chrs=chromosomes, normal_panel=pon)
result <- data.frame(chrom=as.character(seqnames(corrected)), start0=start(corrected)-1L,
                     end0=end(corrected), corrected_log2=corrected$copy)
stopifnot(nrow(result)>0L, any(is.finite(result$corrected_log2)))
write.table(result,out,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
