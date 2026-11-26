suppressPackageStartupMessages({library(ichorCNA); library(GenomicRanges)})
stopifnot(as.character(packageVersion('ichorCNA'))=='0.3.2')
root <- commandArgs(trailingOnly=TRUE)[1L]
refs <- file.path(root,'method_ref')
base <- file.path(root,'cnv_pilot')
plan <- read.delim(file.path(base,'inputs.tsv'),stringsAsFactors=FALSE)
gc <- wigToGRanges(file.path(refs,'gc_hg19_1000kb.wig'))
map <- wigToGRanges(file.path(refs,'map_hg19_1000kb.wig'))
centro <- read.delim(file.path(refs,'GRCh37.p13_centromere_UCSC-gapTable.txt'))
chromosomes <- as.character(1:22)
process <- function(f) {
    p <- list(counts=wigToGRanges(f),chrs=chromosomes,gc=gc,map=map,centromere=centro,genomeStyle='NCBI',chrNormalize=chromosomes,mapScoreThres=0.9)
    fun <- get('loadReadCountsFromWig',asNamespace('ichorCNA'))
    if ('useChrY' %in% names(formals(fun))) p$useChrY <- FALSE
    v <- do.call(fun,p)$counts
    stopifnot(length(v)>1000L, any(is.finite(v$copy)))
    v
}
for (length_key in unique(plan$length)) {
    rr <- plan[plan$length==length_key,]
    for (key in unique(rr$tech)) {
        norms <- rr[rr$tech==key & rr$role=='normal',]
        targets <- rr[rr$tech==key & rr$role=='pilot',]
        if (!nrow(targets)) next
        if (nrow(norms)<2L) {
            cat(key,length_key,'missing matched training normals\n'); next
        }
        normal_gr <- lapply(norms$wig,process)
        meta <- function(g) paste(as.character(seqnames(g)),start(g),end(g),sep=':')
        stopifnot(all(vapply(normal_gr,function(g) identical(meta(g),meta(normal_gr[[1L]])),logical(1))))
        panel <- normal_gr[[1L]]
        m <- do.call(cbind,lapply(normal_gr,function(g) g$copy))
        mcols(panel) <- S4Vectors::DataFrame(Median=apply(m,1L,function(v) if (all(is.finite(v))) median(v) else NA_real_))
        panel_path <- file.path(base,paste0(gsub('[^[:alnum:]]','_',key),'_',length_key,'_pon.rds'))
        saveRDS(panel,panel_path)
        normfn <- get('normalizeByPanelOrMatchedNormal',asNamespace('ichorCNA'))
        for (i in seq_len(nrow(targets))) {
            target <- process(targets$wig[i]); y <- normfn(target,chrs=chromosomes,normal_panel=panel_path)
            tab <- data.frame(chrom=as.character(seqnames(y)),start0=start(y)-1L,end0=end(y),corrected_log2=y$copy)
            stopifnot(nrow(tab)>0L,any(is.finite(tab$corrected_log2)))
            write.table(tab,file.path(dirname(targets$wig[i]),'ichor_log2_pilot.tsv'),sep='\t',row.names=FALSE,quote=FALSE,na='NA')
        }
    }
}
