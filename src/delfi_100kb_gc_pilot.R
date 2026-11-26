args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
path <- args[1L]
d <- read.delim(file.path(path, "delfi_inputs.tsv"), na.strings = c("", "NA"))
stopifnot(all(d$short >= 0), all(d$long >= 0), all(d$callable_bases >= 0))
for (name in c("short", "long", "total", "ratio")) d[[paste0(name, "_gc_corrected")]] <- NA_real_
qc <- list()
for (idx in split(seq_len(nrow(d)), list(d$region, d$boundaries), drop = TRUE)) {
    bias <- d$mean_fragment_gc[idx]
    use <- is.finite(bias) & d$callable_bases[idx] > 0
    vals <- list(short = d$short[idx], long = d$long[idx], total = d$short[idx] + d$long[idx], ratio = d$short[idx] / d$long[idx])
    for (name in names(vals)) {
        y <- vals[[name]]
        ok <- use & is.finite(y)
        status <- "insufficient_gc_support"
        pred <- rep(NA_real_, length(y))
        if (sum(ok) >= 20L && length(unique(bias[ok])) >= 10L && diff(range(bias[ok])) >= 0.02) {
            x <- bias[ok]
            z <- y[ok]
            status <- tryCatch({
                first <- stats::loess(z ~ x, span = 0.75)
                grid <- seq(min(x), max(x), by = 0.001)
                fit <- stats::predict(first, grid)
                second <- stats::loess(fit ~ grid, span = 0.75)
                pred[ok] <- z - stats::predict(second, x) + stats::median(z)
                if (all(is.finite(pred[ok]))) "complete" else "partial_interpolation"
            }, warning = function(e) paste0("loess_warning: ", conditionMessage(e)), error = function(e) paste0("loess_error: ", conditionMessage(e)))
        }
        d[[paste0(name, "_gc_corrected")]][idx] <- pred
        qc[[length(qc) + 1L]] <- data.frame(region = d$region[idx[1L]], boundaries = d$boundaries[idx[1L]], metric = name, used = sum(ok), finite = sum(is.finite(pred)), status = status)
    }
}
write.table(d, file.path(path, "delfi_100kb_gc_pilot.tsv"), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
write.table(do.call(rbind, qc), file.path(path, "delfi_loess_qc.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
