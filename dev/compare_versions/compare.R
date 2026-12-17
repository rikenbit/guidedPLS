# Compare the stored outputs of the old and new guidedPLS.
# Usage: Rscript --vanilla compare.R <inputs.rds> <old.rds> <new.rds> <outdir>
args <- commandArgs(trailingOnly=TRUE)
this_dir <- dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value=TRUE))))
source(file.path(this_dir, "compare_lib.R"))
suppressPackageStartupMessages(library(Matrix))
inp <- readRDS(args[1]); old <- readRDS(args[2]); new <- readRDS(args[3])
outdir <- args[4]; dir.create(outdir, showWarnings=FALSE, recursive=TRUE)

tabs <- list(); paths <- list(); errs <- list()
val <- function(r) if(is.null(r$error)) r$value else NULL
for(key in names(new$res)){
    cn <- strsplit(key, "/")[[1]][1]
    d <- inp$cases[[cn]]
    o <- old$res[[key]]; n <- new$res[[key]]
    for(w in names(n)){
        if(!is.null(n[[w]]$error)) errs[[length(errs) + 1]] <- data.frame(
            key=key, version="new", call=w, error=n[[w]]$error)
    }
    for(w in names(o)){
        if(!is.null(o[[w]]$error)) errs[[length(errs) + 1]] <- data.frame(
            key=key, version="old", call=w, error=o[[w]]$error)
    }
    paths[[key]] <- data.frame(key=key, call=names(n),
        M_calls=vapply(n, function(r) r$M_calls, 1L),
        QR_calls=vapply(n, function(r) r$QR_calls, 1L))
    if(!is.null(n$sumcor)){
        if(!is.null(val(o$sumcor)) && !is.null(val(n$sumcor))){
            tabs[[length(tabs) + 1]] <- cbind(key=key, compare_plain(
                val(o$sumcor), val(n$sumcor), "old sumcor vs new sumcor"))
        }
        next
    }
    k <- length(val(n$default)$res$d)
    pairs <- list(
        list(o$default, n$default, "old fullrank=TRUE (svd) vs new auto", 1e-8),
        list(o$default, n$solver_qr, "old fullrank=TRUE (svd) vs new qr", 1e-8),
        list(o$default, n$solver_svd, "old fullrank=TRUE (svd) vs new svd", 1e-8),
        list(o$irlba_fullrankFALSE, n$irlba_fullrankFALSE,
            "old fullrank=FALSE (irlba) vs new fullrank=FALSE", 1e-4),
        list(o$irlba_fullrankFALSE, n$solver_irlba,
            "old fullrank=FALSE (irlba) vs new irlba", 1e-4))
    for(pr in pairs){
        if(is.null(val(pr[[1]])) || is.null(val(pr[[2]]))) next
        tabs[[length(tabs) + 1]] <- cbind(key=key, compare_fit(val(pr[[1]]),
            val(pr[[2]]), d, pr[[3]], pair_tol=pr[[4]]))
    }
    # new versions against an independent direct SVD (always possible)
    rf <- ref_fit(d, k, isTRUE(d$cortest))
    for(w in c("default", "solver_qr")){
        if(is.null(val(n[[w]]))) next
        tabs[[length(tabs) + 1]] <- cbind(key=key, compare_fit(rf,
            val(n[[w]]), d, sprintf("independent direct SVD vs new %s",
            ifelse(w == "default", "auto", "qr")), structure=FALSE))
    }
}
tab <- do.call(rbind, tabs)
pth <- do.call(rbind, paths)
err <- if(length(errs)) do.call(rbind, errs) else
    data.frame(key=character(0), version=character(0), call=character(0),
        error=character(0))
write.csv(tab, file.path(outdir, "comparison_detail.csv"), row.names=FALSE)
write.csv(pth, file.path(outdir, "solver_paths.csv"), row.names=FALSE)
write.csv(err, file.path(outdir, "errors.csv"), row.names=FALSE)

# Summary per key x comparison
sm <- do.call(rbind, lapply(split(tab, list(tab$key, tab$comparison),
    drop=TRUE), function(x){
    data.frame(key=x$key[1], comparison=x$comparison[1],
        status=ifelse(all(x$status == "PASS"), "PASS", "FAIL"),
        n_checks=nrow(x), n_fail=sum(x$status != "PASS"),
        max_abs=suppressWarnings(max(x$max_abs, na.rm=TRUE)),
        max_rel_fro=suppressWarnings(max(x$rel_fro, na.rm=TRUE)),
        correction=paste(unique(x$correction[!x$output %in% c("structure",
            "res$d") & !grepl("^(old|new):", x$output) &
            !grepl("^p|^q", x$output)]), collapse=" | "),
        notes=paste(unique(x$note[nzchar(x$note)]), collapse=" | "),
        stringsAsFactors=FALSE)
}))
sm <- sm[order(sm$key, sm$comparison), ]
write.csv(sm, file.path(outdir, "comparison_summary.csv"), row.names=FALSE)
info <- rbind(old=unlist(old$info[c("label", "version", "loaded_from", "R",
    "blas", "lapack")]), new=unlist(new$info[c("label", "version",
    "loaded_from", "R", "blas", "lapack")]))
write.csv(info, file.path(outdir, "versions.csv"))
print(info)
cat(sprintf("\n%d comparisons: %d PASS, %d FAIL; %d errors recorded\n",
    nrow(sm), sum(sm$status == "PASS"), sum(sm$status == "FAIL"), nrow(err)))
if(any(sm$status == "FAIL")) print(sm[sm$status == "FAIL", 1:7])
if(nrow(err)) print(err)
