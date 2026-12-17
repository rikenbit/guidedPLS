# Lightweight cost check: guidedPLS (svd / qr / irlba) and aggrPCA (unit / ls)
# on the same synthetic data. NOT part of the tests or vignettes.
#
# Usage:
#   Rscript --vanilla dev/benchmark/bench.R <lib> <outdir> [reps]
#     times every method (data generation excluded, 1 warm-up, median of
#     `reps` runs) and measures the peak RSS of each method in a separate
#     process (VmHWM from /proc, Linux only).
# Set BLAS threads before starting R, e.g. OMP_NUM_THREADS=1
# OPENBLAS_NUM_THREADS=1. Speed ratios depend on the machine.
args <- commandArgs(trailingOnly=TRUE)
mode <- if(length(args) && args[1] == "--child") "child" else "main"

make_data <- function(p1, p2, n=100, K=5, seed=1){
    set.seed(seed)
    z1 <- rep(seq_len(K), length.out=n); z2 <- rep(seq_len(K), length.out=n)
    oh <- function(z){ Y <- matrix(0, length(z), K); Y[cbind(seq_along(z), z)] <- 1; Y }
    X1 <- matrix(rnorm(K * p1), K)[z1, ] + matrix(rnorm(n * p1), n)
    X2 <- matrix(rnorm(K * p2), K)[z2, ] + matrix(rnorm(n * p2), n)
    list(X1=X1, X2=X2, Y1=oh(z1), Y2=oh(z2))
}
methods <- list(
    gpls_svd=function(d, k) guidedPLS(d$X1, d$X2, d$Y1, d$Y2, k=k, solver="svd"),
    gpls_qr=function(d, k) guidedPLS(d$X1, d$X2, d$Y1, d$Y2, k=k, solver="qr"),
    gpls_irlba=function(d, k) suppressWarnings(
        guidedPLS(d$X1, d$X2, d$Y1, d$Y2, k=k, solver="irlba")),
    gpls_preprocess_only=function(d, k)
        guidedPLS:::.initguidedPLS(d$X1, d$X2, d$Y1, d$Y2, FALSE),
    aggr_unit=function(d, k) aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=k, proj="unit"),
    aggr_ls=function(d, k) aggrPCA(d$X1, d$X2, d$Y1, d$Y2, k=k, proj="ls"))
hwm_kb <- function(){
    st <- tryCatch(readLines("/proc/self/status"), error=function(e) NULL)
    if(is.null(st)) return(NA_real_)
    as.numeric(gsub("[^0-9]", "", grep("^VmHWM", st, value=TRUE)))
}

if(mode == "child"){
    # --child <lib> <method> <p1> <p2> <k>
    .libPaths(c(args[2], .libPaths()))
    suppressPackageStartupMessages(library(guidedPLS))
    d <- make_data(as.numeric(args[4]), as.numeric(args[5]))
    invisible(gc())
    before <- hwm_kb()
    invisible(methods[[args[3]]](d, as.numeric(args[6])))
    after <- hwm_kb()
    cat(sprintf("%s %s\n", before, after))
    quit(save="no")
}

lib <- normalizePath(args[1]); outdir <- args[2]
reps <- if(length(args) >= 3) as.integer(args[3]) else 7L
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages(library(guidedPLS))
configs <- list(c(200, 160), c(1000, 800))
k <- 3
rscript <- file.path(R.home("bin"), "Rscript")
self <- normalizePath(sub("^--file=", "", grep("^--file=",
    commandArgs(FALSE), value=TRUE)))
rows <- list()
for(cf in configs){
    d <- make_data(cf[1], cf[2])
    for(m in names(methods)){
        invisible(methods[[m]](d, k))                  # warm-up
        el <- vapply(seq_len(reps), function(i){
            t0 <- proc.time()[["elapsed"]]
            invisible(methods[[m]](d, k))
            proc.time()[["elapsed"]] - t0
        }, 0)
        mem <- tryCatch(system2(rscript, c("--vanilla", shQuote(self),
            "--child", shQuote(lib), m, cf[1], cf[2], k), stdout=TRUE),
            error=function(e) NA_character_)
        mm <- suppressWarnings(as.numeric(strsplit(tail(mem, 1), " ")[[1]]))
        rows[[length(rows) + 1]] <- data.frame(p1=cf[1], p2=cf[2], n=100,
            K=5, k=k, method=m, median_sec=median(el), min_sec=min(el),
            reps=reps, peak_rss_mb=if(length(mm) == 2) mm[2] / 1024 else NA,
            peak_rss_increase_mb=if(length(mm) == 2) (mm[2] - mm[1]) / 1024
                else NA)
        cat(sprintf("p=(%d,%d) %-22s median %.4f s  peak RSS +%.1f MB\n",
            cf[1], cf[2], m, median(el), tail(rows, 1)[[1]]$peak_rss_increase_mb))
    }
}
res <- do.call(rbind, rows)
si <- sessionInfo()
attr_txt <- c(R.version.string, paste("BLAS:", si$BLAS),
    paste("LAPACK:", si$LAPACK), paste("guidedPLS", packageVersion("guidedPLS")),
    paste("threads:", paste(names(Sys.getenv(c("OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS"))), Sys.getenv(c("OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS")), sep="=", collapse=" ")),
    paste("CPU:", tryCatch(sub(".*: ", "", grep("model name",
        readLines("/proc/cpuinfo"), value=TRUE)[1]), error=function(e) NA)))
write.csv(res, file.path(outdir, "benchmark.csv"), row.names=FALSE)
writeLines(attr_txt, file.path(outdir, "benchmark_env.txt"))
print(res, digits=3)
writeLines(attr_txt)
