# Run one installed guidedPLS version on the stored inputs.
# Usage: Rscript --vanilla run_fit.R <lib> <inputs.rds> <out.rds> <label>
# The package is loaded ONLY from <lib>; the load path is checked.
args <- commandArgs(trailingOnly=TRUE)
lib <- normalizePath(args[1]); inputs <- args[2]; out <- args[3]
label <- args[4]
.libPaths(c(lib, .libPaths()))
suppressPackageStartupMessages({library(Matrix); library(guidedPLS)})
loaded_from <- normalizePath(find.package("guidedPLS"))
if(dirname(loaded_from) != lib){
    stop("guidedPLS was loaded from ", loaded_from, ", not from ", lib)
}
has_solver <- "solver" %in% names(formals(guidedPLS))
has_itensor <- requireNamespace("iTensor", quietly=TRUE)
ns <- asNamespace("guidedPLS")

# Count calls to the internal M builder / QR core (new version only)
counter <- new.env(); counter$M <- 0L; counter$QR <- 0L
if(exists(".crossMatrix", envir=ns, inherits=FALSE)){
    invisible(suppressMessages(trace(".crossMatrix", where=ns, print=FALSE,
        tracer=bquote(assign("M", .(counter)$M + 1L, envir=.(counter))))))
    invisible(suppressMessages(trace(".qrCrossSVD", where=ns, print=FALSE,
        tracer=bquote(assign("QR", .(counter)$QR + 1L, envir=.(counter))))))
}
run <- function(expr_fun){
    counter$M <- 0L; counter$QR <- 0L
    t0 <- proc.time()[["elapsed"]]
    r <- tryCatch(expr_fun(), error=function(e) e)
    el <- proc.time()[["elapsed"]] - t0
    if(inherits(r, "error")){
        list(error=conditionMessage(r), M_calls=counter$M, QR_calls=counter$QR)
    }else{
        list(value=r, M_calls=counter$M, QR_calls=counter$QR, elapsed=el)
    }
}
inp <- readRDS(inputs)
res <- list()
for(cn in names(inp$cases)){
    d <- inp$cases[[cn]]
    for(kn in names(d$ks)){
        k <- d$ks[[kn]]
        call_args <- list(X1=d$X1, X2=d$X2, Y1=d$Y1, Y2=d$Y2,
            cortest=isTRUE(d$cortest))
        if(!is.null(k)) call_args$k <- k
        key <- paste(cn, kn, sep="/")
        r <- list()
        # Default call: fullrank=TRUE (old: direct SVD; new: auto)
        r$default <- run(function() do.call(guidedPLS, call_args))
        # IRLBA (same seed in both versions)
        r$irlba_fullrankFALSE <- run(function(){
            set.seed(123); do.call(guidedPLS, c(call_args, list(fullrank=FALSE)))
        })
        if(has_solver){
            for(s in c("qr", "svd", "irlba")){
                r[[paste0("solver_", s)]] <- run(function(){
                    set.seed(123)
                    do.call(guidedPLS, c(call_args, list(solver=s)))
                })
            }
        }
        res[[key]] <- r
    }
    # SUMCOR (only if iTensor is installed); identical code in both versions
    if(has_itensor && cn %in% c("rand", "onehot_named")){
        k <- 2
        res[[paste(cn, "sumcor", sep="/")]] <- list(sumcor=run(function()
            guidedPLS(d$X1, d$X2, d$Y1, d$Y2, k=k, sumcor=TRUE)))
    }
}
info <- list(label=label, lib=lib, loaded_from=loaded_from,
    version=as.character(packageVersion("guidedPLS")),
    R=R.version.string, blas=sessionInfo()$BLAS, lapack=sessionInfo()$LAPACK,
    threads=Sys.getenv(c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS")),
    has_solver=has_solver, has_itensor=has_itensor)
saveRDS(list(info=info, res=res), out)
cat(sprintf("[%s] guidedPLS %s from %s: %d runs -> %s\n", label,
    info$version, loaded_from, length(res), out))
