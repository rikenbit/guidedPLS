# Positive / negative controls for the comparator itself.
# Usage: Rscript --vanilla controls.R <inputs.rds> <old.rds> <outdir>
# Perturbed copies of the OLD outputs are compared with the old outputs:
#   must PASS: rounding-level noise, simultaneous left/right sign flip,
#              common rotation inside a tie block
#   must FAIL: one-sided sign flip, a different singular value,
#              permuted score rows
args <- commandArgs(trailingOnly=TRUE)
this_dir <- dirname(normalizePath(sub("^--file=", "",
    grep("^--file=", commandArgs(FALSE), value=TRUE))))
source(file.path(this_dir, "compare_lib.R"))
suppressPackageStartupMessages(library(Matrix))
inp <- readRDS(args[1]); old <- readRDS(args[2]); outdir <- args[3]
dir.create(outdir, showWarnings=FALSE, recursive=TRUE)
set.seed(1)

flip_cols <- function(f, j, left=TRUE, right=TRUE){
    s <- rep(1, length(f$res$d)); s[j] <- -1
    fl <- function(x) as_mat(x) %*% diag(s, length(s))
    if(left){
        f$res$u <- fl(f$res$u); f$loadingYX1 <- fl(f$loadingYX1)
        f$scoreX1 <- fl(f$scoreX1); f$scoreYX1 <- fl(f$scoreYX1)
        if(!is.null(f$corYX2)) f$corYX2 <- fl(f$corYX2)
    }
    if(right){
        f$res$v <- fl(f$res$v); f$loadingYX2 <- fl(f$loadingYX2)
        f$scoreX2 <- fl(f$scoreX2); f$scoreYX2 <- fl(f$scoreYX2)
        if(!is.null(f$corYX1)) f$corYX1 <- fl(f$corYX1)
    }
    f
}
keep_dimnames <- function(new, old){
    for(nm in names(old)) if(is.matrix(old[[nm]]) && is.matrix(new[[nm]]))
        dimnames(new[[nm]]) <- dimnames(old[[nm]])
    for(nm in c("u", "v")) if(is.matrix(old$res[[nm]]))
        dimnames(new$res[[nm]]) <- dimnames(old$res[[nm]])
    new
}
rotate_block <- function(f, J, d){
    k <- length(f$res$d)
    Q <- qr.Q(qr(matrix(rnorm(length(J)^2), length(J))))
    Tm <- diag(k); Tm[J, J] <- Q
    for(nm in c("loadingYX1", "loadingYX2", "scoreX1", "scoreX2",
        "scoreYX1", "scoreYX2")) f[[nm]] <- f[[nm]] %*% Tm
    f$res$u <- f$res$u %*% Tm; f$res$v <- f$res$v %*% Tm
    if(!is.null(f$corYX1)){
        G1 <- ref_G(d$X1, d$Y1); G2 <- ref_G(d$X2, d$Y2)
        f$corYX1 <- cor(G1, G2 %*% f$loadingYX2)
        f$corYX2 <- cor(G2, G1 %*% f$loadingYX1)
    }
    f
}
noise <- function(f){
    jit <- function(x) if(is.numeric(x) && length(x) > 1)
        x * (1 + 1e-13 * rnorm(length(x))) else x
    f$res <- lapply(f$res, jit)
    for(nm in setdiff(names(f), "res")) f[[nm]] <- jit(f[[nm]])
    f
}

get_old <- function(key) old$res[[key]]$default$value
ctrl <- list(
    list("rounding noise (1e-13 relative)", "onehot_named/k2",
        function(f, d) noise(f), "PASS"),
    list("simultaneous sign flip of comp 1 (left+right)", "onehot_named/k2",
        function(f, d) flip_cols(f, 1), "PASS"),
    list("simultaneous sign flip of comp 2, k=3", "rect_pivot/k3",
        function(f, d) flip_cols(f, 2), "PASS"),
    list("common rotation inside the tie block (k=3)", "tied/k3",
        function(f, d) keep_dimnames(rotate_block(f, 1:3, d), f), "PASS"),
    list("one-sided sign flip of comp 1 (left only)", "onehot_named/k2",
        function(f, d) flip_cols(f, 1, right=FALSE), "FAIL"),
    list("one-sided sign flip of comp 2 (right only)", "rect_pivot/k3",
        function(f, d) flip_cols(f, 2, left=FALSE), "FAIL"),
    list("different singular value (d1 * 1.01)", "onehot_named/k2",
        function(f, d){ f$res$d[1] <- f$res$d[1] * 1.01; f }, "FAIL"),
    list("swapped rows 1 and 2 of scoreX1", "onehot_named/k2",
        function(f, d){ f$scoreX1[1:2, ] <- f$scoreX1[2:1, ]; f }, "FAIL"),
    list("swapped rows 1 and 2 of scoreX2", "rand/k3",
        function(f, d){ f$scoreX2[1:2, ] <- f$scoreX2[2:1, ]; f }, "FAIL"))
rows <- list()
for(cc in ctrl){
    f <- get_old(cc[[2]]); d <- inp$cases[[strsplit(cc[[2]], "/")[[1]][1]]]
    g <- cc[[3]](f, d)
    tb <- compare_fit(f, g, d, cc[[1]])
    obs <- ifelse(all(tb$status == "PASS"), "PASS", "FAIL")
    failed <- paste(tb$output[tb$status != "PASS"], collapse=", ")
    rows[[length(rows) + 1]] <- data.frame(control=cc[[1]], case=cc[[2]],
        expected=cc[[4]], observed=obs, ok=obs == cc[[4]],
        failed_outputs=failed, stringsAsFactors=FALSE)
}
res <- do.call(rbind, rows)
write.csv(res, file.path(outdir, "comparator_controls.csv"), row.names=FALSE)
print(res, right=FALSE)
if(!all(res$ok)) stop("comparator control(s) did not behave as expected")
cat("all comparator controls behaved as expected\n")
