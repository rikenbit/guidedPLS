aggrPCA <- function(X1, X2, Y1, Y2, k=NULL, proj=c("unit", "ls"),
    verbose=FALSE){
    proj <- match.arg(proj)
    stopifnot(is.logical(verbose), length(verbose) == 1)
    # Argument Check
    if(verbose){
        cat("# Input Check Step...\n")
    }
    X1 <- .checkX_aggrPCA(X1, "X1")
    X2 <- .checkX_aggrPCA(X2, "X2")
    Y1 <- .checkY_aggrPCA(Y1, "Y1", X1, "X1")
    Y2 <- .checkY_aggrPCA(Y2, "Y2", X2, "X2")
    cats <- .matchCategories_aggrPCA(Y1, Y2)
    Y1 <- Y1[, cats$idx1, drop=FALSE]
    Y2 <- Y2[, cats$idx2, drop=FALSE]
    colnames(Y1) <- colnames(Y2) <- cats$used
    # Aggregation: centred and block-normalised category means
    if(verbose){
        cat(sprintf("# Aggregation Step (%d categories)...\n",
            length(cats$used)))
    }
    a1 <- .aggregate_aggrPCA(X1, Y1, "X1")
    a2 <- .aggregate_aggrPCA(X2, Y2, "X2")
    # PCA of [B1, B2] (K x (p1 + p2), economy SVD)
    if(verbose){
        cat("# SVD Step...\n")
    }
    p1 <- ncol(X1)
    p2 <- ncol(X2)
    sv <- svd(cbind(a1$B, a2$B))
    tolB <- max(dim(a1$B)[1], p1 + p2) * .Machine$double.eps * sv$d[1]
    rnk <- sum(sv$d > tolB)
    if(rnk < 1){
        stop("The aggregated matrix [B1, B2] has numerical rank 0.",
            call.=FALSE)
    }
    Lall1 <- sv$v[seq_len(p1), seq_len(rnk), drop=FALSE]
    Lall2 <- sv$v[p1 + seq_len(p2), seq_len(rnk), drop=FALSE]
    # Number of components
    kmax <- .kmax_aggrPCA(Lall1, Lall2, proj)
    if(is.null(k)){
        if(kmax$k < 1){
            stop(kmax$reason, call.=FALSE)
        }
        k <- kmax$k
        if(verbose){
            cat(sprintf("# k = %d selected (numerical rank: %d)\n", k, rnk))
        }
    }else{
        .checkk_aggrPCA(k, rnk, kmax, proj)
    }
    # Projection (L is truncated to k columns BEFORE P is computed)
    if(verbose){
        cat(sprintf("# Projection Step (proj = \"%s\", k = %d)...\n", proj, k))
    }
    L1 <- Lall1[, seq_len(k), drop=FALSE]
    L2 <- Lall2[, seq_len(k), drop=FALSE]
    P1 <- .projection_aggrPCA(L1, proj)
    P2 <- .projection_aggrPCA(L2, proj)
    # Scores: ((X - 1 mu^T) / b) P, without forming the centred X
    scoreX1 <- .score_aggrPCA(X1, P1, a1$mu, a1$b)
    scoreX2 <- .score_aggrPCA(X2, P2, a2$mu, a2$b)
    # Category centroids: B P
    scoreYX1 <- a1$B %*% P1
    scoreYX2 <- a2$B %*% P2
    # Names
    cn <- paste0("PC", seq_len(k))
    fn1 <- colnames(X1)
    fn2 <- colnames(X2)
    dimnames(L1) <- dimnames(P1) <- list(fn1, cn)
    dimnames(L2) <- dimnames(P2) <- list(fn2, cn)
    dimnames(scoreX1) <- list(rownames(X1), cn)
    dimnames(scoreX2) <- list(rownames(X2), cn)
    dimnames(scoreYX1) <- dimnames(scoreYX2) <- list(cats$used, cn)
    # Output
    list(scoreX1=scoreX1, scoreX2=scoreX2,
        scoreYX1=scoreYX1, scoreYX2=scoreYX2,
        L1=L1, L2=L2, P1=P1, P2=P2,
        mu1=a1$mu, mu2=a2$mu, b1=a1$b, b2=a2$b,
        d=sv$d, k=k, proj=proj, rank=rnk,
        categories=cats$table)
}

# Check X: dense or sparse numeric matrix with finite entries
.checkX_aggrPCA <- function(X, name){
    if(is.data.frame(X)){
        X <- as.matrix(X)
    }
    if(!(is.matrix(X) || .is_sparse(X))){
        stop(sprintf("%s must be a matrix or a sparse Matrix (samples x features).",
            name), call.=FALSE)
    }
    if(is.matrix(X) && !is.numeric(X)){
        stop(sprintf("%s must be numeric.", name), call.=FALSE)
    }
    vals <- if(.is_sparse(X)){
        # pattern (n*) sparse matrices have no x slot and only 0/1 values
        if(inherits(X, "dsparseMatrix") || inherits(X, "lsparseMatrix")){
            X@x
        }else{
            numeric(0)
        }
    }else{
        X
    }
    if(!all(is.finite(vals))){
        stop(sprintf("%s contains NA, NaN or infinite values.", name),
            call.=FALSE)
    }
    if(nrow(X) < 1 || ncol(X) < 1){
        stop(sprintf("%s has no rows or no columns.", name), call.=FALSE)
    }
    X
}

# Check Y: non-negative (0/1) indicator matrix with the same rows as X
.checkY_aggrPCA <- function(Y, name, X, xname){
    if(is.data.frame(Y) || .is_sparse(Y)){
        Y <- as.matrix(Y)
    }
    if(!is.matrix(Y) || !(is.numeric(Y) || is.logical(Y))){
        stop(sprintf("%s must be a numeric matrix (samples x categories).",
            name), call.=FALSE)
    }
    storage.mode(Y) <- "double"
    if(!all(is.finite(Y))){
        stop(sprintf("%s contains NA, NaN or infinite values.", name),
            call.=FALSE)
    }
    if(any(Y < 0)){
        stop(sprintf(paste0("%s has negative entries. aggrPCA() needs an ",
            "uncentred 0/1 indicator matrix (one-hot or multi-hot). If %s ",
            "was made by dummyMatrix(), use dummyMatrix(y, center = FALSE)."),
            name, name), call.=FALSE)
    }
    if(nrow(Y) != nrow(X)){
        stop(sprintf("nrow(%s) (%d) must equal nrow(%s) (%d).",
            name, nrow(Y), xname, nrow(X)), call.=FALSE)
    }
    if(!is.null(colnames(Y)) && anyDuplicated(colnames(Y))){
        stop(sprintf("%s has duplicated column names: %s", name,
            paste(unique(colnames(Y)[duplicated(colnames(Y))]),
                collapse=", ")), call.=FALSE)
    }
    Y
}

# Match the categories of Y1 and Y2 (by name if both have column names,
# otherwise by position), and drop categories that are absent from either
# group (one-sided or empty)
.matchCategories_aggrPCA <- function(Y1, Y2){
    n1 <- colSums(Y1)
    n2 <- colSums(Y2)
    nm1 <- colnames(Y1)
    nm2 <- colnames(Y2)
    if(!is.null(nm1) && !is.null(nm2)){
        all_names <- union(nm1, nm2)
        idx1 <- match(all_names, nm1)
        idx2 <- match(all_names, nm2)
    }else if(is.null(nm1) && is.null(nm2)){
        if(ncol(Y1) != ncol(Y2)){
            stop(sprintf(paste0("Y1 and Y2 have no column names and ",
                "different numbers of columns (%d, %d). Give both column ",
                "names, or the same columns in the same order."),
                ncol(Y1), ncol(Y2)), call.=FALSE)
        }
        all_names <- paste0("category", seq_len(ncol(Y1)))
        idx1 <- idx2 <- seq_len(ncol(Y1))
    }else{
        stop(paste0("Only one of Y1 and Y2 has column names. Give both ",
            "column names (matched by name) or neither (matched by position)."),
            call.=FALSE)
    }
    c1 <- ifelse(is.na(idx1), NA, n1[idx1])
    c2 <- ifelse(is.na(idx2), NA, n2[idx2])
    reason <- ifelse(is.na(idx1), "absent from Y1",
        ifelse(is.na(idx2), "absent from Y2",
        ifelse(c1 == 0 & c2 == 0, "empty in Y1 and Y2",
        ifelse(c1 == 0, "empty in Y1",
        ifelse(c2 == 0, "empty in Y2", "")))))
    used <- reason == ""
    tab <- data.frame(category=all_names, n1=as.numeric(c1),
        n2=as.numeric(c2), used=used, reason=reason,
        stringsAsFactors=FALSE)
    if(any(!used)){
        warning(sprintf(paste0("%d categor%s excluded from both groups ",
            "(see $categories): %s"), sum(!used),
            ifelse(sum(!used) == 1, "y was", "ies were"),
            paste(sprintf("%s (%s)", all_names[!used], reason[!used]),
                collapse=", ")), call.=FALSE)
    }
    if(sum(used) < 2){
        stop(sprintf(paste0("Only %d category is shared by Y1 and Y2 with ",
            "at least one sample in each group; at least 2 are needed."),
            sum(used)), call.=FALSE)
    }
    list(idx1=idx1[used], idx2=idx2[used], used=all_names[used], table=tab)
}

# Centred and block-normalised category means
#   A = D^{-1} t(Y) X, mu = unweighted mean of the category means,
#   Ac = A - 1 mu^T, b = ||Ac||_F, B = Ac / b
.aggregate_aggrPCA <- function(X, Y, name){
    n <- colSums(Y)
    A <- sweep(as.matrix(crossprod(Y, X)), 1L, n, "/")
    mu <- colMeans(A)
    Ac <- sweep(A, 2L, mu, "-")
    b <- sqrt(sum(Ac^2))
    if(!is.finite(b) || b == 0){
        stop(sprintf(paste0("The category means of %s do not vary across ",
            "categories (Frobenius norm of the centred means = %s); the ",
            "block cannot be normalised."), name, format(b)), call.=FALSE)
    }
    names(mu) <- colnames(X)
    list(B=Ac / b, mu=mu, b=b)
}

# Numerical tolerance for the singular values of a loading block L (p x k)
.tolL_aggrPCA <- function(L, s){
    max(dim(L)) * .Machine$double.eps * max(s, 1)
}

# Largest number of leading components for which the projection is defined
# in both groups (unit: non-zero column norms; ls: full column rank)
.kmax_aggrPCA <- function(L1, L2, proj){
    r <- ncol(L1)
    if(proj == "unit"){
        ok <- function(L){
            nrm <- sqrt(colSums(L^2))
            nrm > max(dim(L)) * .Machine$double.eps
        }
        good <- ok(L1) & ok(L2)
        k <- if(all(good)) r else which(!good)[1] - 1L
        reason <- if(k < r){
            sprintf(paste0("Component %d has a (numerically) zero loading ",
                "norm in one group, so the unit projection is undefined ",
                "from this component on."), k + 1L)
        }else ""
    }else{
        fullrank <- function(L, kk){
            # A wide matrix cannot have full column rank, even if all
            # min(nrow(L), kk) singular values returned by svd() are positive.
            if(kk > nrow(L)) return(FALSE)
            s <- svd(L[, seq_len(kk), drop=FALSE], nu=0, nv=0)$d
            min(s) > .tolL_aggrPCA(L[, seq_len(kk), drop=FALSE], s)
        }
        k <- 0L
        for(kk in seq_len(r)){
            if(fullrank(L1, kk) && fullrank(L2, kk)){
                k <- kk
            }else{
                break
            }
        }
        reason <- if(k < r){
            sprintf(paste0("The leading %d loading columns are column-rank ",
                "deficient in at least one group, so the LS projection ",
                "(L^T L)^{-1} is undefined for k > %d."), k + 1L, k)
        }else ""
    }
    list(k=k, reason=reason)
}

.checkk_aggrPCA <- function(k, rnk, kmax, proj){
    if(!is.numeric(k) || length(k) != 1 || !is.finite(k) || k < 1 ||
        k != round(k)){
        stop(sprintf("k must be a single positive integer (1 to %d).",
            kmax$k), call.=FALSE)
    }
    if(k > rnk){
        stop(sprintf(paste0("k = %d exceeds the numerical rank of the ",
            "aggregated matrix [B1, B2] (%d). Use 1 <= k <= %d."),
            k, rnk, kmax$k), call.=FALSE)
    }
    if(k > kmax$k){
        stop(sprintf("k = %d is not available with proj = \"%s\": %s Use 1 <= k <= %d%s.",
            k, proj, kmax$reason, kmax$k,
            ifelse(proj == "ls", " or proj = \"unit\"", "")), call.=FALSE)
    }
    invisible(TRUE)
}

# Projection matrix P (p x k) from the truncated loading block L (p x k)
#   unit: P = L diag(1 / ||l_j||)
#   ls  : P = L (L^T L)^{-1} = U diag(1 / s) t(V)  with L = U diag(s) t(V)
.projection_aggrPCA <- function(L, proj){
    if(proj == "unit"){
        sweep(L, 2L, sqrt(colSums(L^2)), "/")
    }else{
        s <- svd(L)
        s$u %*% (t(s$v) / s$d)
    }
}

# ((X - 1 mu^T) / b) P without forming the centred X
.score_aggrPCA <- function(X, P, mu, b){
    sweep(as.matrix(X %*% P), 2L, as.numeric(mu %*% P), "-") / b
}
